"""
Chief initialization.

A CYGNSS chief is the mean-line orbit of one spacecraft, from its L1 file.
A general chief is mean classical elements at the pipeline epoch, or a NORAD
TLE whose mean elements are advanced to that epoch. ``load_chief`` selects
among the three from the command-line arguments.

The chief mean-line elements are formed by orbit-averaging the osculating
elements of a CYGNSS spacecraft's reported ECEF position/velocity over one
orbit starting at ``EPOCH_UTC``. The same epoch defines the time origin for
every propagation and transmitter ephemeris in the pipeline.

Environment:
    CYGNSS_EPOCH_DATE=YYYYMMDD  Chief L1 day (default 20260110). Read at import
                                so spawned BO workers inherit the parent epoch.
"""

from __future__ import annotations

import os
import sys
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path

import netCDF4
import numpy as np

OPTIMIZER_DIR = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(OPTIMIZER_DIR))

from j2_roe_core import (  # noqa: E402
    ClassicalElements,
    MU_EARTH,
    R_EARTH,
    osculating_kepler_to_mean_line,
)
from propagator_orekit.cygnss_onboard import (  # noqa: E402
    ecef_to_eci_rv,
    rv_to_osculating_coe_teme,
)

SAT_CHIEF = 2
EPOCH_DATE = os.environ.get("CYGNSS_EPOCH_DATE", "20260110")
_EPOCH_DAY = datetime.strptime(EPOCH_DATE, "%Y%m%d").replace(tzinfo=timezone.utc)
EPOCH_UTC = _EPOCH_DAY.replace(hour=19, minute=15)
# One-orbit window used only to orbit-average the chief's osculating elements.
MEAN_WINDOW_END_UTC = _EPOCH_DAY.replace(hour=21, minute=0)
MATCH_TOL_S = 10.0

RAW_DIR = OPTIMIZER_DIR.parent / "CYGNSS_proximity_app" / "CYGNSS_data" / "raw_data"


@dataclass
class SatWindow:
    time_unix: np.ndarray
    pos_ecef_m: np.ndarray
    vel_ecef_mps: np.ndarray


def _parse_time_coverage_start(nc: netCDF4.Dataset) -> datetime:
    text = str(getattr(nc, "time_coverage_start")).replace("Z", "")
    if "." in text:
        text = text.split(".")[0]
    return datetime.fromisoformat(text).replace(tzinfo=timezone.utc)


def _load_sat_l1(sat_id: int) -> SatWindow:
    path = (
        RAW_DIR
        / f"cyg{sat_id:02d}.ddmi.s{EPOCH_DATE}-000000-e{EPOCH_DATE}-235959.l1.power-brcs.a32.d33.nc"
    )
    if not path.is_file():
        raise FileNotFoundError(f"Missing L1 file for CYG{sat_id:02d}: {path}")
    with netCDF4.Dataset(path, "r") as nc:
        ref_dt = _parse_time_coverage_start(nc)
        t_rel = np.asarray(nc.variables["ddm_timestamp_utc"][:], dtype=float)
        pos = np.column_stack(
            [
                np.asarray(nc.variables["sc_pos_x"][:], dtype=float),
                np.asarray(nc.variables["sc_pos_y"][:], dtype=float),
                np.asarray(nc.variables["sc_pos_z"][:], dtype=float),
            ]
        )
        vel = np.column_stack(
            [
                np.asarray(nc.variables["sc_vel_x"][:], dtype=float),
                np.asarray(nc.variables["sc_vel_y"][:], dtype=float),
                np.asarray(nc.variables["sc_vel_z"][:], dtype=float),
            ]
        )
    t_unix = ref_dt.timestamp() + t_rel
    good = (
        np.isfinite(t_unix)
        & np.all(np.isfinite(pos), axis=1)
        & np.all(np.isfinite(vel), axis=1)
    )
    return SatWindow(t_unix[good], pos[good], vel[good])


def _sample_on_grid(window: SatWindow, grid_unix: np.ndarray, tol_s: float) -> SatWindow:
    t = window.time_unix
    p = window.pos_ecef_m
    v = window.vel_ecef_mps
    idx = np.searchsorted(t, grid_unix)
    out_pos = np.full((grid_unix.size, 3), np.nan, dtype=float)
    out_vel = np.full((grid_unix.size, 3), np.nan, dtype=float)
    for k, g in enumerate(grid_unix):
        candidates: list[tuple[float, int]] = []
        if idx[k] < t.size:
            candidates.append((abs(t[idx[k]] - g), int(idx[k])))
        if idx[k] > 0:
            candidates.append((abs(t[idx[k] - 1] - g), int(idx[k] - 1)))
        if not candidates:
            continue
        dmin, j = min(candidates, key=lambda x: x[0])
        if dmin <= tol_s:
            out_pos[k] = p[j]
            out_vel[k] = v[j]
    mask = np.all(np.isfinite(out_pos), axis=1) & np.all(np.isfinite(out_vel), axis=1)
    return SatWindow(grid_unix[mask], out_pos[mask], out_vel[mask])


def _mean_elements_at_epoch(
    osc_hist: dict[str, np.ndarray], times_s: np.ndarray, epoch_index: int = 0
) -> ClassicalElements:
    t = np.asarray(times_s, dtype=float).reshape(-1)
    n = t.size
    if n < 3:
        raise ValueError("Need at least three samples for local mean conversion.")
    k = int(epoch_index)
    dt = float(np.median(np.diff(t)))
    a_ref = float(osc_hist["sma_m"][k])
    period_s = 2.0 * np.pi * np.sqrt(a_ref**3 / MU_EARTH)
    n_orbit = max(int(round(1.0 * period_s / dt)), 3)
    sl = slice(k, min(n, k + n_orbit))
    a_osc = float(np.mean(np.asarray(osc_hist["sma_m"][sl], dtype=float)))
    e_osc = float(np.mean(np.asarray(osc_hist["ecc"][sl], dtype=float)))
    i_osc = float(np.mean(np.asarray(osc_hist["inc_rad"][sl], dtype=float)))
    raan_osc = float(np.mean(np.unwrap(np.asarray(osc_hist["raan_rad"][sl], dtype=float))))
    argp_osc = float(np.mean(np.unwrap(np.asarray(osc_hist["argp_rad"][sl], dtype=float))))
    nu_epoch = float(osc_hist["nu_rad"][k])
    return osculating_kepler_to_mean_line(a_osc, e_osc, i_osc, raan_osc, argp_osc, nu_epoch)


def _classical_list_from_roe_hist(
    chief_hist: dict[str, np.ndarray],
    dep_hist: dict[str, np.ndarray] | None = None,
) -> list[ClassicalElements] | tuple[list[ClassicalElements], list[ClassicalElements]]:
    keys = ("sma_m", "ecc", "inc_rad", "argp_rad", "raan_rad", "M_rad")
    n = len(chief_hist["sma_m"])
    chief_cls = [
        ClassicalElements(*(float(chief_hist[k][i]) for k in keys)) for i in range(n)
    ]
    if dep_hist is None:
        return chief_cls
    dep_cls = [ClassicalElements(*(float(dep_hist[k][i]) for k in keys)) for i in range(n)]
    return chief_cls, dep_cls


def _rtn_basis(r_eci: np.ndarray, v_eci: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    or_hat = r_eci / np.linalg.norm(r_eci)
    h = np.cross(r_eci, v_eci)
    on_hat = h / np.linalg.norm(h)
    ot_hat = np.cross(on_hat, or_hat)
    return or_hat, ot_hat, on_hat


def _true_relative_rtn(
    r_chief: np.ndarray, v_chief: np.ndarray, r_dep: np.ndarray
) -> np.ndarray:
    n = r_chief.shape[0]
    out = np.zeros((n, 3), dtype=float)
    for k in range(n):
        er, et, en = _rtn_basis(r_chief[k], v_chief[k])
        dr = r_dep[k] - r_chief[k]
        out[k] = [np.dot(dr, er), np.dot(dr, et), np.dot(dr, en)]
    return out


def _load_cyg02_mean_chief() -> ClassicalElements:
    return _load_cyg_mean_chief(SAT_CHIEF)


def add_chief_arguments(parser) -> None:
    """Optional chief that replaces the CYGNSS L1 mean orbit.

    ``--chief-elements`` is a mean orbit at the pipeline epoch, in metres and
    radians: semimajor axis, eccentricity, inclination, right ascension,
    argument of perigee, mean anomaly. ``--chief-tle`` is a two-line element
    set; its mean elements are advanced to the pipeline epoch.
    """
    parser.add_argument(
        "--chief-elements",
        type=float,
        nargs=6,
        default=None,
        metavar=("A_M", "E", "I_RAD", "RAAN_RAD", "ARGP_RAD", "M_RAD"),
        help="Mean classical chief at the pipeline epoch, SI units",
    )
    parser.add_argument(
        "--chief-tle",
        nargs=2,
        default=None,
        metavar=("LINE1", "LINE2"),
        help="NORAD two-line element set for the chief",
    )


def _classical_chief(values) -> ClassicalElements:
    a_m, ecc, inc, raan, argp, mean_anom = (float(v) for v in values)
    if a_m <= R_EARTH:
        raise ValueError(f"Semimajor axis {a_m:.3f} m is inside the Earth.")
    if not 0.0 <= ecc < 1.0:
        raise ValueError(f"Eccentricity must be in [0, 1), got {ecc}.")
    return ClassicalElements(a_m, ecc, inc, argp, raan, mean_anom)


def _pipeline_dyn_time() -> float:
    from tx_orbit_j2 import _date_to_jd, jd_to_dyn_time

    epoch = EPOCH_UTC
    jd = _date_to_jd(epoch.year, epoch.month, epoch.day)
    frac = (epoch.hour * 3600.0 + epoch.minute * 60.0 + epoch.second) / 86400.0
    return jd_to_dyn_time(jd + frac)


def chief_from_tle(line1: str, line2: str) -> ClassicalElements:
    """Mean classical chief from a TLE, evaluated at the pipeline epoch."""
    from j2_roe_core import chief_secular_at_time
    from tx_orbit_j2 import tle_to_j2_elements

    elements = tle_to_j2_elements(line1, line2)
    at_tle_epoch = ClassicalElements(
        float(elements.mean_semi_major_axis),
        float(elements.eccentricity),
        float(elements.inclination),
        float(elements.argument_of_perigee_epoch),
        float(elements.right_ascension_epoch),
        float(elements.mean_anomaly_epoch),
    )
    return chief_secular_at_time(at_tle_epoch, _pipeline_dyn_time() - float(elements.epoch))


def load_chief(args) -> ClassicalElements:
    """Chief mean elements from a TLE, classical elements, or a CYGNSS L1 file."""
    elements = getattr(args, "chief_elements", None)
    tle = getattr(args, "chief_tle", None)
    if elements is not None and tle is not None:
        raise ValueError("Pass either --chief-elements or --chief-tle, not both.")
    if elements is not None:
        return _classical_chief(elements)
    if tle is not None:
        return chief_from_tle(tle[0], tle[1])
    sat = getattr(args, "chief_sat", None)
    return _load_cyg_mean_chief(2 if sat is None else int(sat))


def chief_label(args, chief: ClassicalElements) -> str:
    if getattr(args, "chief_tle", None) is not None or getattr(args, "chief_elements", None) is not None:
        return (
            f"a={chief.a / 1000.0:.1f} km, e={chief.e:.4f}, "
            f"i={float(np.degrees(chief.i)):.2f} deg"
        )
    sat = getattr(args, "chief_sat", None)
    return f"CYG{2 if sat is None else int(sat):02d}"


def _load_cyg_mean_chief(sat_id: int) -> ClassicalElements:
    start_unix = EPOCH_UTC.timestamp()
    end_unix = MEAN_WINDOW_END_UTC.timestamp()
    grid_unix = np.arange(start_unix, end_unix + 0.5 * 300.0, 300.0)
    sat = _sample_on_grid(_load_sat_l1(int(sat_id)), grid_unix, MATCH_TOL_S)
    if sat.time_unix.size < 10:
        raise SystemExit(f"Not enough CYG{int(sat_id):02d} samples to form a mean-line chief.")
    t_rel = sat.time_unix - sat.time_unix[0]
    epoch = datetime.fromtimestamp(float(sat.time_unix[0]), tz=timezone.utc)
    r_eci, v_eci = ecef_to_eci_rv(sat.time_unix, sat.pos_ecef_m, sat.vel_ecef_mps)
    osc = rv_to_osculating_coe_teme(epoch, t_rel, r_eci, v_eci)
    return _mean_elements_at_epoch(osc, t_rel, epoch_index=0)
