#!/usr/bin/env python3
"""Validate CYG04-CYG08 relative dynamics over a proximity-event window.

Same methodology as validate_relative_cyg04_cyg08.py; separate outputs only.
"""

from __future__ import annotations

from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path

import matplotlib.pyplot as plt
import netCDF4
import numpy as np

OPTIMIZER_DIR = Path(__file__).resolve().parents[1]
import sys

sys.path.insert(0, str(OPTIMIZER_DIR))

from j2_roe_core import (  # noqa: E402
    ClassicalElements,
    classical_from_osculating,
    delta_lambda_from_deputy,
    inverse_delta_alpha_from_deputy,
    MU_EARTH,
    osculating_kepler_to_mean_line,
    true_anomaly_from_mean,
)
from propagator_orekit.cygnss_onboard import (  # noqa: E402
    ecef_to_eci_rv,
    rv_to_osculating_coe_teme,
)
from propagator_orekit.propagate import (  # noqa: E402
    OrekitPropagationConfig,
    orekit_propagate_rv_history,
)
from roe_propagation import (  # noqa: E402
    propagate_from_chief_and_relative,
    roe_classical_element_histories,
)

CYGNSS_EPOCH = datetime(2000, 1, 1, 0, 0, 0, tzinfo=timezone.utc)

SAT_CHIEF = 4
SAT_DEP = 8
WINDOW_START_UTC = datetime(2026, 2, 12, 5, 0, 0, tzinfo=timezone.utc)
WINDOW_END_UTC = datetime(2026, 2, 12, 11, 10, 0, tzinfo=timezone.utc)
L1_DATE_TAG = "20260212"
SAMPLE_DT_S = 300.0
TRAJ_PLOT_DT_S = 30.0
MATCH_TOL_S = 10.0

RAW_DIR = (
    OPTIMIZER_DIR.parent / "CYGNSS_proximity_app" / "CYGNSS_data" / "raw_data"
)
FIG_DIR = OPTIMIZER_DIR / "validation" / "figures"
FIG_CLASSICAL = FIG_DIR / "classical_elements_cyg04_cyg08_validation.png"
FIG_ERR = FIG_DIR / "relative_position_error_cyg04_cyg08_validation.png"
FIG_TRAJ = FIG_DIR / "relative_trajectory_hill_cyg04_cyg08_validation.png"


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
        / f"cyg{sat_id:02d}.ddmi.s{L1_DATE_TAG}-000000-e{L1_DATE_TAG}-235959.l1.power-brcs.a32.d33.nc"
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
    good = np.isfinite(t_unix) & np.all(np.isfinite(pos), axis=1) & np.all(np.isfinite(vel), axis=1)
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


def _classical_history_from_osc(osc: dict[str, np.ndarray]) -> list[ClassicalElements]:
    out: list[ClassicalElements] = []
    n = len(osc["sma_m"])
    for k in range(n):
        out.append(
            classical_from_osculating(
                float(osc["sma_m"][k]),
                float(osc["ecc"][k]),
                float(osc["inc_rad"][k]),
                float(osc["raan_rad"][k]),
                float(osc["argp_rad"][k]),
                float(osc["nu_rad"][k]),
            )
        )
    return out


def _mean_elements_at_epoch(
    osc_hist: dict[str, np.ndarray], times_s: np.ndarray, epoch_index: int = 0
) -> ClassicalElements:
    t = np.asarray(times_s, dtype=float).reshape(-1)
    n = t.size
    if n < 3:
        raise ValueError("Need at least three samples for local mean conversion.")
    k = int(epoch_index)
    if not (0 <= k < n):
        raise ValueError("epoch_index out of range.")
    dt = float(np.median(np.diff(t)))
    a_ref = float(osc_hist["sma_m"][k])
    period_s = 2.0 * np.pi * np.sqrt(a_ref**3 / MU_EARTH)
    # One complete forward orbit from epoch (no pre-epoch samples available).
    n_orbit = max(int(round(1.0 * period_s / dt)), 3)
    sl = slice(k, min(n, k + n_orbit))
    a_osc = float(np.mean(np.asarray(osc_hist["sma_m"][sl], dtype=float)))
    e_osc = float(np.mean(np.asarray(osc_hist["ecc"][sl], dtype=float)))
    i_osc = float(np.mean(np.asarray(osc_hist["inc_rad"][sl], dtype=float)))
    raan_osc = float(np.mean(np.unwrap(np.asarray(osc_hist["raan_rad"][sl], dtype=float))))
    argp_osc = float(np.mean(np.unwrap(np.asarray(osc_hist["argp_rad"][sl], dtype=float))))
    nu_epoch = float(osc_hist["nu_rad"][k])
    return osculating_kepler_to_mean_line(a_osc, e_osc, i_osc, raan_osc, argp_osc, nu_epoch)


def _relative_roe_hist(
    chief_hist: list[ClassicalElements],
    deputy_hist: list[ClassicalElements],
    *,
    use_true_anomaly: bool = False,
) -> np.ndarray:
    n = len(chief_hist)
    rel = np.zeros((n, 6), dtype=float)
    for k in range(n):
        rel[k] = inverse_delta_alpha_from_deputy(
            chief_hist[k],
            deputy_hist[k],
            use_true_anomaly=use_true_anomaly,
        )
    rel[:, 1] = np.unwrap(rel[:, 1])
    return rel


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


def _roe_to_relpos_first_order(
    chief_hist: list[ClassicalElements], delta_hist: np.ndarray
) -> np.ndarray:
    n = delta_hist.shape[0]
    out = np.zeros((n, 3), dtype=float)
    nu = np.array(
        [float(true_anomaly_from_mean(np.array([c.M], dtype=float), c.e)[0]) for c in chief_hist],
        dtype=float,
    )
    u = np.unwrap(np.array([c.omega for c in chief_hist], dtype=float) + nu)
    delta_u = u - u[0]
    for k in range(n):
        c = chief_hist[k]
        da, dl, dex, dey, dix, diy = delta_hist[k]
        uk = u[k]
        rr = c.a * (da - dex * np.cos(uk) - dey * np.sin(uk))
        rt = c.a * (
            -1.5 * da * delta_u[k]
            + dl
            + 2.0 * dex * np.sin(uk)
            - 2.0 * dey * np.cos(uk)
        )
        rn = c.a * (dix * np.sin(uk) - diy * np.cos(uk))
        out[k] = [rr, rt, rn]
    return out


def _delta0_match_hill_epoch(
    delta_mean: np.ndarray,
    chief_a_m: float,
    rtn_epoch_m: np.ndarray,
) -> np.ndarray:
    """
    Adjust mean-line δα so the first-order map at epoch (u=u0 ⇒ Δu=0) matches Hill RTN.

    Mapping at Δu=0:
      R = a (δα − δe_x),  T = a (δλ − 2 δe_y),  N = a (−δi_y)
    Keep δα, δe_y, δi_x from the mean-line state; solve for δe_x, δλ, δi_y.
    """
    out = np.asarray(delta_mean, dtype=float).copy()
    a = float(chief_a_m)
    r_tgt, t_tgt, n_tgt = (float(rtn_epoch_m[0]), float(rtn_epoch_m[1]), float(rtn_epoch_m[2]))
    da, _dl, _dex, dey, _dix, _diy = out
    out[2] = da - r_tgt / a          # δe_x
    out[1] = t_tgt / a + 2.0 * dey   # δλ
    out[5] = -n_tgt / a              # δi_y
    return out


def _classical_array(hist: list[ClassicalElements]) -> np.ndarray:
    """Pack classical elements as [a_km, e, i_deg, Ω_deg, ω_deg, M_deg]."""
    n = len(hist)
    out = np.zeros((n, 6), dtype=float)
    for k, el in enumerate(hist):
        out[k] = [
            el.a / 1000.0,
            el.e,
            np.rad2deg(el.i),
            np.rad2deg(el.Omega),
            np.rad2deg(el.omega),
            np.rad2deg(el.M),
        ]
    for j in (2, 3, 4, 5):
        out[:, j] = np.rad2deg(np.unwrap(np.deg2rad(out[:, j])))
    return out


def _match_angle_branch(arr_deg: np.ndarray, ref_deg: np.ndarray) -> np.ndarray:
    """Shift by multiplies of 360° so arr starts near ref, then unwrap."""
    out = np.asarray(arr_deg, dtype=float).copy()
    out = out + 360.0 * np.round((float(ref_deg[0]) - float(out[0])) / 360.0)
    return np.rad2deg(np.unwrap(np.deg2rad(out)))


def _plot_classical_elements(
    t_s: np.ndarray,
    chief_onboard: list[ClassicalElements],
    dep_onboard: list[ClassicalElements],
    chief_roe: list[ClassicalElements],
    dep_roe: list[ClassicalElements],
    chief_orekit: list[ClassicalElements],
    dep_orekit: list[ClassicalElements],
    *,
    title: str,
) -> plt.Figure:
    days = np.asarray(t_s, dtype=float) / 86400.0
    on_c = _classical_array(chief_onboard)
    on_d = _classical_array(dep_onboard)
    roe_c = _classical_array(chief_roe)
    roe_d = _classical_array(dep_roe)
    ok_c = _classical_array(chief_orekit)
    ok_d = _classical_array(dep_orekit)
    for j in (2, 3, 4, 5):
        roe_c[:, j] = _match_angle_branch(roe_c[:, j], on_c[:, j])
        roe_d[:, j] = _match_angle_branch(roe_d[:, j], on_d[:, j])
        ok_c[:, j] = _match_angle_branch(ok_c[:, j], on_c[:, j])
        ok_d[:, j] = _match_angle_branch(ok_d[:, j], on_d[:, j])
    series = [
        ("Onboard chief", on_c, "0.35", "-", 1.0),
        ("Onboard deputy", on_d, "0.35", "--", 1.0),
        ("ROE chief", roe_c, "tab:blue", "-", 1.2),
        ("ROE deputy", roe_d, "tab:blue", "--", 1.2),
        ("Orekit chief", ok_c, "tab:green", "-", 1.0),
        ("Orekit deputy", ok_d, "tab:green", "--", 1.0),
    ]
    labels = [
        "a [km]",
        "e [-]",
        "i [deg]",
        "Ω [deg]",
        "ω [deg]",
        "M [deg]",
    ]
    fig, axes = plt.subplots(6, 1, figsize=(11, 14), sharex=True)
    for i, ax in enumerate(axes):
        for name, arr, color, ls, lw in series:
            ax.plot(days, arr[:, i], color=color, ls=ls, lw=lw, label=name)
        ax.set_ylabel(labels[i])
        ax.grid(True, alpha=0.3)
        if i == 0:
            ax.legend(loc="best", fontsize=8, ncol=2)
    axes[-1].set_xlabel("Time since window start [days]")
    fig.suptitle(title, fontsize=11)
    fig.tight_layout()
    return fig


def _plot_position_errors(
    t_s: np.ndarray,
    err_roe_km: np.ndarray,
    err_ok_km: np.ndarray,
) -> plt.Figure:
    days = t_s / 86400.0
    fig, axes = plt.subplots(2, 1, figsize=(11, 8), sharex=True)
    axes[0].plot(days, err_roe_km[:, 0], label="R", color="tab:red")
    axes[0].plot(days, err_roe_km[:, 1], label="T", color="tab:orange")
    axes[0].plot(days, err_roe_km[:, 2], label="N", color="tab:purple")
    axes[0].plot(days, np.linalg.norm(err_roe_km, axis=1), label="|error|", color="black", lw=1.2)
    axes[0].set_ylabel("ROE position error [km]")
    axes[0].grid(True, alpha=0.3)
    axes[0].legend(loc="best", fontsize=9)

    axes[1].plot(days, err_ok_km[:, 0], label="R", color="tab:red")
    axes[1].plot(days, err_ok_km[:, 1], label="T", color="tab:orange")
    axes[1].plot(days, err_ok_km[:, 2], label="N", color="tab:purple")
    axes[1].plot(days, np.linalg.norm(err_ok_km, axis=1), label="|error|", color="black", lw=1.2)
    axes[1].set_ylabel("Orekit position error [km]")
    axes[1].set_xlabel("Time since window start [days]")
    axes[1].grid(True, alpha=0.3)
    axes[1].legend(loc="best", fontsize=9)

    fig.suptitle(
        "Relative position error in chief Hill frame (vs onboard truth)\n"
        "ROE uses first-order δα mapping; Orekit uses propagated Cartesian states",
        fontsize=11,
    )
    fig.tight_layout()
    return fig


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


def _plot_hill_trajectory(
    t_onboard_s: np.ndarray,
    onboard_km: np.ndarray,
    t_dense_s: np.ndarray,
    roe_km: np.ndarray,
    orekit_km: np.ndarray,
    *,
    title: str,
) -> plt.Figure:
    fig = plt.figure(figsize=(14, 16))
    gs = fig.add_gridspec(
        2,
        4,
        height_ratios=[3.0, 1.0],
        hspace=0.38,
        wspace=0.32,
        left=0.06,
        right=0.98,
        top=0.93,
        bottom=0.06,
    )
    ax3d = fig.add_subplot(gs[0, :], projection="3d")
    ax_rt = fig.add_subplot(gs[1, 0])
    ax_rn = fig.add_subplot(gs[1, 1])
    ax_tn = fig.add_subplot(gs[1, 2])
    ax_dist = fig.add_subplot(gs[1, 3])

    days_on = np.asarray(t_onboard_s, dtype=float) / 86400.0
    days_dense = np.asarray(t_dense_s, dtype=float) / 86400.0

    series_dense = [
        ("ROE", roe_km, "tab:blue", 1.3),
        ("Orekit", orekit_km, "tab:green", 1.3),
    ]
    for label, data, color, lw in series_dense:
        r, t, n = data[:, 0], data[:, 1], data[:, 2]
        # Plot as (N, T, R): N horizontal, T depth, R vertical.
        ax3d.plot(n, t, r, color=color, lw=lw, label=label)
        ax_rt.plot(t, r, color=color, lw=lw, label=label)
        ax_rn.plot(t, n, color=color, lw=lw, label=label)
        ax_tn.plot(r, n, color=color, lw=lw, label=label)
        ax_dist.plot(days_dense, np.linalg.norm(data, axis=1), color=color, lw=lw, label=label)

    r0, t0, n0 = onboard_km[:, 0], onboard_km[:, 1], onboard_km[:, 2]
    ax3d.plot(n0, t0, r0, color="0.30", lw=1.4, label="Onboard", zorder=3)
    ax_rt.plot(t0, r0, color="0.30", lw=1.4, label="Onboard", zorder=3)
    ax_rn.plot(t0, n0, color="0.30", lw=1.4, label="Onboard", zorder=3)
    ax_tn.plot(r0, n0, color="0.30", lw=1.4, label="Onboard", zorder=3)
    ax_dist.plot(
        days_on,
        np.linalg.norm(onboard_km, axis=1),
        color="0.30",
        lw=1.4,
        marker="o",
        ms=3.5,
        label="Onboard",
        zorder=3,
    )

    for data, color in ((onboard_km, "0.30"), (roe_km, "tab:blue"), (orekit_km, "tab:green")):
        r_s, t_s, n_s = float(data[0, 0]), float(data[0, 1]), float(data[0, 2])
        ax3d.scatter(n_s, t_s, r_s, color=color, marker="o", s=22, depthshade=True)
        r_e, t_e, n_e = float(data[-1, 0]), float(data[-1, 1]), float(data[-1, 2])
        ax3d.scatter(n_e, t_e, r_e, color=color, marker="x", s=36, depthshade=True)

    all_rtn = np.vstack([onboard_km, roe_km, orekit_km])
    t_span = float(np.ptp(all_rtn[:, 1])) or 1.0
    n_span = float(np.ptp(all_rtn[:, 2])) or 1.0
    r_span = float(np.ptp(all_rtn[:, 0])) or 1.0
    r_min = float(all_rtn[:, 0].min())
    r_max = float(all_rtn[:, 0].max())
    pad = 0.08
    # Shared N/T window + cubic N-T box face => equal km scale on N and T.
    nt_half = 0.5 * max(n_span, t_span) * (1.0 + 2.0 * pad)
    n_mid = 0.5 * (float(all_rtn[:, 2].min()) + float(all_rtn[:, 2].max()))
    t_mid = 0.5 * (float(all_rtn[:, 1].min()) + float(all_rtn[:, 1].max()))
    ax3d.set_xlim(n_mid - nt_half, n_mid + nt_half)
    ax3d.set_ylim(t_mid - nt_half, t_mid + nt_half)
    ax3d.set_zlim(r_min - pad * r_span, r_max + pad * r_span)
    # Equal N/T km scale via matched limits + cubic box; R free (tiny z-range fills height).
    # Square 3D axes and pin to the top of its cell so it does not hang into the bottom row.
    zoom = 1.45
    pos = ax3d.get_position()
    side = min(pos.width, pos.height)
    ax3d.set_position([0.5 - 0.5 * side, pos.y0 + pos.height - side, side, side])
    ax3d.set_box_aspect((1.0, 1.0, 1.0), zoom=zoom)
    ax3d.set_proj_type("ortho")
    ax3d.view_init(elev=30, azim=-60)
    ax3d.set_xlabel("N [km]")
    ax3d.set_ylabel("T [km]")
    ax3d.set_zlabel("R [km]")
    ax3d.legend(loc="upper left", fontsize=9)

    ax_rt.set_xlabel("T [km]")
    ax_rt.set_ylabel("R [km]")
    ax_rt.set_title("R vs T")
    ax_rt.grid(True, alpha=0.3)

    ax_rn.set_xlabel("T [km]")
    ax_rn.set_ylabel("N [km]")
    ax_rn.set_title("N vs T")
    ax_rn.grid(True, alpha=0.3)
    ax_rn.set_xlim(t_mid - nt_half, t_mid + nt_half)
    ax_rn.set_ylim(n_mid - nt_half, n_mid + nt_half)
    # Keep panel same size as siblings (do not use adjustable="box").

    ax_tn.set_xlabel("R [km]")
    ax_tn.set_ylabel("N [km]")
    ax_tn.set_title("N vs R")
    ax_tn.grid(True, alpha=0.3)

    ax_dist.set_xlabel("Time since window start [days]")
    ax_dist.set_ylabel("|Δr| [km]")
    ax_dist.set_title("Relative distance")
    ax_dist.grid(True, alpha=0.3)
    ax_dist.legend(loc="best", fontsize=8)

    # Enforce identical bottom-row panel boxes after all styling.
    bottom_axes = (ax_rt, ax_rn, ax_tn, ax_dist)
    bottom_pos = [ax.get_position() for ax in bottom_axes]
    ref_w = min(p.width for p in bottom_pos)
    ref_h = min(p.height for p in bottom_pos)
    for ax, p in zip(bottom_axes, bottom_pos):
        ax.set_position(
            [
                p.x0 + 0.5 * (p.width - ref_w),
                p.y0 + 0.5 * (p.height - ref_h),
                ref_w,
                ref_h,
            ]
        )

    fig.suptitle(title, fontsize=11)
    return fig


def main() -> None:
    start_unix = WINDOW_START_UTC.timestamp()
    end_unix = WINDOW_END_UTC.timestamp()
    grid_unix = np.arange(start_unix, end_unix + 0.5 * SAMPLE_DT_S, SAMPLE_DT_S)

    sat2 = _sample_on_grid(_load_sat_l1(SAT_CHIEF), grid_unix, MATCH_TOL_S)
    sat7 = _sample_on_grid(_load_sat_l1(SAT_DEP), grid_unix, MATCH_TOL_S)

    common_times = np.intersect1d(sat2.time_unix, sat7.time_unix)
    if common_times.size < 10:
        raise SystemExit("Not enough common CYG04/CYG08 samples in the requested window.")

    def _align(sw: SatWindow, t_common: np.ndarray) -> SatWindow:
        j = np.searchsorted(sw.time_unix, t_common)
        return SatWindow(t_common, sw.pos_ecef_m[j], sw.vel_ecef_mps[j])

    sat2 = _align(sat2, common_times)
    sat7 = _align(sat7, common_times)
    t_rel = common_times - common_times[0]
    epoch = datetime.fromtimestamp(float(common_times[0]), tz=timezone.utc)

    r2_eci, v2_eci = ecef_to_eci_rv(sat2.time_unix, sat2.pos_ecef_m, sat2.vel_ecef_mps)
    r7_eci, v7_eci = ecef_to_eci_rv(sat7.time_unix, sat7.pos_ecef_m, sat7.vel_ecef_mps)

    osc2 = rv_to_osculating_coe_teme(epoch, t_rel, r2_eci, v2_eci)
    osc7 = rv_to_osculating_coe_teme(epoch, t_rel, r7_eci, v7_eci)

    chief_on = _classical_history_from_osc(osc2)
    dep_on = _classical_history_from_osc(osc7)
    rel_on = _relative_roe_hist(chief_on, dep_on, use_true_anomaly=True)

    chief_mean = _mean_elements_at_epoch(osc2, t_rel, epoch_index=0)
    dep_mean = _mean_elements_at_epoch(osc7, t_rel, epoch_index=0)
    delta0 = inverse_delta_alpha_from_deputy(chief_mean, dep_mean, use_true_anomaly=False)
    # Free δλ only: osculating epoch value (kept consistent with CYG02/07 procedure).
    delta0[1] = rel_on[0, 1]
    true_rtn_m = _true_relative_rtn(r2_eci, v2_eci, r7_eci)

    t_prop, states_roe, chief_roe0, _ = propagate_from_chief_and_relative(
        chief_mean, delta0, float(t_rel[-1]), SAMPLE_DT_S
    )
    chief_roe_hist, dep_roe_hist_dict = roe_classical_element_histories(chief_roe0, t_prop, states_roe)
    chief_roe_hist_cls, dep_roe_hist_cls = _classical_list_from_roe_hist(
        chief_roe_hist, dep_roe_hist_dict
    )

    cfg = OrekitPropagationConfig(enable_third_body=True)
    ok2 = orekit_propagate_rv_history(r2_eci[0], v2_eci[0], epoch, t_prop, config=cfg)
    ok7 = orekit_propagate_rv_history(r7_eci[0], v7_eci[0], epoch, t_prop, config=cfg)
    chief_ok = _classical_history_from_osc(ok2["osc"])
    dep_ok = _classical_history_from_osc(ok7["osc"])

    true_rtn = true_rtn_m / 1000.0
    rtn_roe = _roe_to_relpos_first_order(chief_roe_hist_cls, states_roe) / 1000.0
    rtn_ok = _true_relative_rtn(ok2["pos_eci_m"], ok2["vel_eci_mps"], ok7["pos_eci_m"]) / 1000.0
    err_roe = rtn_roe - true_rtn
    err_ok = rtn_ok - true_rtn

    # Denser trajectory samples for visualization only (metrics stay on SAMPLE_DT_S).
    t_dense = np.arange(0.0, float(t_rel[-1]) + 0.5 * TRAJ_PLOT_DT_S, TRAJ_PLOT_DT_S)
    _, states_roe_dense, _, _ = propagate_from_chief_and_relative(
        chief_mean, delta0, float(t_rel[-1]), TRAJ_PLOT_DT_S
    )
    chief_dense_hist, _ = roe_classical_element_histories(chief_roe0, t_dense, states_roe_dense)
    chief_dense_cls = _classical_list_from_roe_hist(chief_dense_hist)
    rtn_roe_dense = _roe_to_relpos_first_order(chief_dense_cls, states_roe_dense) / 1000.0

    ok2_dense = orekit_propagate_rv_history(r2_eci[0], v2_eci[0], epoch, t_dense, config=cfg)
    ok7_dense = orekit_propagate_rv_history(r7_eci[0], v7_eci[0], epoch, t_dense, config=cfg)
    rtn_ok_dense = (
        _true_relative_rtn(ok2_dense["pos_eci_m"], ok2_dense["vel_eci_mps"], ok7_dense["pos_eci_m"])
        / 1000.0
    )

    FIG_DIR.mkdir(parents=True, exist_ok=True)
    fig1 = _plot_classical_elements(
        t_prop,
        chief_on,
        dep_on,
        chief_roe_hist_cls,
        dep_roe_hist_cls,
        chief_ok,
        dep_ok,
        title=(
            "CYG04 (chief) / CYG08 (deputy) classical orbital elements\n"
            "Onboard vs ROE-reconstructed vs Orekit, 2026-02-12 05:00:00 to 11:10:00 UTC"
        ),
    )
    fig1.savefig(FIG_CLASSICAL, dpi=160)
    plt.close(fig1)

    fig2 = _plot_position_errors(t_prop, err_roe, err_ok)
    fig2.savefig(FIG_ERR, dpi=160)
    plt.close(fig2)

    fig3 = _plot_hill_trajectory(
        t_rel,
        true_rtn,
        t_dense,
        rtn_roe_dense,
        rtn_ok_dense,
        title=(
            "CYG04 (chief) / CYG08 (deputy) relative trajectory in chief Hill frame\n"
            "Onboard at L1 sample times; ROE and Orekit at "
            f"{TRAJ_PLOT_DT_S:.0f} s for visualization (comparisons use {SAMPLE_DT_S:.0f} s)"
        ),
    )
    fig3.savefig(FIG_TRAJ, dpi=160)
    plt.close(fig3)

    print("=== CYG04/CYG08 relative validation ===")
    print(f"Window UTC: {WINDOW_START_UTC.isoformat()} to {WINDOW_END_UTC.isoformat()}")
    print(f"Samples: {t_prop.size} at dt={SAMPLE_DT_S:.0f} s")
    print(f"Saved: {FIG_CLASSICAL}")
    print(f"Saved: {FIG_ERR}")
    print(f"Saved: {FIG_TRAJ}")
    print(
        "RMS position error [km]  "
        f"ROE={np.sqrt(np.mean(np.sum(err_roe**2, axis=1))):.3f}, "
        f"Orekit={np.sqrt(np.mean(np.sum(err_ok**2, axis=1))):.3f}"
    )
    print(
        "Epoch Hill error [km]  "
        f"ROE R/T/N={err_roe[0, 0]:.2f}/{err_roe[0, 1]:.2f}/{err_roe[0, 2]:.2f}; "
        f"|ΔT|_window ROE={rtn_roe[-1, 1] - rtn_roe[0, 1]:.1f} vs truth={true_rtn[-1, 1] - true_rtn[0, 1]:.1f}"
    )
    print(
        "ROE IC (mean-line + osculating δλ)  "
        f"δα=[{delta0[0]:.3e}, {delta0[1]:.3e}, {delta0[2]:.3e}, "
        f"{delta0[3]:.3e}, {delta0[4]:.3e}, {delta0[5]:.3e}]"
    )


if __name__ == "__main__":
    main()
