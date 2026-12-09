"""
Keplerian orbit propagation with J2 secular + short-period effects.

Logic is ported from SOCRATES standalone propagator (orbit_propagator.c) and
42 orbkit TLE parsing (TLE2MeanEph / MeanEph2RV).
"""

from __future__ import annotations

from dataclasses import dataclass
from datetime import datetime, timedelta
from typing import Iterable

import numpy as np

# Match SOCRATES TLE2MeanEph / 42 Earth constants
MU_EARTH = 3.986005e14  # m^3/s^2
J2_EARTH = 1.08262998905e-3
R_EARTH = 6378.137e3  # m
J2000_JD = 2451545.0
SECONDS_PER_DAY = 86400.0
TWOPI = 2.0 * np.pi
D2R = np.pi / 180.0

SUPPORTED_TX_CONSTELLATIONS = (
    "MUOS",
    "ORBCOMM",
    "GPS",
    "GLONASS",
    "Galileo",
    "Beidou",
    "NOAA",
    "Starlink",
    "Iridium",
    "SWARM",
    "METEOR",
    "Xona",
)


@dataclass(frozen=True)
class J2OrbitElements:
    """Mean-element state for propagate_orbit_j2 (SI units, radians)."""

    mu: float
    eccentricity: float
    inclination: float
    right_ascension_epoch: float
    argument_of_perigee_epoch: float
    mean_anomaly_epoch: float
    mean_motion: float
    mean_semi_major_axis: float
    epoch: float  # DynTime [s since J2000 TT]
    raan_rate: float
    arg_perigee_rate: float
    j2_rw2_over_a: float


@dataclass(frozen=True)
class OrbitStateECI:
    position: np.ndarray  # (3,) m
    velocity: np.ndarray  # (3,) m/s
    true_anomaly: float


def _doy_to_month_day(year: int, doy: int) -> tuple[int, int]:
    dt = datetime(year, 1, 1) + timedelta(days=doy - 1)
    return dt.month, dt.day


def _date_to_jd(year: int, month: int, day: int) -> float:
    if month <= 2:
        year -= 1
        month += 12
    a = year // 100
    b = 2 - a + a // 4
    return (
        int(365.25 * (year + 4716))
        + int(30.6001 * (month + 1))
        + day
        + b
        - 1524.5
    )


def jd_to_dyn_time(jd: float, leap_sec: float = 37.0) -> float:
    """Seconds since J2000 (TT), consistent with SOCRATES 42 DynTime."""
    return (jd - J2000_JD) * SECONDS_PER_DAY + leap_sec + 32.184


def tle_epoch_jd(line1: str) -> float:
    year_2 = int(line1[18:20])
    year = 2000 + year_2 if year_2 < 57 else 1900 + year_2
    float_doy = float(line1[20:32].strip())
    doy = int(float_doy)
    frac_day = float_doy - doy
    month, day = _doy_to_month_day(year, doy)
    return _date_to_jd(year, month, day) + frac_day


def _mean_anomaly_to_true(mean_anom: float, ecc: float) -> float:
    return float(
        _mean_anomaly_to_true_vec(
            np.asarray([mean_anom], dtype=float),
            np.asarray([ecc], dtype=float),
        )[0]
    )


def _mean_anomaly_to_true_vec(
    mean_anom: np.ndarray, ecc: np.ndarray | float
) -> np.ndarray:
    """Vectorized Kepler solve (same clip / stop as the scalar Newton loop)."""
    M = np.asarray(mean_anom, dtype=float)
    e = np.asarray(ecc, dtype=float)
    if e.ndim == 0:
        e = np.full_like(M, float(e))
    E = M.copy()
    for _ in range(100):
        f = E - e * np.sin(E) - M
        fp = 1.0 - e * np.cos(E)
        d_e = np.clip(f / fp, -0.1, 0.1)
        E = E - d_e
        if float(np.max(np.abs(f))) < 1.0e-12 and float(np.max(np.abs(d_e))) < 1.0e-12:
            break
    return 2.0 * np.arctan(np.sqrt((1.0 + e) / (1.0 - e)) * np.tan(0.5 * E))


def j2_rates_from_mean_elements(
    mean_motion: float,
    mean_sma: float,
    slr: float,
    inc: float,
    *,
    enable_j2: bool,
) -> tuple[float, float, float]:
    if not enable_j2:
        return 0.0, 0.0, 0.0
    coef = 1.5 * J2_EARTH * R_EARTH * R_EARTH / (slr * slr) * mean_motion
    raan_rate = -coef * np.cos(inc)
    argp_rate = coef * (2.0 - 2.5 * np.sin(inc) ** 2)
    j2_rw2_over_a = J2_EARTH * R_EARTH * R_EARTH / mean_sma
    return raan_rate, argp_rate, j2_rw2_over_a


def tle_to_j2_elements(
    line1: str,
    line2: str,
    *,
    enable_j2: bool = True,
    leap_sec: float = 37.0,
) -> J2OrbitElements:
    """
    Parse a NORAD TLE pair into J2 mean-orbit elements (SOCRATES TLE2MeanEph).
    """
    line1 = line1.rstrip("\n")
    line2 = line2.rstrip("\n")

    inc = float(line2[8:16]) * D2R
    raan = float(line2[17:25]) * D2R
    ecc = float(line2[26:33].strip()) * 1.0e-7
    argp = float(line2[34:42]) * D2R
    mean_anom = float(line2[43:51]) * D2R
    mean_motion = float(line2[52:63]) * TWOPI / SECONDS_PER_DAY

    epoch = jd_to_dyn_time(tle_epoch_jd(line1), leap_sec=leap_sec)
    mean_sma = (MU_EARTH / (mean_motion * mean_motion)) ** (1.0 / 3.0)
    slr = mean_sma * (1.0 - ecc * ecc)

    raan_rate, argp_rate, j2_rw2 = j2_rates_from_mean_elements(
        mean_motion, mean_sma, slr, inc, enable_j2=enable_j2
    )

    return J2OrbitElements(
        mu=MU_EARTH,
        eccentricity=ecc,
        inclination=inc,
        right_ascension_epoch=raan,
        argument_of_perigee_epoch=argp,
        mean_anomaly_epoch=mean_anom,
        mean_motion=mean_motion,
        mean_semi_major_axis=mean_sma,
        epoch=epoch,
        raan_rate=raan_rate,
        arg_perigee_rate=argp_rate,
        j2_rw2_over_a=j2_rw2,
    )


def propagate_orbit_j2(elements: J2OrbitElements, dyn_time: float) -> OrbitStateECI:
    """
    Propagate mean elements to ECI position/velocity at DynTime.

    Port of SOCRATES propagators/src/orbit_propagator.c::propagate_orbit_j2.
    """
    dt = dyn_time - elements.epoch

    argp = elements.argument_of_perigee_epoch + elements.arg_perigee_rate * dt
    raan = elements.right_ascension_epoch + elements.raan_rate * dt
    mean_anom = elements.mean_anomaly_epoch + elements.mean_motion * dt
    true_anom = _mean_anomaly_to_true(mean_anom, elements.eccentricity)

    e = elements.eccentricity
    e2 = e * e
    sin2i = np.sin(elements.inclination) ** 2
    sinw = np.sin(argp + true_anom)
    sin2w = sinw * sinw
    cosnu = np.cos(true_anom)
    g = ((1.0 + e * cosnu) / (1.0 - e2)) ** 3 * (1.0 - 3.0 * sin2i * sin2w)

    sma = elements.mean_semi_major_axis + elements.j2_rw2_over_a * g
    slr = sma * (1.0 - e2)
    radius = slr / (1.0 + e * cosnu)
    c2 = np.sqrt(elements.mu / slr)
    sth = np.sin(true_anom)
    cth = np.cos(true_anom)

    pr = np.array([radius * cth, radius * sth, 0.0])
    pv = np.array([-c2 * sth, c2 * (e + cth), 0.0])

    c1, s1 = np.cos(raan), np.sin(raan)
    c2i, s2i = np.cos(elements.inclination), np.sin(elements.inclination)
    c3, s3 = np.cos(argp), np.sin(argp)

    cpn = np.array(
        [
            [-s1 * c2i * s3 + c3 * c1, c1 * c2i * s3 + c3 * s1, s2i * s3],
            [-s1 * c2i * c3 - s3 * c1, c1 * c2i * c3 - s3 * s1, s2i * c3],
            [s1 * s2i, -c1 * s2i, c2i],
        ]
    )

    position = pr[0] * cpn[0] + pr[1] * cpn[1]
    velocity = pv[0] * cpn[0] + pv[1] * cpn[1]

    return OrbitStateECI(position=position, velocity=velocity, true_anomaly=true_anom)


def parse_socrates_tle_file(path: str) -> list[tuple[str, str, str]]:
    """
    Read SOCRATES-style TLE file: name line, TLE line 1, TLE line 2, repeat.
    """
    entries: list[tuple[str, str, str]] = []
    with open(path, encoding="utf-8") as f:
        lines = [ln.rstrip("\n") for ln in f if ln.strip()]
    i = 0
    while i + 2 < len(lines):
        name = lines[i].strip()
        line1 = lines[i + 1]
        line2 = lines[i + 2]
        if not line1.startswith("1 ") or not line2.startswith("2 "):
            raise ValueError(f"Malformed TLE block for {name!r} in {path}")
        entries.append((name, line1, line2))
        i += 3
    return entries


def _stack_j2_element_arrays(
    elements: Iterable[J2OrbitElements],
) -> dict[str, np.ndarray]:
    """Pack frozen element fields into parallel arrays for vectorized prop."""
    els = list(elements)
    if not els:
        z = np.zeros(0, dtype=float)
        return {
            "mu": z,
            "e": z,
            "inc": z,
            "raan0": z,
            "argp0": z,
            "m0": z,
            "n": z,
            "a0": z,
            "epoch": z,
            "raan_rate": z,
            "argp_rate": z,
            "j2_rw2_over_a": z,
        }
    return {
        "mu": np.array([el.mu for el in els], dtype=float),
        "e": np.array([el.eccentricity for el in els], dtype=float),
        "inc": np.array([el.inclination for el in els], dtype=float),
        "raan0": np.array([el.right_ascension_epoch for el in els], dtype=float),
        "argp0": np.array([el.argument_of_perigee_epoch for el in els], dtype=float),
        "m0": np.array([el.mean_anomaly_epoch for el in els], dtype=float),
        "n": np.array([el.mean_motion for el in els], dtype=float),
        "a0": np.array([el.mean_semi_major_axis for el in els], dtype=float),
        "epoch": np.array([el.epoch for el in els], dtype=float),
        "raan_rate": np.array([el.raan_rate for el in els], dtype=float),
        "argp_rate": np.array([el.arg_perigee_rate for el in els], dtype=float),
        "j2_rw2_over_a": np.array([el.j2_rw2_over_a for el in els], dtype=float),
    }


def _propagate_j2_from_arrays(
    packed: dict[str, np.ndarray],
    dyn_time: float | np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    """
    Vectorized SOCRATES J2 prop from packed element arrays.

    ``dyn_time`` may be a scalar (shape ``(N, 3)`` out) or length-``T``
    (shape ``(T, N, 3)`` out). Same arithmetic as ``propagate_orbit_j2``.
    """
    e = packed["e"]
    n_sat = int(e.size)
    t = np.asarray(dyn_time, dtype=float)
    if t.ndim == 0:
        dt = float(t) - packed["epoch"]  # (N,)
        argp = packed["argp0"] + packed["argp_rate"] * dt
        raan = packed["raan0"] + packed["raan_rate"] * dt
        mean_anom = packed["m0"] + packed["n"] * dt
        true_anom = _mean_anomaly_to_true_vec(mean_anom, e)
        e2 = e * e
        sin2i = np.sin(packed["inc"]) ** 2
        sinw = np.sin(argp + true_anom)
        sin2w = sinw * sinw
        cosnu = np.cos(true_anom)
        g = ((1.0 + e * cosnu) / (1.0 - e2)) ** 3 * (1.0 - 3.0 * sin2i * sin2w)
        sma = packed["a0"] + packed["j2_rw2_over_a"] * g
        slr = sma * (1.0 - e2)
        radius = slr / (1.0 + e * cosnu)
        c2 = np.sqrt(packed["mu"] / slr)
        sth = np.sin(true_anom)
        cth = np.cos(true_anom)
        pr0 = radius * cth
        pr1 = radius * sth
        pv0 = -c2 * sth
        pv1 = c2 * (e + cth)

        c1 = np.cos(raan)
        s1 = np.sin(raan)
        c2i = np.cos(packed["inc"])
        s2i = np.sin(packed["inc"])
        c3 = np.cos(argp)
        s3 = np.sin(argp)

        # cpn rows as in scalar propagate_orbit_j2
        r00 = -s1 * c2i * s3 + c3 * c1
        r01 = c1 * c2i * s3 + c3 * s1
        r02 = s2i * s3
        r10 = -s1 * c2i * c3 - s3 * c1
        r11 = c1 * c2i * c3 - s3 * s1
        r12 = s2i * c3
        # r2 unused for in-plane pr/pv (pr[2]=pv[2]=0)

        pos = np.column_stack(
            (
                pr0 * r00 + pr1 * r10,
                pr0 * r01 + pr1 * r11,
                pr0 * r02 + pr1 * r12,
            )
        )
        vel = np.column_stack(
            (
                pv0 * r00 + pv1 * r10,
                pv0 * r01 + pv1 * r11,
                pv0 * r02 + pv1 * r12,
            )
        )
        return pos, vel

    # Series: broadcast (T, N)
    t = t.reshape(-1)
    n_t = int(t.size)
    dt = t[:, None] - packed["epoch"][None, :]
    argp = packed["argp0"][None, :] + packed["argp_rate"][None, :] * dt
    raan = packed["raan0"][None, :] + packed["raan_rate"][None, :] * dt
    mean_anom = packed["m0"][None, :] + packed["n"][None, :] * dt
    e2d = np.broadcast_to(e, (n_t, n_sat))
    true_anom = _mean_anomaly_to_true_vec(mean_anom.ravel(), e2d.ravel()).reshape(
        n_t, n_sat
    )
    e2 = e * e
    sin2i = np.sin(packed["inc"]) ** 2
    sinw = np.sin(argp + true_anom)
    sin2w = sinw * sinw
    cosnu = np.cos(true_anom)
    g = ((1.0 + e[None, :] * cosnu) / (1.0 - e2[None, :])) ** 3 * (
        1.0 - 3.0 * sin2i[None, :] * sin2w
    )
    sma = packed["a0"][None, :] + packed["j2_rw2_over_a"][None, :] * g
    slr = sma * (1.0 - e2[None, :])
    radius = slr / (1.0 + e[None, :] * cosnu)
    c2 = np.sqrt(packed["mu"][None, :] / slr)
    sth = np.sin(true_anom)
    cth = np.cos(true_anom)
    pr0 = radius * cth
    pr1 = radius * sth
    pv0 = -c2 * sth
    pv1 = c2 * (e[None, :] + cth)

    c1 = np.cos(raan)
    s1 = np.sin(raan)
    c2i = np.cos(packed["inc"])[None, :]
    s2i = np.sin(packed["inc"])[None, :]
    c3 = np.cos(argp)
    s3 = np.sin(argp)

    r00 = -s1 * c2i * s3 + c3 * c1
    r01 = c1 * c2i * s3 + c3 * s1
    r02 = s2i * s3
    r10 = -s1 * c2i * c3 - s3 * c1
    r11 = c1 * c2i * c3 - s3 * s1
    r12 = s2i * c3

    pos = np.stack(
        (pr0 * r00 + pr1 * r10, pr0 * r01 + pr1 * r11, pr0 * r02 + pr1 * r12),
        axis=-1,
    )
    vel = np.stack(
        (pv0 * r00 + pv1 * r10, pv0 * r01 + pv1 * r11, pv0 * r02 + pv1 * r12),
        axis=-1,
    )
    return pos, vel


def propagate_satellites_j2(
    elements: Iterable[J2OrbitElements],
    dyn_time: float,
    *,
    packed: dict[str, np.ndarray] | None = None,
) -> tuple[np.ndarray, np.ndarray]:
    """Return (positions, velocities) with shape (N, 3) at one DynTime."""
    arrays = packed if packed is not None else _stack_j2_element_arrays(elements)
    return _propagate_j2_from_arrays(arrays, float(dyn_time))


def propagate_satellites_j2_series(
    elements: Iterable[J2OrbitElements],
    dyn_times: np.ndarray,
    *,
    packed: dict[str, np.ndarray] | None = None,
) -> tuple[np.ndarray, np.ndarray]:
    """
    Positions/velocities at many DynTimes.

    Returns arrays of shape ``(n_times, n_sat, 3)``. Same model as
    ``propagate_orbit_j2`` / ``propagate_satellites_j2``.
    """
    arrays = packed if packed is not None else _stack_j2_element_arrays(elements)
    times = np.asarray(dyn_times, dtype=float).reshape(-1)
    return _propagate_j2_from_arrays(arrays, times)
