"""
SOCRATES-compatible bistatic specular point on GRS80.

Python port of ``find_specular_point_mpl`` from
``SOCRATES/propagators/src/specular_propagator.c``, plus geometric viability
checks used when declaring a chief–transmitter reflection usable for SoOp.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

# GRS80 (matches ch-problem.tex and SOCRATES specular_propagator.c)
A_GRS80 = 6378137.0
F_GRS80 = 1.0 / 298.257222100882711
B_GRS80 = A_GRS80 * (1.0 - F_GRS80)

EARTH_ROT_RATE = 7.2921159e-5  # rad/s (SOCRATES demo / simplified CWN)

DEFAULT_STEP_GAIN = 200_000.0
DEFAULT_TOL_M = 0.1
DEFAULT_MAX_ITER = 20_000

# Viability thresholds (Snell / line-of-sight)
MAX_INCIDENCE_ANGLE_ERR_RAD = np.deg2rad(1.0)
MAX_BISECTOR_NORMAL_ERR_RAD = np.deg2rad(1.0)
MAX_INCIDENCE_RAD = 0.5 * np.pi  # elevation > 0 at surface


@dataclass(frozen=True)
class SpecularSearchConfig:
    step_gain: float = DEFAULT_STEP_GAIN
    tolerance_m: float = DEFAULT_TOL_M
    max_iterations: int = DEFAULT_MAX_ITER
    # Spherical Alhazen closed-form init, then MPL polish on GRS80.
    use_analytic_init: bool = True


@dataclass(frozen=True)
class SpecularPoint:
    position_ecef_m: np.ndarray
    latitude_rad: float
    longitude_rad: float
    altitude_m: float
    gradient: float
    correction_m: float
    iterations: int
    rx_incidence_rad: float
    tx_incidence_rad: float
    angle_error_rad: float
    bisector_normal_err_rad: float
    converged: bool


@dataclass(frozen=True)
class SpecularViability:
    viable: bool
    reasons: tuple[str, ...]
    specular: SpecularPoint | None


def eci_to_ecef(pos_eci_m: np.ndarray, dyn_time_s: float) -> np.ndarray:
    """Simple z-axis Earth rotation, matching SOCRATES demo inertial_to_ecef."""
    p = np.asarray(pos_eci_m, dtype=float)
    if p.ndim == 1:
        return eci_to_ecef_batch(p.reshape(1, 3), float(dyn_time_s))[0]
    return eci_to_ecef_batch(p, float(dyn_time_s))


def eci_to_ecef_batch(
    pos_eci_m: np.ndarray,
    dyn_time_s: float | np.ndarray,
) -> np.ndarray:
    """
    Batch ECI→ECEF (same simple z-rotation as ``eci_to_ecef``).

    Parameters
    ----------
    pos_eci_m :
        Shape ``(3,)`` or ``(N, 3)``.
    dyn_time_s :
        Scalar DynTime applied to all rows, or length-``N`` array (one time
        per row).
    """
    p = np.asarray(pos_eci_m, dtype=float)
    single = p.ndim == 1
    if single:
        p = p.reshape(1, 3)
    if p.ndim != 2 or p.shape[1] != 3:
        raise ValueError(f"pos_eci_m must be (N,3); got {p.shape}")

    t = np.asarray(dyn_time_s, dtype=float)
    if t.ndim == 0:
        theta = np.full(p.shape[0], EARTH_ROT_RATE * float(t), dtype=float)
    else:
        t = t.reshape(-1)
        if t.size != p.shape[0]:
            raise ValueError(
                f"dyn_time_s length {t.size} != n_positions {p.shape[0]}"
            )
        theta = EARTH_ROT_RATE * t

    c = np.cos(theta)
    s = np.sin(theta)
    x = p[:, 0]
    y = p[:, 1]
    z = p[:, 2]
    out = np.column_stack((c * x + s * y, -s * x + c * y, z))
    return out[0] if single else out


def ecef_to_grs80(ecef_m: np.ndarray) -> tuple[float, float, float]:
    """Closed-form GRS80 geodetic conversion (SOCRATES ecef_to_grs80)."""
    a, f, b = A_GRS80, F_GRS80, B_GRS80
    e2 = f * (2.0 - f)
    ep2 = e2 / (1.0 - e2)
    one_minus_e2 = 1.0 - e2
    x, y, z = float(ecef_m[0]), float(ecef_m[1]), float(ecef_m[2])
    r = np.hypot(x, y)
    e2_ab = a * a - b * b
    z1 = b * z
    ff = 54.0 * z1 * z1
    g = r * r + one_minus_e2 * z * z - e2 * e2_ab
    c = (e2 * e2 * ff) / (g * g)
    s = np.cbrt(1.0 + c + np.sqrt(c * c + 2.0 * c))
    spoly_g = (s + 1.0 / s + 1.0) * g
    p = ff / (3.0 * spoly_g * spoly_g)
    q = np.sqrt(1.0 + 2.0 * e2 * e2 * p)
    qpoly = 1.0 + q
    r0 = -p * e2 * r / qpoly + np.sqrt(
        0.5 * a * a * qpoly / q
        - p * one_minus_e2 * z * z / (q * qpoly)
        - 0.5 * p * r * r
    )
    u = np.sqrt((r - e2 * r0) ** 2 + z * z)
    v = np.sqrt((r - e2 * r0) ** 2 + one_minus_e2 * z * z)
    z0 = b * b / a / v * z
    alt = u * (1.0 - b * b / (a * v))
    lat = np.arctan((z + ep2 * z0) / r)
    lon = np.arctan2(y, x)
    return float(lat), float(lon), float(alt)


def _project_onto_ellipsoid(vec: np.ndarray) -> np.ndarray:
    mag = float(np.linalg.norm(vec))
    if mag <= 0.0:
        raise ValueError("Cannot project zero vector onto ellipsoid.")
    lat = np.arcsin(float(vec[2]) / mag)
    r = A_GRS80 * B_GRS80 / np.sqrt(
        A_GRS80**2 * np.sin(lat) ** 2 + B_GRS80**2 * np.cos(lat) ** 2
    )
    return (r / mag) * np.asarray(vec, dtype=float)


def _surface_normal(rs_ecef: np.ndarray) -> np.ndarray:
    n = np.array(
        [
            2.0 * rs_ecef[0] / (A_GRS80 * A_GRS80),
            2.0 * rs_ecef[1] / (A_GRS80 * A_GRS80),
            2.0 * rs_ecef[2] / (B_GRS80 * B_GRS80),
        ],
        dtype=float,
    )
    return n / np.linalg.norm(n)


def _legacy_inverse_square_init(
    receiver_ecef_m: np.ndarray, transmitter_ecef_m: np.ndarray
) -> np.ndarray:
    """SOCRATES-style 1/r² weighted direction, projected onto GRS80."""
    mag1 = float(np.dot(receiver_ecef_m, receiver_ecef_m))
    mag2 = float(np.dot(transmitter_ecef_m, transmitter_ecef_m))
    return _project_onto_ellipsoid(
        receiver_ecef_m / mag1 + transmitter_ecef_m / mag2
    )


def _sphere_radius_for_init(
    receiver_ecef_m: np.ndarray, transmitter_ecef_m: np.ndarray
) -> float:
    """
    Local osculating radius: GRS80 geocentric radius along the inverse-square
    direction (cheap latitude-dependent sphere).
    """
    seed = _legacy_inverse_square_init(receiver_ecef_m, transmitter_ecef_m)
    return float(np.linalg.norm(seed))


def _quartic_roots_desc(coeffs_high_first: np.ndarray) -> np.ndarray:
    """Roots of a degree-4 polynomial via 4×4 companion eigenvalues (same as ``np.roots``)."""
    a4, a3, a2, a1, a0 = (float(c) for c in coeffs_high_first)
    inv = 1.0 / a4
    b3, b2, b1, b0 = a3 * inv, a2 * inv, a1 * inv, a0 * inv
    companion = np.array(
        [
            [-b3, -b2, -b1, -b0],
            [1.0, 0.0, 0.0, 0.0],
            [0.0, 1.0, 0.0, 0.0],
            [0.0, 0.0, 1.0, 0.0],
        ],
        dtype=float,
    )
    return np.linalg.eigvals(companion)


def specular_point_on_sphere(
    receiver_ecef_m: np.ndarray,
    transmitter_ecef_m: np.ndarray,
    radius_m: float,
) -> np.ndarray | None:
    """
    Closed-form specular point on a sphere of radius ``radius_m`` (Alhazen).

    Uses Eberly's quartic formulation (Geometric Tools). Returns ECEF [m] or
    ``None`` if no valid positive-coefficient root is found.
    """
    r = float(radius_m)
    if r <= 0.0:
        return None
    # Unit-sphere coordinates: points must lie outside the unit sphere.
    a_vec = np.asarray(receiver_ecef_m, dtype=float).reshape(3) / r
    b_vec = np.asarray(transmitter_ecef_m, dtype=float).reshape(3) / r
    na = float(np.linalg.norm(a_vec))
    nb = float(np.linalg.norm(b_vec))
    if na <= 1.0 + 1e-12 or nb <= 1.0 + 1e-12:
        return None

    # Parallel Tx/Rx → nadir reflection.
    cross = np.cross(a_vec, b_vec)
    if float(np.linalg.norm(cross)) < 1e-14:
        return a_vec / na * r

    u = float(np.dot(a_vec, a_vec))
    v = float(np.dot(a_vec, b_vec))
    w = float(np.dot(b_vec, b_vec))
    uw_v2 = u * w - v * v
    coeffs = np.array(
        [
            4.0 * u * uw_v2,
            4.0 * (v * v - u * w),
            u + 2.0 * v + w - 4.0 * u * w,
            2.0 * (w - v),
            w - 1.0,
        ],
        dtype=float,
    )
    if not np.all(np.isfinite(coeffs)) or abs(coeffs[0]) < 1e-30:
        return None

    roots = _quartic_roots_desc(coeffs)
    best_n: np.ndarray | None = None
    best_path = np.inf
    for root in roots:
        if abs(root.imag) > 1e-10:
            continue
        x = float(root.real)
        if x <= 0.0:
            continue
        den = 1.0 + 2.0 * v * x
        if abs(den) < 1e-14:
            continue
        y = (1.0 + x - 2.0 * u * x * x) / den
        if y <= 0.0:
            continue
        n_hat = x * a_vec + y * b_vec
        n_mag = float(np.linalg.norm(n_hat))
        if n_mag <= 0.0:
            continue
        n_hat = n_hat / n_mag
        path = float(np.linalg.norm(a_vec - n_hat) + np.linalg.norm(b_vec - n_hat))
        if path < best_path:
            best_path = path
            best_n = n_hat

    if best_n is None:
        return None
    return best_n * r


def analytic_specular_init(
    receiver_ecef_m: np.ndarray,
    transmitter_ecef_m: np.ndarray,
) -> np.ndarray:
    """
    Sphere-quartic specular estimate, projected onto GRS80 for MPL polish.

    Falls back to the legacy inverse-square init if the quartic fails.
    """
    pos_wr = np.asarray(receiver_ecef_m, dtype=float).reshape(3)
    pos_wt = np.asarray(transmitter_ecef_m, dtype=float).reshape(3)
    radius = _sphere_radius_for_init(pos_wr, pos_wt)
    sph = specular_point_on_sphere(pos_wr, pos_wt, radius)
    if sph is None:
        return _legacy_inverse_square_init(pos_wr, pos_wt)
    return _project_onto_ellipsoid(sph)


def _project_onto_ellipsoid_batch(vec: np.ndarray) -> np.ndarray:
    """Project rows of ``(N, 3)`` onto GRS80 (same rule as scalar project)."""
    v = np.asarray(vec, dtype=float)
    if v.ndim == 1:
        return _project_onto_ellipsoid(v)
    mag = np.linalg.norm(v, axis=1)
    if np.any(mag <= 0.0):
        raise ValueError("Cannot project zero vector onto ellipsoid.")
    lat = np.arcsin(v[:, 2] / mag)
    r = A_GRS80 * B_GRS80 / np.sqrt(
        A_GRS80**2 * np.sin(lat) ** 2 + B_GRS80**2 * np.cos(lat) ** 2
    )
    return (r / mag)[:, None] * v


def _surface_normal_batch(rs_ecef: np.ndarray) -> np.ndarray:
    rs = np.asarray(rs_ecef, dtype=float)
    if rs.ndim == 1:
        return _surface_normal(rs)
    n = np.column_stack(
        (
            2.0 * rs[:, 0] / (A_GRS80 * A_GRS80),
            2.0 * rs[:, 1] / (A_GRS80 * A_GRS80),
            2.0 * rs[:, 2] / (B_GRS80 * B_GRS80),
        )
    )
    return n / np.linalg.norm(n, axis=1, keepdims=True)


def _legacy_inverse_square_init_batch(
    receiver_ecef_m: np.ndarray, transmitter_ecef_m: np.ndarray
) -> np.ndarray:
    pos_wr = np.asarray(receiver_ecef_m, dtype=float).reshape(3)
    pos_wt = np.asarray(transmitter_ecef_m, dtype=float)
    if pos_wt.ndim == 1:
        pos_wt = pos_wt.reshape(1, 3)
    mag1 = float(np.dot(pos_wr, pos_wr))
    mag2 = np.einsum("ij,ij->i", pos_wt, pos_wt)
    return _project_onto_ellipsoid_batch(pos_wr / mag1 + pos_wt / mag2[:, None])


def analytic_specular_init_batch(
    receiver_ecef_m: np.ndarray,
    transmitter_ecef_m: np.ndarray,
) -> np.ndarray:
    """Sphere-quartic init for one receiver vs many transmitters → ``(N, 3)``."""
    pos_wr = np.asarray(receiver_ecef_m, dtype=float).reshape(3)
    pos_wt = np.asarray(transmitter_ecef_m, dtype=float)
    if pos_wt.ndim == 1:
        pos_wt = pos_wt.reshape(1, 3)
    out = np.empty_like(pos_wt)
    for j in range(pos_wt.shape[0]):
        radius = _sphere_radius_for_init(pos_wr, pos_wt[j])
        sph = specular_point_on_sphere(pos_wr, pos_wt[j], radius)
        if sph is None:
            out[j] = _legacy_inverse_square_init(pos_wr, pos_wt[j])
        else:
            out[j] = _project_onto_ellipsoid(sph)
    return out


def find_specular_point_lean(
    receiver_ecef_m: np.ndarray,
    transmitter_ecef_m: np.ndarray,
    *,
    config: SpecularSearchConfig | None = None,
    init_ecef_m: np.ndarray | None = None,
) -> tuple[np.ndarray | None, float, float, float, float]:
    """
    MPL specular without geodetic conversion.

    Optional ``init_ecef_m`` warm-starts MPL (projected onto GRS80). If that
    path fails to converge, falls back to the analytic / legacy init and
    retries once so accuracy is unchanged vs a cold start.

    Returns ``(position_or_None, angle_error, bisector_err, tx_inc, rx_inc)``.
    """
    cfg = config or SpecularSearchConfig()
    pos_wr = np.asarray(receiver_ecef_m, dtype=float).reshape(3)
    pos_wt = np.asarray(transmitter_ecef_m, dtype=float).reshape(3)
    mag1 = float(np.dot(pos_wr, pos_wr))
    mag2 = float(np.dot(pos_wt, pos_wt))
    if mag1 <= 0.0 or mag2 <= 0.0:
        return None, np.nan, np.nan, np.nan, np.nan

    def _cold_init() -> np.ndarray:
        if cfg.use_analytic_init:
            return analytic_specular_init(pos_wr, pos_wt)
        return _legacy_inverse_square_init(pos_wr, pos_wt)

    def _mpl_from(est0: np.ndarray, *, max_iterations: int | None = None) -> tuple[np.ndarray | None, float]:
        est = np.asarray(est0, dtype=float).reshape(3).copy()
        correction = 20.0
        cnt = 0
        hard_cap = int(cfg.max_iterations if max_iterations is None else max_iterations)
        while correction > cfg.tolerance_m and cnt < hard_cap:
            st = est - pos_wt
            sr = est - pos_wr
            mag_st = float(np.linalg.norm(st))
            mag_sr = float(np.linalg.norm(sr))
            if mag_st == 0.0 or mag_sr == 0.0:
                return None, np.inf
            gradi = st / mag_st + sr / mag_sr
            nxt = _project_onto_ellipsoid(est - cfg.step_gain * gradi)
            correction = float(np.linalg.norm(nxt - est))
            est = nxt
            cnt += 1
        if correction > cfg.tolerance_m:
            return None, correction
        return est, correction

    est: np.ndarray | None = None
    if init_ecef_m is not None and np.all(np.isfinite(init_ecef_m)):
        try:
            warm = _project_onto_ellipsoid(np.asarray(init_ecef_m, dtype=float).reshape(3))
            # Fail fast on a bad warm start, then use the full cold budget.
            warm_cap = min(64, int(cfg.max_iterations))
            est, _ = _mpl_from(warm, max_iterations=warm_cap)
        except ValueError:
            est = None
    if est is None:
        est, _ = _mpl_from(_cold_init())
    if est is None:
        return None, np.nan, np.nan, np.nan, np.nan

    st = pos_wt - est
    sr = pos_wr - est
    mag_st = float(np.linalg.norm(st))
    mag_sr = float(np.linalg.norm(sr))
    n_hat = _surface_normal(est)
    bistatic = st / mag_st + sr / mag_sr
    bistatic /= np.linalg.norm(bistatic)
    tx_dir = st / mag_st
    rx_dir = sr / mag_sr
    tx_i = float(np.arccos(np.clip(np.dot(n_hat, tx_dir), -1.0, 1.0)))
    rx_i = float(np.arccos(np.clip(np.dot(n_hat, rx_dir), -1.0, 1.0)))
    b_err = float(np.arccos(np.clip(np.dot(bistatic, n_hat), -1.0, 1.0)))
    return est, tx_i - rx_i, b_err, tx_i, rx_i


def assess_specular_viability_lean(
    receiver_ecef_m: np.ndarray,
    transmitter_ecef_m: np.ndarray,
    *,
    config: SpecularSearchConfig | None = None,
    max_incidence_err_rad: float = MAX_INCIDENCE_ANGLE_ERR_RAD,
    max_bisector_err_rad: float = MAX_BISECTOR_NORMAL_ERR_RAD,
    max_incidence_rad: float = MAX_INCIDENCE_RAD,
    init_ecef_m: np.ndarray | None = None,
) -> tuple[bool, np.ndarray | None]:
    """Lean single-pair viability (no geodetic); returns ``(ok, position|None)``."""
    pos, ang, bis, tx_i, rx_i = find_specular_point_lean(
        receiver_ecef_m,
        transmitter_ecef_m,
        config=config,
        init_ecef_m=init_ecef_m,
    )
    if pos is None:
        return False, None
    if abs(ang) > max_incidence_err_rad:
        return False, None
    if bis > max_bisector_err_rad:
        return False, None
    if not (tx_i < max_incidence_rad and rx_i < max_incidence_rad):
        return False, None
    n_hat = _surface_normal(pos)
    rx_dir = np.asarray(receiver_ecef_m, dtype=float) - pos
    tx_dir = np.asarray(transmitter_ecef_m, dtype=float) - pos
    if float(np.dot(n_hat, rx_dir)) <= 0.0 or float(np.dot(n_hat, tx_dir)) <= 0.0:
        return False, None
    return True, pos


def find_specular_points_lean_batch(
    receiver_ecef_m: np.ndarray,
    transmitter_ecef_m: np.ndarray,
    *,
    config: SpecularSearchConfig | None = None,
    init_ecef_m: np.ndarray | None = None,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """
    Batch MPL specular solve for one receiver and many transmitters.

    Skips geodetic lat/lon/alt (unused by catalog scoring). Optional
    ``init_ecef_m`` ``(N, 3)`` warm-starts rows with finite values; any warm
    start that fails to converge is retried from the analytic/legacy init.
    Returns ``(positions, converged, angle_error_rad, bisector_err_rad,
    tx_incidence_rad, rx_incidence_rad)``.
    """
    cfg = config or SpecularSearchConfig()
    pos_wr = np.asarray(receiver_ecef_m, dtype=float).reshape(3)
    pos_wt = np.asarray(transmitter_ecef_m, dtype=float)
    if pos_wt.ndim == 1:
        pos_wt = pos_wt.reshape(1, 3)
    n = pos_wt.shape[0]
    positions = np.full((n, 3), np.nan, dtype=float)
    converged = np.zeros(n, dtype=bool)
    angle_err = np.full(n, np.nan, dtype=float)
    bis_err = np.full(n, np.nan, dtype=float)
    tx_inc = np.full(n, np.nan, dtype=float)
    rx_inc = np.full(n, np.nan, dtype=float)

    mag1 = float(np.dot(pos_wr, pos_wr))
    mag2 = np.einsum("ij,ij->i", pos_wt, pos_wt)
    valid0 = (mag1 > 0.0) & (mag2 > 0.0)
    if not np.any(valid0):
        return positions, converged, angle_err, bis_err, tx_inc, rx_inc

    idx = np.flatnonzero(valid0)
    wt = pos_wt[idx]
    if cfg.use_analytic_init:
        cold = analytic_specular_init_batch(pos_wr, wt)
    else:
        cold = _legacy_inverse_square_init_batch(pos_wr, wt)
    est = cold.copy()
    warm_mask = np.zeros(idx.size, dtype=bool)
    if init_ecef_m is not None:
        init_all = np.asarray(init_ecef_m, dtype=float)
        if init_all.shape == (n, 3):
            init_sub = init_all[idx]
            has = np.all(np.isfinite(init_sub), axis=1)
            if np.any(has):
                est[has] = _project_onto_ellipsoid_batch(init_sub[has])
                warm_mask = has

    def _mpl_subset(active0: np.ndarray, *, max_iterations: int | None = None) -> np.ndarray:
        active = active0.copy()
        correction = np.full(idx.size, np.inf, dtype=float)
        cnt = 0
        hard_cap = int(cfg.max_iterations if max_iterations is None else max_iterations)
        while np.any(active) and cnt < hard_cap:
            aidx = np.flatnonzero(active)
            st = est[aidx] - wt[aidx]
            sr = est[aidx] - pos_wr
            mag_st = np.linalg.norm(st, axis=1)
            mag_sr = np.linalg.norm(sr, axis=1)
            bad = (mag_st == 0.0) | (mag_sr == 0.0)
            if np.any(bad):
                active[aidx[bad]] = False
                aidx = aidx[~bad]
                if aidx.size == 0:
                    break
                st = est[aidx] - wt[aidx]
                sr = est[aidx] - pos_wr
                mag_st = np.linalg.norm(st, axis=1)
                mag_sr = np.linalg.norm(sr, axis=1)
            gradi = st / mag_st[:, None] + sr / mag_sr[:, None]
            corr_est = est[aidx] - cfg.step_gain * gradi
            nxt = _project_onto_ellipsoid_batch(corr_est)
            step = np.linalg.norm(nxt - est[aidx], axis=1)
            est[aidx] = nxt
            correction[aidx] = step
            active[aidx] = step > cfg.tolerance_m
            cnt += 1
        out = np.zeros(idx.size, dtype=bool)
        out[active0] = correction[active0] <= cfg.tolerance_m
        return out

    # Warm rows: short budget; everyone else: full. Then cold-retry warm failures.
    warm_cap = min(64, int(cfg.max_iterations))
    done = np.zeros(idx.size, dtype=bool)
    if np.any(warm_mask):
        done |= _mpl_subset(warm_mask, max_iterations=warm_cap)
        done |= _mpl_subset(~warm_mask)
    else:
        done |= _mpl_subset(np.ones(idx.size, dtype=bool))
    retry = warm_mask & ~done
    if np.any(retry):
        est[retry] = cold[retry]
        done |= _mpl_subset(retry)

    if not np.any(done):
        return positions, converged, angle_err, bis_err, tx_inc, rx_inc

    didx = np.flatnonzero(done)
    est_d = est[didx]
    wt_d = wt[didx]
    st = wt_d - est_d
    sr = pos_wr - est_d
    mag_st = np.linalg.norm(st, axis=1)
    mag_sr = np.linalg.norm(sr, axis=1)
    ok = (mag_st > 0.0) & (mag_sr > 0.0)
    didx = didx[ok]
    if didx.size == 0:
        return positions, converged, angle_err, bis_err, tx_inc, rx_inc
    est_d = est[didx]
    wt_d = wt[didx]
    st = wt_d - est_d
    sr = pos_wr - est_d
    mag_st = np.linalg.norm(st, axis=1)
    mag_sr = np.linalg.norm(sr, axis=1)
    n_hat = _surface_normal_batch(est_d)
    bistatic = st / mag_st[:, None] + sr / mag_sr[:, None]
    bistatic /= np.linalg.norm(bistatic, axis=1, keepdims=True)
    tx_dir = st / mag_st[:, None]
    rx_dir = sr / mag_sr[:, None]
    tx_i = np.arccos(np.clip(np.einsum("ij,ij->i", n_hat, tx_dir), -1.0, 1.0))
    rx_i = np.arccos(np.clip(np.einsum("ij,ij->i", n_hat, rx_dir), -1.0, 1.0))
    b_err = np.arccos(np.clip(np.einsum("ij,ij->i", bistatic, n_hat), -1.0, 1.0))

    gidx = idx[didx]
    positions[gidx] = est_d
    converged[gidx] = True
    angle_err[gidx] = tx_i - rx_i
    bis_err[gidx] = b_err
    tx_inc[gidx] = tx_i
    rx_inc[gidx] = rx_i
    return positions, converged, angle_err, bis_err, tx_inc, rx_inc


def assess_specular_viability_batch(
    receiver_ecef_m: np.ndarray,
    transmitter_ecef_m: np.ndarray,
    *,
    config: SpecularSearchConfig | None = None,
    max_incidence_err_rad: float = MAX_INCIDENCE_ANGLE_ERR_RAD,
    max_bisector_err_rad: float = MAX_BISECTOR_NORMAL_ERR_RAD,
    max_incidence_rad: float = MAX_INCIDENCE_RAD,
    skip_los_check: bool = False,
    init_ecef_m: np.ndarray | None = None,
) -> tuple[np.ndarray, np.ndarray]:
    """
    Batch viability for one receiver vs many Tx.

    Returns ``(viable_mask, specular_ecef)`` with shape ``(N,)`` / ``(N, 3)``
    (NaN rows where not viable). Skips geodetic conversion.
    """
    pos_wr = np.asarray(receiver_ecef_m, dtype=float).reshape(3)
    pos_wt = np.asarray(transmitter_ecef_m, dtype=float)
    if pos_wt.ndim == 1:
        pos_wt = pos_wt.reshape(1, 3)
    n = pos_wt.shape[0]
    viable = np.zeros(n, dtype=bool)
    r_sp = np.full((n, 3), np.nan, dtype=float)

    work = np.ones(n, dtype=bool)
    if not skip_los_check:
        work = has_grs80_line_of_sight_batch(pos_wr, pos_wt)
        if not np.any(work):
            return viable, r_sp

    widx = np.flatnonzero(work)
    init_sub = None
    if init_ecef_m is not None:
        init_all = np.asarray(init_ecef_m, dtype=float)
        if init_all.shape == (n, 3):
            init_sub = init_all[widx]
    pos, conv, ang, bis, tx_i, rx_i = find_specular_points_lean_batch(
        pos_wr, pos_wt[widx], config=config, init_ecef_m=init_sub
    )
    ok = conv.copy()
    ok &= np.abs(ang) <= max_incidence_err_rad
    ok &= bis <= max_bisector_err_rad
    ok &= (tx_i < max_incidence_rad) & (rx_i < max_incidence_rad)
    if np.any(ok):
        oidx = np.flatnonzero(ok)
        n_hat = _surface_normal_batch(pos[oidx])
        rx_dir = pos_wr - pos[oidx]
        tx_dir = pos_wt[widx[oidx]] - pos[oidx]
        above = (np.einsum("ij,ij->i", n_hat, rx_dir) > 0.0) & (
            np.einsum("ij,ij->i", n_hat, tx_dir) > 0.0
        )
        oidx = oidx[above]
        gidx = widx[oidx]
        viable[gidx] = True
        r_sp[gidx] = pos[oidx]
    return viable, r_sp


def find_specular_point(
    receiver_ecef_m: np.ndarray,
    transmitter_ecef_m: np.ndarray,
    *,
    config: SpecularSearchConfig | None = None,
) -> SpecularPoint:
    """
    Minimize path length F = ||rs-rc|| + ||rs-rt|| on the GRS80 ellipsoid
    via fixed-gain projected gradient descent (SOCRATES FindSP_UD / MPL).

    Default path: spherical Alhazen closed-form init, then short MPL polish.
    """
    cfg = config or SpecularSearchConfig()
    pos_wr = np.asarray(receiver_ecef_m, dtype=float).reshape(3)
    pos_wt = np.asarray(transmitter_ecef_m, dtype=float).reshape(3)

    mag1 = float(np.dot(pos_wr, pos_wr))
    mag2 = float(np.dot(pos_wt, pos_wt))
    if mag1 <= 0.0 or mag2 <= 0.0:
        return _failed_specular()

    if cfg.use_analytic_init:
        est = analytic_specular_init(pos_wr, pos_wt)
    else:
        est = _legacy_inverse_square_init(pos_wr, pos_wt)

    correction = 20.0
    cnt = 0
    gradi = np.zeros(3, dtype=float)
    hard_cap = int(cfg.max_iterations)

    while correction > cfg.tolerance_m and cnt < hard_cap:
        st = est - pos_wt
        sr = est - pos_wr
        mag_st = float(np.linalg.norm(st))
        mag_sr = float(np.linalg.norm(sr))
        if mag_st == 0.0 or mag_sr == 0.0:
            return _failed_specular()
        gradi = st / mag_st + sr / mag_sr
        corr_est = est - cfg.step_gain * gradi
        nxt = _project_onto_ellipsoid(corr_est)
        correction = float(np.linalg.norm(nxt - est))
        est = nxt
        cnt += 1

    converged = correction <= cfg.tolerance_m
    if not converged:
        return _failed_specular(iterations=cnt, correction_m=correction)

    st = pos_wt - est
    sr = pos_wr - est
    mag_st = float(np.linalg.norm(st))
    mag_sr = float(np.linalg.norm(sr))
    n_hat = _surface_normal(est)
    bistatic = st / mag_st + sr / mag_sr
    bistatic /= np.linalg.norm(bistatic)

    tx_dir = st / mag_st  # surface → transmitter
    rx_dir = sr / mag_sr  # surface → receiver
    tx_inc = float(np.arccos(np.clip(np.dot(n_hat, tx_dir), -1.0, 1.0)))
    rx_inc = float(np.arccos(np.clip(np.dot(n_hat, rx_dir), -1.0, 1.0)))
    bis_err = float(np.arccos(np.clip(np.dot(bistatic, n_hat), -1.0, 1.0)))
    lat, lon, alt = ecef_to_grs80(est)

    return SpecularPoint(
        position_ecef_m=est.copy(),
        latitude_rad=lat,
        longitude_rad=lon,
        altitude_m=alt,
        gradient=float(np.linalg.norm(gradi)),
        correction_m=correction,
        iterations=cnt,
        rx_incidence_rad=rx_inc,
        tx_incidence_rad=tx_inc,
        angle_error_rad=tx_inc - rx_inc,
        bisector_normal_err_rad=bis_err,
        converged=True,
    )


def _failed_specular(*, iterations: int = 0, correction_m: float = np.inf) -> SpecularPoint:
    return SpecularPoint(
        position_ecef_m=np.full(3, np.nan),
        latitude_rad=float("nan"),
        longitude_rad=float("nan"),
        altitude_m=float("nan"),
        gradient=float("nan"),
        correction_m=float(correction_m),
        iterations=int(iterations),
        rx_incidence_rad=float("nan"),
        tx_incidence_rad=float("nan"),
        angle_error_rad=float("nan"),
        bisector_normal_err_rad=float("nan"),
        converged=False,
    )


def has_grs80_line_of_sight(
    r1_ecef_m: np.ndarray,
    r2_ecef_m: np.ndarray,
) -> bool:
    """
    True if the straight segment between two ECEF points does not intersect GRS80.

    Scales the ellipsoid to the unit sphere and solves the quadratic line–sphere
    problem. Used as a cheap gate before the specular path-length descent: without
    chief–transmitter LOS there is no usable bistatic reflection.
    """
    return bool(
        has_grs80_line_of_sight_batch(
            np.asarray(r1_ecef_m, dtype=float).reshape(3),
            np.asarray(r2_ecef_m, dtype=float).reshape(1, 3),
        )[0]
    )


def has_grs80_line_of_sight_batch(
    r1_ecef_m: np.ndarray,
    r2_ecef_m: np.ndarray,
) -> np.ndarray:
    """
    Batch LOS gate: one receiver ``r1`` against many transmitters ``r2``.

    Returns a boolean array of shape ``(N,)`` with the same semantics as
    ``has_grs80_line_of_sight``.
    """
    scale = np.array([1.0 / A_GRS80, 1.0 / A_GRS80, 1.0 / B_GRS80], dtype=float)
    r1 = np.asarray(r1_ecef_m, dtype=float).reshape(3)
    r2 = np.asarray(r2_ecef_m, dtype=float)
    if r2.ndim == 1:
        r2 = r2.reshape(1, 3)
    p = r1 * scale
    d = r2 * scale - p
    a_coef = np.einsum("ij,ij->i", d, d)
    b_coef = 2.0 * (d @ p)
    c_coef = float(np.dot(p, p)) - 1.0
    disc = b_coef * b_coef - 4.0 * a_coef * c_coef

    out = np.ones(r2.shape[0], dtype=bool)
    # Degenerate / no real intersection → clear LOS
    mask = (a_coef > 0.0) & (disc > 0.0)
    if not np.any(mask):
        return out

    sqrt_disc = np.sqrt(disc[mask])
    inv_2a = 0.5 / a_coef[mask]
    s1 = (-b_coef[mask] - sqrt_disc) * inv_2a
    s2 = (-b_coef[mask] + sqrt_disc) * inv_2a
    eps = 1.0e-12
    occulted = ((s1 > eps) & (s1 < 1.0 - eps)) | ((s2 > eps) & (s2 < 1.0 - eps))
    out[mask] = ~occulted
    return out


def assess_specular_viability(
    receiver_ecef_m: np.ndarray,
    transmitter_ecef_m: np.ndarray,
    *,
    config: SpecularSearchConfig | None = None,
    max_incidence_err_rad: float = MAX_INCIDENCE_ANGLE_ERR_RAD,
    max_bisector_err_rad: float = MAX_BISECTOR_NORMAL_ERR_RAD,
    max_incidence_rad: float = MAX_INCIDENCE_RAD,
    skip_los_check: bool = False,
) -> SpecularViability:
    """
    Viable specular geometry for a chief–transmitter pair if:

    0. Chief–transmitter straight-line visibility past GRS80 (cheap gate)
    1. Projected path-length descent converges on GRS80
    2. |θ_t − θ_c| is below threshold (bistatic / Snell)
    3. Bisector aligns with local surface normal
    4. Both incidence angles are < 90° (surface elevation > 0°; no Earth occultation
       of the surface rays)

    Set ``skip_los_check=True`` when the caller already applied
    ``has_grs80_line_of_sight`` / ``has_grs80_line_of_sight_batch``.
    """
    if not skip_los_check and not has_grs80_line_of_sight(
        receiver_ecef_m, transmitter_ecef_m
    ):
        return SpecularViability(False, ("no_chief_tx_line_of_sight",), None)

    sp = find_specular_point(receiver_ecef_m, transmitter_ecef_m, config=config)
    reasons: list[str] = []
    if not sp.converged:
        reasons.append("solver_did_not_converge")
        return SpecularViability(False, tuple(reasons), sp)

    if abs(sp.angle_error_rad) > max_incidence_err_rad:
        reasons.append("incidence_angle_mismatch")
    if sp.bisector_normal_err_rad > max_bisector_err_rad:
        reasons.append("bisector_normal_misalignment")
    if not (sp.tx_incidence_rad < max_incidence_rad and sp.rx_incidence_rad < max_incidence_rad):
        reasons.append("incidence_not_above_horizon")

    # Explicit ray direction check (unit ray from surface dots outward normal > 0)
    n_hat = _surface_normal(sp.position_ecef_m)
    rx_dir = np.asarray(receiver_ecef_m, dtype=float) - sp.position_ecef_m
    tx_dir = np.asarray(transmitter_ecef_m, dtype=float) - sp.position_ecef_m
    if float(np.dot(n_hat, rx_dir)) <= 0.0 or float(np.dot(n_hat, tx_dir)) <= 0.0:
        if "incidence_not_above_horizon" not in reasons:
            reasons.append("ray_occulted_by_earth")

    return SpecularViability(len(reasons) == 0, tuple(reasons), sp)
