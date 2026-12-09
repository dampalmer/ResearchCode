#!/usr/bin/env python3
"""
Delay-Doppler map geometry around a bistatic specular point.

Given one transmitter-receiver pair (ECEF position and velocity), this module
finds the GRS80 specular point and evaluates, for every surface point nearby:

* excess delay   tau(S) = [rho(S) - rho(SP)] / c,  rho = |S - r_t| + |S - r_r|
* relative Doppler  f(S) - f(SP),  f = -(1 / lambda) d rho / dt

The surface is static in ECEF, so velocities must be ECEF-relative
(see ``eci_state_to_ecef``). Iso-delay contours are the rings centred on the
specular point; iso-Doppler contours are the near-straight lines across them.
Each (delay ring, Doppler line) pair intersects twice, one point on each side
of the Doppler gradient axis through the specular point; these are the
delay-Doppler ambiguity points, labelled ``k`` and ``k'``.

Standalone: not wired into the end-to-end optimizer.
"""

from __future__ import annotations

import sys
from dataclasses import dataclass, replace
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "formation_optimization"))

from specular_point import (  # noqa: E402
    A_GRS80,
    EARTH_ROT_RATE,
    F_GRS80,
    SpecularPoint,
    _project_onto_ellipsoid_batch,
    _surface_normal,
    ecef_to_grs80,
    eci_to_ecef,
    find_specular_point,
)

C_LIGHT = 299_792_458.0
GPS_L1_HZ = 1_575.42e6
GPS_CA_CHIP_RATE_HZ = 1.023e6
E2_GRS80 = F_GRS80 * (2.0 - F_GRS80)
MEAN_EARTH_RADIUS_M = 6_371_000.0


@dataclass(frozen=True)
class AmbiguityPoints:
    """Intersections of iso-delay rings with iso-Doppler lines."""

    lat_deg: np.ndarray
    lon_deg: np.ndarray
    delay_chips: np.ndarray
    doppler_hz: np.ndarray
    labels: tuple[str, ...]


@dataclass(frozen=True)
class DelayDopplerMap:
    specular: SpecularPoint
    lat_deg: np.ndarray  # (n_lat, n_lon) grid
    lon_deg: np.ndarray  # (n_lat, n_lon) grid
    delay_chips: np.ndarray  # excess delay relative to the specular point
    doppler_hz: np.ndarray  # Doppler relative to the specular point
    delay_levels_chips: np.ndarray
    doppler_levels_hz: np.ndarray
    specular_doppler_hz: float  # absolute Doppler at the specular point
    carrier_hz: float
    chip_rate_hz: float
    ambiguity: AmbiguityPoints

    @property
    def specular_lat_deg(self) -> float:
        return float(np.rad2deg(self.specular.latitude_rad))

    @property
    def specular_lon_deg(self) -> float:
        return float(np.rad2deg(self.specular.longitude_rad))


def eci_state_to_ecef(
    pos_eci_m: np.ndarray,
    vel_eci_mps: np.ndarray,
    dyn_time_s: float,
) -> tuple[np.ndarray, np.ndarray]:
    """ECI state to ECEF with the same z-rotation as ``specular_point.eci_to_ecef``."""
    r_ecef = eci_to_ecef(np.asarray(pos_eci_m, dtype=float), dyn_time_s)
    v_rot = eci_to_ecef(np.asarray(vel_eci_mps, dtype=float), dyn_time_s)
    omega = np.array([0.0, 0.0, EARTH_ROT_RATE])
    return r_ecef, v_rot - np.cross(omega, r_ecef)


def geodetic_to_ecef(
    lat_rad: np.ndarray, lon_rad: np.ndarray, alt_m: np.ndarray | float = 0.0
) -> np.ndarray:
    """GRS80 geodetic to ECEF; returns ``(..., 3)``."""
    lat = np.asarray(lat_rad, dtype=float)
    lon = np.asarray(lon_rad, dtype=float)
    sin_lat = np.sin(lat)
    n = A_GRS80 / np.sqrt(1.0 - E2_GRS80 * sin_lat**2)
    x = (n + alt_m) * np.cos(lat) * np.cos(lon)
    y = (n + alt_m) * np.cos(lat) * np.sin(lon)
    z = (n * (1.0 - E2_GRS80) + alt_m) * sin_lat
    return np.stack((x, y, z), axis=-1)


def _enu_basis(lat_rad: float, lon_rad: float) -> np.ndarray:
    """Rows: east, north, up unit vectors in ECEF."""
    sl, cl = np.sin(lat_rad), np.cos(lat_rad)
    so, co = np.sin(lon_rad), np.cos(lon_rad)
    return np.array(
        [
            [-so, co, 0.0],
            [-sl * co, -sl * so, cl],
            [cl * co, cl * so, sl],
        ]
    )


def bistatic_delay_doppler(
    surface_ecef_m: np.ndarray,
    tx_pos_m: np.ndarray,
    tx_vel_mps: np.ndarray,
    rx_pos_m: np.ndarray,
    rx_vel_mps: np.ndarray,
    carrier_hz: float = GPS_L1_HZ,
) -> tuple[np.ndarray, np.ndarray]:
    """
    Bistatic path length [m] and absolute Doppler [Hz] for static ECEF surface points.

    ``surface_ecef_m`` has shape ``(..., 3)``; outputs have shape ``(...)``.
    """
    s = np.asarray(surface_ecef_m, dtype=float)
    d_t = s - np.asarray(tx_pos_m, dtype=float)
    d_r = s - np.asarray(rx_pos_m, dtype=float)
    rng_t = np.linalg.norm(d_t, axis=-1)
    rng_r = np.linalg.norm(d_r, axis=-1)
    path = rng_t + rng_r
    path_rate = -(d_t @ np.asarray(tx_vel_mps, dtype=float)) / rng_t - (
        d_r @ np.asarray(rx_vel_mps, dtype=float)
    ) / rng_r
    doppler = -path_rate * carrier_hz / C_LIGHT
    return path, doppler


def refine_specular_point(
    rx_pos_m: np.ndarray,
    tx_pos_m: np.ndarray,
    sp: SpecularPoint,
) -> SpecularPoint:
    """
    Polish ``find_specular_point`` to the true minimum-path point on GRS80.

    The shared MPL solver stops on step size and can sit ~km from the minimum
    (well inside its 1 deg viability tolerance), which visibly offsets the
    rings at DDM scale. Nelder-Mead in the local tangent plane fixes that.
    """
    from scipy.optimize import minimize

    enu = _enu_basis(sp.latitude_rad, sp.longitude_rad)
    p0 = sp.position_ecef_m

    def surface(xy: np.ndarray) -> np.ndarray:
        return _project_onto_ellipsoid_batch((p0 + xy[0] * enu[0] + xy[1] * enu[1])[None])[0]

    def path(xy: np.ndarray) -> float:
        s = surface(xy)
        return float(np.linalg.norm(s - tx_pos_m) + np.linalg.norm(s - rx_pos_m))

    res = minimize(
        path, np.zeros(2), method="Nelder-Mead",
        options={"initial_simplex": [[0, 0], [1e3, 0], [0, 1e3]], "xatol": 1e-3, "fatol": 1e-6},
    )
    s = surface(res.x)
    st, sr = tx_pos_m - s, rx_pos_m - s
    st_hat, sr_hat = st / np.linalg.norm(st), sr / np.linalg.norm(sr)
    n_hat = _surface_normal(s)
    bis = (st_hat + sr_hat) / np.linalg.norm(st_hat + sr_hat)
    tx_inc = float(np.arccos(np.clip(n_hat @ st_hat, -1.0, 1.0)))
    rx_inc = float(np.arccos(np.clip(n_hat @ sr_hat, -1.0, 1.0)))
    lat, lon, alt = ecef_to_grs80(s)
    return replace(
        sp,
        position_ecef_m=s,
        latitude_rad=lat,
        longitude_rad=lon,
        altitude_m=alt,
        rx_incidence_rad=rx_inc,
        tx_incidence_rad=tx_inc,
        angle_error_rad=tx_inc - rx_inc,
        bisector_normal_err_rad=float(np.arccos(np.clip(bis @ n_hat, -1.0, 1.0))),
    )


def _levels(values: np.ndarray, step: float) -> np.ndarray:
    finite = values[np.isfinite(values)]
    lo = np.ceil(finite.min() / step) * step
    hi = np.floor(finite.max() / step) * step
    if hi < lo:
        return np.empty(0)
    return np.arange(lo, hi + 0.5 * step, step)


def _trace_delay_rings(
    sp_ecef: np.ndarray,
    enu: np.ndarray,
    delay_fn,
    delay_levels: np.ndarray,
    r_max_m: float,
    n_azimuth: int,
) -> tuple[list[np.ndarray], list[np.ndarray]]:
    """
    Iso-delay rings in polar coordinates about the specular point (bisection
    on tangent-plane radius per azimuth). Returns ECEF ring points ``(n_az, 3)``
    and radii ``(n_az,)`` per level, NaN where the ring lies beyond ``r_max_m``.
    """
    az = np.linspace(0.0, 2.0 * np.pi, n_azimuth, endpoint=False)
    dirs = np.cos(az)[:, None] * enu[0] + np.sin(az)[:, None] * enu[1]

    def surface(r: np.ndarray) -> np.ndarray:
        return _project_onto_ellipsoid_batch(sp_ecef + r[:, None] * dirs)

    tau_edge = delay_fn(surface(np.full(n_azimuth, r_max_m)))
    rings, radii = [], []
    for tau in delay_levels:
        lo = np.zeros(n_azimuth)
        hi = np.full(n_azimuth, r_max_m)
        for _ in range(50):
            mid = 0.5 * (lo + hi)
            above = delay_fn(surface(mid)) >= tau
            hi = np.where(above, mid, hi)
            lo = np.where(above, lo, mid)
        r = 0.5 * (lo + hi)
        r[tau_edge < tau] = np.nan
        ring = surface(np.nan_to_num(r))
        ring[np.isnan(r)] = np.nan
        rings.append(ring)
        radii.append(r)
    return rings, radii


def _ambiguity_points(
    sp_ecef: np.ndarray,
    enu: np.ndarray,
    doppler_fn,
    rings: list[np.ndarray],
    delay_levels: np.ndarray,
    doppler_levels: np.ndarray,
) -> AmbiguityPoints:
    """Locate Doppler-level crossings along each traced iso-delay ring."""
    # Doppler gradient axis in the tangent plane separates k from k'.
    h = 10.0
    probes = _project_onto_ellipsoid_batch(sp_ecef + h * np.array([enu[0], -enu[0], enu[1], -enu[1]]))
    d = doppler_fn(probes)
    grad = np.array([d[0] - d[1], d[2] - d[3]])
    grad /= np.linalg.norm(grad)

    lat_out, lon_out, tau_out, dop_out, lab_out = [], [], [], [], []
    k = 0
    for tau, ring in zip(delay_levels, rings):
        n_azimuth = ring.shape[0]
        dop_ring = doppler_fn(ring)
        for f in doppler_levels:
            g = dop_ring - f
            g_next = np.roll(g, -1)
            idx = np.flatnonzero(np.isfinite(g) & np.isfinite(g_next) & (g * g_next <= 0.0) & (g != g_next))
            if idx.size != 2:
                continue
            k += 1
            for i in idx:
                j = (i + 1) % n_azimuth
                w = g[i] / (g[i] - g[j])
                p = _project_onto_ellipsoid_batch(((1 - w) * ring[i] + w * ring[j])[None])[0]
                off = enu[:2] @ (p - sp_ecef)
                side = grad[0] * off[1] - grad[1] * off[0]
                lat, lon, _ = ecef_to_grs80(p)
                lat_out.append(np.rad2deg(lat))
                lon_out.append(np.rad2deg(lon))
                tau_out.append(tau)
                dop_out.append(f)
                lab_out.append(f"{k}" if side >= 0.0 else f"{k}'")

    return AmbiguityPoints(
        lat_deg=np.asarray(lat_out),
        lon_deg=np.asarray(lon_out),
        delay_chips=np.asarray(tau_out),
        doppler_hz=np.asarray(dop_out),
        labels=tuple(lab_out),
    )


def compute_delay_doppler_map(
    tx_pos_m: np.ndarray,
    tx_vel_mps: np.ndarray,
    rx_pos_m: np.ndarray,
    rx_vel_mps: np.ndarray,
    *,
    delay_step_chips: float = 0.5,
    n_delay_rings: int = 6,
    doppler_step_hz: float = 500.0,
    delay_levels_chips: np.ndarray | None = None,
    doppler_levels_hz: np.ndarray | None = None,
    half_width_km: float | None = None,
    n_grid: int = 401,
    extent_deg: tuple[float, float, float, float] | None = None,
    carrier_hz: float = GPS_L1_HZ,
    chip_rate_hz: float = GPS_CA_CHIP_RATE_HZ,
    n_azimuth: int = 3600,
) -> DelayDopplerMap:
    """
    Delay-Doppler geometry on GRS80 around the specular point of one Tx-Rx pair.

    All positions/velocities are ECEF [m, m/s]. Delays are in chips at
    ``chip_rate_hz`` (default GPS C/A) relative to the specular point; Doppler
    is relative to the specular point.

    Rings default to ``delay_step_chips * (1 .. n_delay_rings)`` and Doppler
    lines to multiples of ``doppler_step_hz``; explicit ``*_levels_*`` override
    these. ``half_width_km=None`` sizes the map to 1.2x the outermost ring.
    ``extent_deg = (lon_min, lon_max, lat_min, lat_max)`` fixes the grid
    instead; give chief and deputy the same extent (see ``union_extent_deg``)
    so their contours can be overlaid.
    """
    tx_pos = np.asarray(tx_pos_m, dtype=float).reshape(3)
    tx_vel = np.asarray(tx_vel_mps, dtype=float).reshape(3)
    rx_pos = np.asarray(rx_pos_m, dtype=float).reshape(3)
    rx_vel = np.asarray(rx_vel_mps, dtype=float).reshape(3)

    sp = find_specular_point(rx_pos, tx_pos)
    if not sp.converged:
        raise RuntimeError("Specular point solver did not converge for this Tx-Rx pair.")
    sp = refine_specular_point(rx_pos, tx_pos, sp)
    sp_ecef = sp.position_ecef_m
    path_sp, dop_sp = bistatic_delay_doppler(sp_ecef, tx_pos, tx_vel, rx_pos, rx_vel, carrier_hz)
    chip_m = C_LIGHT / chip_rate_hz

    def delay_fn(s: np.ndarray) -> np.ndarray:
        path, _ = bistatic_delay_doppler(s, tx_pos, tx_vel, rx_pos, rx_vel, carrier_hz)
        return (path - path_sp) / chip_m

    def doppler_fn(s: np.ndarray) -> np.ndarray:
        _, dop = bistatic_delay_doppler(s, tx_pos, tx_vel, rx_pos, rx_vel, carrier_hz)
        return dop - dop_sp

    if delay_levels_chips is None:
        delay_levels_chips = delay_step_chips * np.arange(1, n_delay_rings + 1)
    delay_levels_chips = np.asarray(delay_levels_chips, dtype=float)

    lat0, lon0 = sp.latitude_rad, sp.longitude_rad
    enu = _enu_basis(lat0, lon0)
    r_search_m = 1_000e3 if half_width_km is None else half_width_km * 1e3 * np.sqrt(2.0)
    rings, radii = _trace_delay_rings(sp_ecef, enu, delay_fn, delay_levels_chips, r_search_m, n_azimuth)
    if half_width_km is None:
        r_out = np.nanmax(radii[-1]) if delay_levels_chips.size else 50e3
        half_width_km = 1.2 * r_out / 1e3

    if extent_deg is not None:
        lon_min, lon_max, lat_min, lat_max = np.deg2rad(extent_deg)
    else:
        half_lat = half_width_km * 1e3 / MEAN_EARTH_RADIUS_M
        half_lon = half_lat / np.cos(lat0)
        lon_min, lon_max = lon0 - half_lon, lon0 + half_lon
        lat_min, lat_max = lat0 - half_lat, lat0 + half_lat
    lat_g, lon_g = np.meshgrid(
        np.linspace(lat_min, lat_max, n_grid),
        np.linspace(lon_min, lon_max, n_grid),
        indexing="ij",
    )
    surf = geodetic_to_ecef(lat_g, lon_g)
    delay = delay_fn(surf)
    doppler = doppler_fn(surf)

    if doppler_levels_hz is None:
        doppler_levels_hz = _levels(doppler, doppler_step_hz)
    doppler_levels_hz = np.asarray(doppler_levels_hz, dtype=float)

    ambiguity = _ambiguity_points(sp_ecef, enu, doppler_fn, rings, delay_levels_chips, doppler_levels_hz)

    return DelayDopplerMap(
        specular=sp,
        lat_deg=np.rad2deg(lat_g),
        lon_deg=np.rad2deg(lon_g),
        delay_chips=delay,
        doppler_hz=doppler,
        delay_levels_chips=delay_levels_chips,
        doppler_levels_hz=doppler_levels_hz,
        specular_doppler_hz=float(dop_sp),
        carrier_hz=carrier_hz,
        chip_rate_hz=chip_rate_hz,
        ambiguity=ambiguity,
    )


def union_extent_deg(*ddms: DelayDopplerMap) -> tuple[float, float, float, float]:
    """Smallest ``(lon_min, lon_max, lat_min, lat_max)`` covering every map's grid."""
    return (
        min(float(d.lon_deg.min()) for d in ddms),
        max(float(d.lon_deg.max()) for d in ddms),
        min(float(d.lat_deg.min()) for d in ddms),
        max(float(d.lat_deg.max()) for d in ddms),
    )


def plot_delay_doppler_map(
    ddm: DelayDopplerMap,
    *,
    ax: plt.Axes | None = None,
    title: str | None = None,
    label_points: bool = True,
    overlay_points: AmbiguityPoints | None = None,
    overlay_label: str = "Ambiguous pts",
    show_points: bool = True,
    delay_color: str = "red",
    doppler_color: str = "blue",
    name: str = "",
    lon_0_360: bool = False,
) -> plt.Axes:
    """
    Plot iso-delay rings, iso-Doppler lines and ambiguity points.

    ``overlay_points`` (e.g. another epoch's ``ddm.ambiguity``) replaces this
    map's own ambiguity points, to show how earlier ambiguities move.

    Call again with the same ``ax`` (and a shared ``extent_deg``) to overlay a
    second receiver; give it its own ``delay_color``/``doppler_color``/``name``
    and usually ``show_points=False``. The legend accumulates across calls.
    """
    if ax is None:
        _, ax = plt.subplots(figsize=(6.5, 5.5))
    prefix = f"{name} " if name else ""

    def wrap(lon: np.ndarray) -> np.ndarray:
        return np.mod(lon, 360.0) if lon_0_360 else lon

    lon = wrap(ddm.lon_deg)
    if ddm.delay_levels_chips.size:
        ax.contour(
            lon, ddm.lat_deg, ddm.delay_chips, levels=ddm.delay_levels_chips,
            colors=delay_color, linewidths=1.2, linestyles="solid",
        )
    if ddm.doppler_levels_hz.size:
        ax.contour(
            lon, ddm.lat_deg, ddm.doppler_hz, levels=ddm.doppler_levels_hz,
            colors=doppler_color, linewidths=1.2, linestyles="solid", negative_linestyles="solid",
        )
    ax.plot(wrap(ddm.specular_lon_deg), ddm.specular_lat_deg, "*", color=delay_color,
            mec="k", mew=0.5, ms=11, zorder=6, label=f"{prefix}specular point")
    ax.plot([], [], color=delay_color, label=f"{prefix}iso-delay")
    ax.plot([], [], color=doppler_color, label=f"{prefix}iso-Doppler")

    if show_points:
        pts = overlay_points if overlay_points is not None else ddm.ambiguity
        ax.plot(wrap(pts.lon_deg), pts.lat_deg, "k.", ms=6, zorder=5, label=f"{prefix}{overlay_label}")
        if label_points:
            for x, y, s in zip(wrap(pts.lon_deg), pts.lat_deg, pts.labels):
                ax.annotate(s, (x, y), xytext=(2, 2), textcoords="offset points", fontsize=8, fontweight="bold")

    ax.set_aspect(1.0 / np.cos(np.deg2rad(ddm.lat_deg.mean())))
    ax.set_xlim(lon.min(), lon.max())
    ax.set_ylim(ddm.lat_deg.min(), ddm.lat_deg.max())
    ax.set_xlabel("Lon (degree)")
    ax.set_ylabel("Lat (degree)")
    ax.grid(True, alpha=0.3)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.12), ncol=2, fontsize=8)
    if title:
        ax.set_title(title, fontweight="bold")
    return ax


def _demo_geometry() -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """CYGNSS-like receiver over the Gulf of Mexico and a GPS transmitter."""
    lat, lon = np.deg2rad(25.4), np.deg2rad(-89.0)
    enu = _enu_basis(lat, lon)
    rx_pos = geodetic_to_ecef(lat, lon, 520e3)
    heading = np.deg2rad(55.0)  # from north, ~35 deg inclination ascending pass
    track = np.sin(heading) * enu[0] + np.cos(heading) * enu[1]
    rx_vel = 7_600.0 * track

    elev, az = np.deg2rad(60.0), np.deg2rad(120.0)
    los = np.cos(elev) * (np.sin(az) * enu[0] + np.cos(az) * enu[1]) + np.sin(elev) * enu[2]
    # Range from rx to GPS altitude (~20,200 km) along los.
    r_gps = A_GRS80 + 20_200e3
    b = float(rx_pos @ los)
    rng = -b + np.sqrt(b * b - (rx_pos @ rx_pos - r_gps**2))
    tx_pos = rx_pos + rng * los
    tx_vel = 3_000.0 * np.cross(np.array([0.0, 0.0, 1.0]), tx_pos / np.linalg.norm(tx_pos))
    return tx_pos, tx_vel, rx_pos, rx_vel


def _iso_doppler_direction_enu(
    sp_ecef: np.ndarray,
    tx_pos: np.ndarray,
    tx_vel: np.ndarray,
    rx_pos: np.ndarray,
    rx_vel: np.ndarray,
    carrier_hz: float = GPS_L1_HZ,
) -> np.ndarray:
    """Unit ECEF vector along Rx 1 iso-Doppler lines through the specular point."""
    lat, lon, _ = ecef_to_grs80(sp_ecef)
    enu = _enu_basis(lat, lon)
    h = 500.0
    probes = _project_onto_ellipsoid_batch(sp_ecef + h * np.array([enu[0], -enu[0], enu[1], -enu[1]]))
    _, dop = bistatic_delay_doppler(probes, tx_pos, tx_vel, rx_pos, rx_vel, carrier_hz)
    grad = np.array([dop[0] - dop[1], dop[2] - dop[3]])  # east, north
    grad /= np.linalg.norm(grad)
    # Along an iso-Doppler line: rotate ∇f by 90° in the tangent plane.
    along = np.array([-grad[1], grad[0]])
    return along[0] * enu[0] + along[1] * enu[1]


def main() -> None:
    fig_dir = Path(__file__).resolve().parent / "figures"
    fig_dir.mkdir(exist_ok=True)

    tx_pos, tx_vel, rx_pos, rx_vel = _demo_geometry()
    ddm = compute_delay_doppler_map(tx_pos, tx_vel, rx_pos, rx_vel)
    print(
        f"Specular point: lat {ddm.specular_lat_deg:.4f} deg, lon {ddm.specular_lon_deg:.4f} deg, "
        f"incidence {np.rad2deg(ddm.specular.rx_incidence_rad):.2f} deg, "
        f"Doppler {ddm.specular_doppler_hz:.1f} Hz"
    )
    print(f"{len(ddm.ambiguity.labels)} ambiguity points")
    plot_delay_doppler_map(ddm, title="Delay-Doppler Map around Specular Point", lon_0_360=True)
    out = fig_dir / "delay_doppler_map_demo.png"
    plt.savefig(out, dpi=150, bbox_inches="tight")
    print(f"Saved {out}")
    plt.close()

    # Shift Rx 2 along Rx 1's iso-Doppler direction so SP2 − SP1 lies along the
    # blue lines (not across them), which separates ambiguous-pair members in Rx 2.
    along = _iso_doppler_direction_enu(ddm.specular.position_ecef_m, tx_pos, tx_vel, rx_pos, rx_vel)
    dep_pos = rx_pos + 30e3 * along
    dep_vel = rx_vel.copy()
    ddm2 = compute_delay_doppler_map(tx_pos, tx_vel, dep_pos, dep_vel)
    extent = union_extent_deg(ddm, ddm2)
    ddm = compute_delay_doppler_map(tx_pos, tx_vel, rx_pos, rx_vel, extent_deg=extent)
    ddm2 = compute_delay_doppler_map(tx_pos, tx_vel, dep_pos, dep_vel, extent_deg=extent)
    d_sp = ddm2.specular.position_ecef_m - ddm.specular.position_ecef_m
    sep_km = float(np.linalg.norm(d_sp) / 1e3)
    align = float(np.abs(d_sp @ along) / np.linalg.norm(d_sp))
    print(
        f"Second specular: lat {ddm2.specular_lat_deg:.4f} deg, lon {ddm2.specular_lon_deg:.4f} deg "
        f"(separation {sep_km:.2f} km, |cos| to iso-Doppler = {align:.3f})"
    )
    _, ax = plt.subplots(figsize=(7.5, 7.0))
    plot_delay_doppler_map(ddm, ax=ax, name="Rx 1", overlay_label="ambiguous pts", lon_0_360=True)
    plot_delay_doppler_map(
        ddm2, ax=ax, name="Rx 2", show_points=False, lon_0_360=True,
        delay_color="#B000FF", doppler_color="#00D000",
        title="Delay-Doppler Map Pair",
    )
    out_pair = fig_dir / "delay_doppler_map_pair_demo.png"
    plt.savefig(out_pair, dpi=150, bbox_inches="tight")
    print(f"Saved {out_pair}")


if __name__ == "__main__":
    main()
