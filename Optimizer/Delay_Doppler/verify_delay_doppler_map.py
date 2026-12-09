#!/usr/bin/env python3
"""
Verification of ``delay_doppler_map.py``.

Synthetic checks (no external data):
  1. ECI->ECEF velocity: ``eci_state_to_ecef`` vs. central differences of
     positions rotated into ECEF at t +/- dt.
  2. Doppler: analytic ``bistatic_delay_doppler`` Doppler vs. central
     differences of the bistatic path length with Tx/Rx moving in ECEF.
  3. Specular point: polished point vs. an independent least-squares solve of
     the reflection law (geodetic lat/lon unknowns).
  4. Map internals: traced iso-delay rings lie on their delay level, every
     ambiguity point lies on its ring and Doppler line, and each k / k' pair
     has one point on each side of the Doppler-gradient axis.
  5. Reciprocity: swapping Tx and Rx leaves the specular point and the delay
     field unchanged.

CYGNSS L1 checks (real Tx / Rx states from a CYGNSS L1 file):
  6. Specular point position vs. the L1 ``sp_pos`` (L1 includes a mean-sea-
     surface height ``sp_alt``; this module uses the bare GRS80 ellipsoid).
  7. Specular-point Doppler vs. the L1 ``sp_ddmi_dopp`` (includes the
     receiver clock drift ``rx_clk_doppler``).
  8. Effective scattering area DDM: integrate surface area over this module's
     delay and Doppler fields, weighted by the C/A ambiguity function
     Lambda^2(tau) sinc^2(f T_i), and compare with the L1 ``eff_scatter`` DDM.

Usage::

    python verify_delay_doppler_map.py [--l1 FILE] [--n-sp 300] [--n-ddm 12]
"""

from __future__ import annotations

import argparse
import glob
import os
import sys
from pathlib import Path

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "4")

import numpy as np  # noqa: E402

HERE = Path(__file__).resolve().parent
OPTIMIZER_DIR = HERE.parent
sys.path.insert(0, str(OPTIMIZER_DIR / "formation_optimization"))

from specular_point import (  # noqa: E402
    EARTH_ROT_RATE,
    _surface_normal,
    ecef_to_grs80,
    eci_to_ecef,
    find_specular_point,
)
from delay_doppler_map import (  # noqa: E402
    C_LIGHT,
    GPS_CA_CHIP_RATE_HZ,
    GPS_L1_HZ,
    MEAN_EARTH_RADIUS_M,
    _enu_basis,
    _trace_delay_rings,
    bistatic_delay_doppler,
    compute_delay_doppler_map,
    eci_state_to_ecef,
    geodetic_to_ecef,
    refine_specular_point,
)

RAW_DIR = OPTIMIZER_DIR.parent / "CYGNSS_proximity_app" / "CYGNSS_data" / "raw_data"
CHIP_M = C_LIGHT / GPS_CA_CHIP_RATE_HZ
T_COH_S = 1.0e-3  # CYGNSS coherent integration time
RESULTS: list[tuple[str, bool, str]] = []


def _report(name: str, ok: bool, detail: str) -> None:
    RESULTS.append((name, ok, detail))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}: {detail}")


def _random_geometry(rng: np.random.Generator) -> tuple[np.ndarray, ...]:
    """LEO receiver and GPS-altitude transmitter in ECEF, Tx above Rx horizon."""
    while True:
        lat, lon = rng.uniform(-0.6, 0.6), rng.uniform(-np.pi, np.pi)
        enu = _enu_basis(lat, lon)
        rx = geodetic_to_ecef(lat, lon, 520e3)
        hd = rng.uniform(0, 2 * np.pi)
        rx_v = 7600.0 * (np.sin(hd) * enu[0] + np.cos(hd) * enu[1])
        el, az = rng.uniform(np.deg2rad(25), np.deg2rad(85)), rng.uniform(0, 2 * np.pi)
        los = np.cos(el) * (np.sin(az) * enu[0] + np.cos(az) * enu[1]) + np.sin(el) * enu[2]
        r_gps = 26_560e3
        b = rx @ los
        tx = rx + (-b + np.sqrt(b * b - (rx @ rx - r_gps**2))) * los
        u = rng.normal(size=3)
        u -= (u @ tx) / (tx @ tx) * tx
        tx_v = 3874.0 * u / np.linalg.norm(u)
        sp = find_specular_point(rx, tx)
        if sp.converged:
            return tx, tx_v, rx, rx_v


def _reference_sp(rx: np.ndarray, tx: np.ndarray, p0: np.ndarray, h_m: float = 0.0) -> np.ndarray:
    """Reflection-law solve on the surface ``h_m`` above GRS80 (geodetic lat/lon unknowns)."""
    from scipy.optimize import least_squares

    def resid(q: np.ndarray) -> np.ndarray:
        s = geodetic_to_ecef(q[0], q[1], h_m)
        u = (tx - s) / np.linalg.norm(tx - s) + (rx - s) / np.linalg.norm(rx - s)
        n = _surface_normal(s)
        e = np.cross([0.0, 0.0, 1.0], n)
        e /= np.linalg.norm(e)
        return np.array([u @ e, u @ np.cross(n, e)]) * 1e6

    la, lo, _ = ecef_to_grs80(p0)
    sol = least_squares(resid, [la, lo], xtol=1e-15, ftol=1e-15, gtol=1e-15, method="lm")
    return geodetic_to_ecef(sol.x[0], sol.x[1], h_m)


# ---------------------------------------------------------------------------
# Synthetic checks
# ---------------------------------------------------------------------------


def check_frame_velocity(rng: np.random.Generator) -> None:
    errs = []
    for _ in range(50):
        r = rng.normal(size=3)
        r *= 6_900e3 / np.linalg.norm(r)
        v = rng.normal(size=3)
        v -= (v @ r) / (r @ r) * r
        v *= 7_600.0 / np.linalg.norm(v)
        t0, dt = rng.uniform(0, 1e8), 0.1
        _, v_ecef = eci_state_to_ecef(r, v, t0)
        fd = (eci_to_ecef(r + v * dt, t0 + dt) - eci_to_ecef(r - v * dt, t0 - dt)) / (2 * dt)
        errs.append(np.linalg.norm(v_ecef - fd))
    worst = max(errs)
    _report("1 ECI->ECEF velocity", worst < 1e-3,
            f"max |v_ecef - finite diff| = {worst:.2e} m/s over 50 states (omega = {EARTH_ROT_RATE:.7e} rad/s)")


def check_doppler_fd(rng: np.random.Generator) -> None:
    errs = []
    for _ in range(50):
        tx, tv, rx, rv = _random_geometry(rng)
        s = refine_specular_point(rx, tx, find_specular_point(rx, tx)).position_ecef_m
        s = s + rng.normal(scale=20e3, size=3)
        s = geodetic_to_ecef(*ecef_to_grs80(s)[:2])
        _, f = bistatic_delay_doppler(s, tx, tv, rx, rv)
        dt = 1e-3
        p_plus, _ = bistatic_delay_doppler(s, tx + tv * dt, tv, rx + rv * dt, rv)
        p_minus, _ = bistatic_delay_doppler(s, tx - tv * dt, tv, rx - rv * dt, rv)
        f_fd = -(p_plus - p_minus) / (2 * dt) * GPS_L1_HZ / C_LIGHT
        errs.append(abs(f - f_fd))
    worst = max(errs)
    _report("2 Doppler = -(1/lambda) d(path)/dt", worst < 0.05,
            f"max |analytic - finite diff| = {worst:.2e} Hz over 50 surface points")


def check_specular(rng: np.random.Generator) -> None:
    d, snell = [], []
    for _ in range(50):
        tx, _, rx, _ = _random_geometry(rng)
        sp = refine_specular_point(rx, tx, find_specular_point(rx, tx))
        ref = _reference_sp(rx, tx, sp.position_ecef_m)
        d.append(np.linalg.norm(sp.position_ecef_m - ref))
        snell.append(abs(sp.angle_error_rad))
    _report("3 Specular point (polished) vs independent solve", max(d) < 0.5,
            f"max distance {max(d) * 100:.2f} cm, max |theta_tx - theta_rx| {max(snell) * 1e6:.3f} urad")


def check_map_internals(rng: np.random.Generator) -> None:
    ring_err, amb_tau, amb_f, side_ok, n_amb = 0.0, 0.0, 0.0, True, 0
    for _ in range(5):
        tx, tv, rx, rv = _random_geometry(rng)
        ddm = compute_delay_doppler_map(tx, tv, rx, rv, n_grid=101)
        sp = ddm.specular.position_ecef_m
        path_sp, dop_sp = bistatic_delay_doppler(sp, tx, tv, rx, rv)

        def delay_fn(x: np.ndarray) -> np.ndarray:
            return (bistatic_delay_doppler(x, tx, tv, rx, rv)[0] - path_sp) / CHIP_M

        enu = _enu_basis(ddm.specular.latitude_rad, ddm.specular.longitude_rad)
        rings, _ = _trace_delay_rings(sp, enu, delay_fn, ddm.delay_levels_chips, 1_000e3, 720)
        for tau, ring in zip(ddm.delay_levels_chips, rings):
            ok = np.all(np.isfinite(ring), axis=1)
            ring_err = max(ring_err, float(np.max(np.abs(delay_fn(ring[ok]) - tau))))
        a = ddm.ambiguity
        pts = geodetic_to_ecef(np.deg2rad(a.lat_deg), np.deg2rad(a.lon_deg))
        path, dop = bistatic_delay_doppler(pts, tx, tv, rx, rv)
        amb_tau = max(amb_tau, float(np.max(np.abs((path - path_sp) / CHIP_M - a.delay_chips))))
        amb_f = max(amb_f, float(np.max(np.abs(dop - dop_sp - a.doppler_hz))))
        labels = list(a.labels)
        for lab in {s.rstrip("'") for s in labels}:
            side_ok &= labels.count(lab) == 1 and labels.count(lab + "'") == 1
        n_amb += len(labels)
    _report("4a Iso-delay rings on their level", ring_err < 1e-6, f"max |tau - level| = {ring_err:.1e} chip")
    _report("4b Ambiguity points on ring and Doppler line", amb_tau < 1e-3 and amb_f < 1.0,
            f"{n_amb} points, max delay error {amb_tau:.1e} chip, max Doppler error {amb_f:.2e} Hz")
    _report("4c Each k has exactly one k'", side_ok, "pairs straddle the Doppler-gradient axis")


def check_reciprocity(rng: np.random.Generator) -> None:
    dmax, tmax = 0.0, 0.0
    for _ in range(20):
        tx, tv, rx, rv = _random_geometry(rng)
        a = refine_specular_point(rx, tx, find_specular_point(rx, tx)).position_ecef_m
        b = _reference_sp(tx, rx, a)
        dmax = max(dmax, float(np.linalg.norm(a - b)))
        offs = a + rng.normal(scale=10e3, size=(50, 3))
        pts = np.array([geodetic_to_ecef(*ecef_to_grs80(p)[:2]) for p in offs])
        p1, _ = bistatic_delay_doppler(pts, tx, tv, rx, rv)
        p2, _ = bistatic_delay_doppler(pts, rx, rv, tx, tv)
        tmax = max(tmax, float(np.max(np.abs(p1 - p2))))
    _report("5 Tx/Rx reciprocity", dmax < 0.5 and tmax < 1e-6,
            f"specular point moves {dmax * 100:.2f} cm, path differs by {tmax:.1e} m")


# ---------------------------------------------------------------------------
# CYGNSS L1 checks
# ---------------------------------------------------------------------------


def _l1_valid(ds) -> np.ndarray:
    """(sample, ddm) mask: ocean specular point (DTU10 surface), inc <= 60 deg, states present."""
    prn = ds["prn_code"][:]
    inc = ds["sp_inc_angle"][:]
    ok = ~np.ma.getmaskarray(prn) & (np.ma.filled(prn, 0) > 0) & (np.ma.filled(inc, 90.0) <= 60.0)
    ok &= np.ma.filled(ds["sp_calc_method"][:], -1) == 0
    for v in ("tx_pos_x", "sp_pos_x", "sp_ddmi_dopp", "sp_dopp_error", "brcs_ddm_sp_bin_dopp_col",
              "brcs_ddm_sp_bin_delay_row", "rx_to_sp_range", "tx_to_sp_range"):
        ok &= ~np.ma.getmaskarray(ds[v][:])
    return ok


def _states(ds, s: int, d: int) -> tuple[np.ndarray, ...]:
    g = lambda base, idx: np.array([float(ds[f"{base}_{c}"][idx]) for c in "xyz"])  # noqa: E731
    return (g("tx_pos", (s, d)), g("tx_vel", (s, d)), g("sc_pos", s), g("sc_vel", s),
            g("sp_pos", (s, d)))


def _solve(ds, s: int, d: int):
    tx, tv, rx, rv, sp_l1 = _states(ds, s, d)
    sp = refine_specular_point(rx, tx, find_specular_point(rx, tx)).position_ecef_m
    sp_h = _reference_sp(rx, tx, sp, float(ds["sp_alt"][s, d]))
    return tx, tv, rx, rv, sp_l1, sp, sp_h


def check_l1_geometry(ds, valid: np.ndarray, n: int, rng: np.random.Generator) -> None:
    s_idx, d_idx = np.nonzero(valid)
    pick = rng.choice(s_idx.size, size=min(n, s_idx.size), replace=False)
    dist, dist_h, alt, d_rx, d_tx = [], [], [], [], []
    for s, d in zip(s_idx[pick], d_idx[pick]):
        tx, _, rx, _, sp_l1, sp, sp_h = _solve(ds, s, d)
        dist.append(np.linalg.norm(sp - sp_l1))
        dist_h.append(np.linalg.norm(sp_h - sp_l1))
        alt.append(abs(float(ds["sp_alt"][s, d])))
        d_rx.append(np.linalg.norm(rx - sp_h) - float(ds["rx_to_sp_range"][s, d]))
        d_tx.append(np.linalg.norm(tx - sp_h) - float(ds["tx_to_sp_range"][s, d]))
    dist, dist_h, alt = map(np.array, (dist, dist_h, alt))
    d_rx, d_tx = np.abs(d_rx), np.abs(d_tx)
    _report(
        "6a Specular point vs L1 sp_pos (bare GRS80)", np.median(dist) < 150.0,
        f"{dist.size} ocean DDMs: median {np.median(dist):.1f} m, 95th pct {np.percentile(dist, 95):.1f} m; "
        f"L1 puts the point on the DTU10 mean sea surface, |sp_alt| median {np.median(alt):.1f} m",
    )
    _report(
        "6b Specular point vs L1 sp_pos (surface raised to L1 sp_alt)", np.median(dist_h) < 30.0,
        f"median {np.median(dist_h):.1f} m, 95th pct {np.percentile(dist_h, 95):.1f} m, max {dist_h.max():.0f} m "
        f"(1 chip = {CHIP_M:.0f} m of path)",
    )
    _report(
        "6c Rx->SP and Tx->SP ranges vs L1", max(np.median(d_rx), np.median(d_tx)) < 5.0,
        f"|Rx range diff| median {np.median(d_rx):.2f} m (95th {np.percentile(d_rx, 95):.2f}); "
        f"|Tx range diff| median {np.median(d_tx):.2f} m (95th {np.percentile(d_tx, 95):.2f})",
    )


def check_l1_doppler_differential(ds, valid: np.ndarray, n: int, rng: np.random.Generator) -> None:
    """Doppler difference between two channels of the same sample (receiver clock cancels)."""
    multi = np.flatnonzero(valid.sum(axis=1) >= 2)
    pick = rng.choice(multi, size=min(n, multi.size), replace=False)
    d_geo, d_raw, d_cor = [], [], []
    for s in pick:
        a, b = np.flatnonzero(valid[s])[:2]
        f, l1, err = [], [], []
        for d in (a, b):
            tx, tv, rx, rv, _, sp, _ = _solve(ds, s, d)
            f.append(bistatic_delay_doppler(sp, tx, tv, rx, rv)[1])
            l1.append(float(ds["sp_ddmi_dopp"][s, d]))
            err.append(float(ds["sp_dopp_error"][s, d]))
        d_geo.append(f[0] - f[1])
        d_raw.append(l1[0] - l1[1])
        d_cor.append((l1[0] - err[0]) - (l1[1] - err[1]))
    d_geo, d_raw, d_cor = map(np.array, (d_geo, d_raw, d_cor))
    r_raw, r_cor = np.abs(d_geo - d_raw), np.abs(d_geo - d_cor)
    _report(
        "7 Channel-to-channel Doppler difference vs L1", np.median(r_cor) < 25.0,
        f"{d_geo.size} sample pairs (|delta f| median {np.median(np.abs(d_geo)):.0f} Hz): "
        f"vs sp_ddmi_dopp - sp_dopp_error median |resid| {np.median(r_cor):.1f} Hz "
        f"(95th {np.percentile(r_cor, 95):.1f}); vs raw sp_ddmi_dopp {np.median(r_raw):.1f} Hz "
        f"(95th {np.percentile(r_raw, 95):.1f}); DDM bin = 500 Hz",
    )


def _area_histogram(tx, tv, rx, rv) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Surface area [m^2] binned in (delay chips, Doppler Hz) relative to the specular point."""
    ddm = compute_delay_doppler_map(tx, tv, rx, rv, delay_levels_chips=np.array([1.0]),
                                    doppler_levels_hz=np.array([0.0]), half_width_km=110.0, n_grid=1101)
    lat = np.deg2rad(ddm.lat_deg)
    dlat = np.deg2rad(ddm.lat_deg[1, 0] - ddm.lat_deg[0, 0])
    dlon = np.deg2rad(ddm.lon_deg[0, 1] - ddm.lon_deg[0, 0])
    area = MEAN_EARTH_RADIUS_M**2 * np.cos(lat) * dlat * dlon
    t_edges = np.arange(0.0, 6.0 + 1e-9, 0.01)
    f_edges = np.arange(-6000.0, 6000.0 + 1e-9, 10.0)
    h, _, _ = np.histogram2d(ddm.delay_chips.ravel(), ddm.doppler_hz.ravel(), bins=(t_edges, f_edges),
                             weights=area.ravel())
    return h, 0.5 * (t_edges[1:] + t_edges[:-1]), 0.5 * (f_edges[1:] + f_edges[:-1])


def _area_histogram(tx, tv, rx, rv) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Surface area [m^2] binned in (delay chips, Doppler Hz) relative to the specular point."""
    ddm = compute_delay_doppler_map(tx, tv, rx, rv, delay_levels_chips=np.array([1.0]),
                                    doppler_levels_hz=np.array([0.0]), half_width_km=110.0, n_grid=1101)
    lat = np.deg2rad(ddm.lat_deg)
    dlat = np.deg2rad(ddm.lat_deg[1, 0] - ddm.lat_deg[0, 0])
    dlon = np.deg2rad(ddm.lon_deg[0, 1] - ddm.lon_deg[0, 0])
    area = MEAN_EARTH_RADIUS_M**2 * np.cos(lat) * dlat * dlon
    t_edges = np.arange(0.0, 6.0 + 1e-9, 0.01)
    f_edges = np.arange(-6000.0, 6000.0 + 1e-9, 10.0)
    h, _, _ = np.histogram2d(ddm.delay_chips.ravel(), ddm.doppler_hz.ravel(), bins=(t_edges, f_edges),
                             weights=area.ravel())
    return h, 0.5 * (t_edges[1:] + t_edges[:-1]), 0.5 * (f_edges[1:] + f_edges[:-1])


def _model_eff_scatter(hist, t_c, f_c, sp_row: float, sp_col: float, d_tau: float, d_f: float,
                       shape: tuple[int, int]) -> np.ndarray:
    """Area convolved with the C/A ambiguity function Lambda^2(tau) sinc^2(f T_i) at DDM bin centres."""
    tau_bins = (np.arange(shape[0]) - sp_row) * d_tau
    f_bins = (np.arange(shape[1]) - sp_col) * d_f
    lam2 = np.clip(1.0 - np.abs(tau_bins[:, None] - t_c[None, :]), 0.0, None) ** 2
    sinc2 = np.sinc((f_c[:, None] - f_bins[None, :]) * T_COH_S) ** 2
    return lam2 @ hist @ sinc2


def _centroid(m: np.ndarray) -> np.ndarray:
    i, j = np.indices(m.shape)
    return np.array([(m * i).sum(), (m * j).sum()]) / m.sum()


def check_l1_eff_scatter(ds, valid: np.ndarray, n: int, rng: np.random.Generator) -> None:
    d_tau = float(ds["delay_resolution"][...])
    d_f = float(ds["dopp_resolution"][...])
    s_idx, d_idx = np.nonzero(valid)
    order = rng.permutation(s_idx.size)
    c_l1, c_fit, ratios, shift = [], [], [], []
    for k in order:
        if len(c_fit) >= n:
            break
        s, d = s_idx[k], d_idx[k]
        eff = ds["eff_scatter"][s, d]
        if np.ma.is_masked(eff) or not np.all(np.isfinite(eff)) or eff.max() <= 0:
            continue
        eff = np.asarray(eff, dtype=float)
        sp_row = float(ds["brcs_ddm_sp_bin_delay_row"][s, d])
        sp_col = float(ds["brcs_ddm_sp_bin_dopp_col"][s, d])
        if not (0.0 <= sp_row <= eff.shape[0] - 1 and 0.0 <= sp_col <= eff.shape[1] - 1):
            continue
        tx, tv, rx, rv, _ = _states(ds, s, d)
        hist, t_c, f_c = _area_histogram(tx, tv, rx, rv)

        def corr(r: float, c: float) -> float:
            m = _model_eff_scatter(hist, t_c, f_c, r, c, d_tau, d_f, eff.shape)
            return float(np.corrcoef(m.ravel(), eff.ravel())[0, 1]) if m.std() > 0 else -1.0

        r_best, c_best = sp_row, sp_col
        for step, half in ((0.25, None), (0.05, 0.3)):
            if half is None:
                rs = np.arange(0.0, eff.shape[0] - 1 + 1e-9, step)
                cs = np.arange(0.0, eff.shape[1] - 1 + 1e-9, step)
            else:
                rs = np.arange(r_best - half, r_best + half + 1e-9, step)
                cs = np.arange(c_best - half, c_best + half + 1e-9, step)
            vals = np.array([[corr(r, c) for c in cs] for r in rs])
            i, j = np.unravel_index(np.argmax(vals), vals.shape)
            r_best, c_best = float(rs[i]), float(cs[j])
        m_best = _model_eff_scatter(hist, t_c, f_c, r_best, c_best, d_tau, d_f, eff.shape)
        c_l1.append(corr(sp_row, sp_col))
        c_fit.append(float(vals.max()))
        ratios.append(m_best.sum() / eff.sum())
        shift.append(((r_best - sp_row) * d_tau, (c_best - sp_col) * d_f))
        print(f"    sample {s} ddm {d}: inc {float(ds['sp_inc_angle'][s, d]):5.1f} deg, corr at L1 SP bin "
              f"{c_l1[-1]:.4f}, best-aligned {c_fit[-1]:.4f} (shift {shift[-1][0]:+.3f} chip, "
              f"{shift[-1][1]:+.0f} Hz), model/L1 area {ratios[-1]:.3f}")
    c_l1, c_fit, ratios, shift = map(np.array, (c_l1, c_fit, ratios, shift))
    _report(
        "8 Effective scattering area DDM shape vs L1 eff_scatter", np.median(c_fit) > 0.97,
        f"{c_fit.size} ocean DDMs ({d_tau:.3f} chip x {d_f:g} Hz bins): correlation after sub-bin alignment "
        f"median {np.median(c_fit):.4f} (min {c_fit.min():.4f}); at the L1 SP bin median {np.median(c_l1):.4f}; "
        f"alignment shift median {np.median(shift[:, 0]):+.3f} chip, {np.median(shift[:, 1]):+.0f} Hz; "
        f"model/L1 total area median {np.median(ratios):.3f} (range {ratios.min():.3f}-{ratios.max():.3f})",
    )


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--l1", type=Path, default=None, help="CYGNSS L1 file (default: first in raw_data)")
    ap.add_argument("--n-sp", type=int, default=300, help="L1 DDMs for checks 6-7")
    ap.add_argument("--n-ddm", type=int, default=12, help="L1 DDMs for check 8")
    ap.add_argument("--seed", type=int, default=1)
    args = ap.parse_args()
    rng = np.random.default_rng(args.seed)

    print("Synthetic checks")
    check_frame_velocity(rng)
    check_doppler_fd(rng)
    check_specular(rng)
    check_map_internals(rng)
    check_reciprocity(rng)

    l1 = args.l1 or next(iter(sorted(glob.glob(str(RAW_DIR / "*.l1.*.nc")))), None)
    if l1 is None:
        print("No CYGNSS L1 file found; skipping checks 6-8")
    else:
        import netCDF4

        print(f"\nCYGNSS L1 checks: {Path(l1).name}")
        with netCDF4.Dataset(l1) as ds:
            ds.set_auto_mask(True)
            valid = _l1_valid(ds)
            check_l1_geometry(ds, valid, args.n_sp, rng)
            check_l1_doppler_differential(ds, valid, args.n_sp, rng)
            check_l1_eff_scatter(ds, valid, args.n_ddm, rng)

    n_fail = sum(not ok for _, ok, _ in RESULTS)
    print(f"\n{len(RESULTS) - n_fail}/{len(RESULTS)} checks passed")
    sys.exit(1 if n_fail else 0)


if __name__ == "__main__":
    main()
