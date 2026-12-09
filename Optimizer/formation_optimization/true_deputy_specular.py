#!/usr/bin/env python3
"""True deputy specular points against the SigDDGI compliance.

For the published Orekit-refined CYG01 deputy of one fleet, solve the deputy
specular point of every chief catalog event and score the chief ambiguity
pairs on that geometry. A pair is the two intersections of one chief iso-delay
ring with one chief iso-Doppler line. The deputy sees a member when the
excess path from the deputy specular point is at most the overlap-ring path.
A pair the deputy does not see is unresolved. A pair it sees on only one side
is resolved. A pair it sees on both sides is resolved when the deputy path or
the deputy Doppler across it reaches one scoring bin. An event counts toward
the true compliance when the resolved fraction of its pairs reaches
R(sigma_min) and the true specular separation stays inside the overlap ring.

The SigDDGI compliance on the same events is the comparison.
"""

from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
OPTIMIZER = HERE.parent
sys.path.insert(0, str(OPTIMIZER))
sys.path.insert(0, str(HERE))

from cygnss_chief import EPOCH_UTC, _load_cyg_mean_chief  # noqa: E402
from j2_roe_core import classical_mean_to_eci_osculating, reconstruct_deputy_from_relative  # noqa: E402
from propagator_orekit.propagate import OrekitPropagationConfig, orekit_propagate_rv_history  # noqa: E402
from refine_roe_local import OrekitRefineScorer  # noqa: E402
from repeating_track import format_window, window_for_chief  # noqa: E402
from roe_design import _delta0  # noqa: E402
from signal_models import C_LIGHT, SIGNALS, delay_bin_m, outer_ring_path_m  # noqa: E402
from specular_catalog import _dyn_times, kappa_for_catalog  # noqa: E402
from specular_point import (  # noqa: E402
    EARTH_ROT_RATE,
    _project_onto_ellipsoid_batch,
    _surface_normal_batch,
    eci_to_ecef_batch,
    find_specular_points_lean_batch,
)
from tx_orbit_j2 import _propagate_j2_from_arrays  # noqa: E402

SIGMA_MIN = 0.338
OVERLAP_ALPHA = 1.0
N_BINS = 12
DOPPLER_BIN_HZ = 500.0
N_AZ = 360
N_BISECT = 22
CHUNK = 250
FIG_DIR = HERE / "figures"
OUT_DIR = OPTIMIZER.parent / "Documentation" / "Thesis" / "graphics"
CASES = {
    "GPS": FIG_DIR / "refine_orekit_Ck0.338_o1_gps_refine_r90_gps_best.json",
    "MUOS": FIG_DIR / "refine_orekit_Ck0.338_o1_muos_refine_map180_muos_dmin_best.json",
    "Starlink": FIG_DIR / "refine_orekit_Ck0.338_o1_starlink_refine_r90_starlink_best.json",
}


def _r_of_sigma(sigma: np.ndarray) -> np.ndarray:
    k = np.arange(1, N_BINS + 1, dtype=float)
    w = np.sqrt(k)
    s = np.asarray(sigma, dtype=float)
    out = np.zeros(s.shape, dtype=float)
    ok = np.isfinite(s) & (s > 0.0)
    if not np.any(ok):
        return out
    rad = 1.0 - 1.0 / (8.0 * k * s[ok][:, None] ** 2)
    frac = np.sqrt(np.maximum(rad, 0.0))
    out[ok] = (frac * w).sum(axis=1) / w.sum()
    return out


def _r_cut() -> float:
    return float(_r_of_sigma(np.array([SIGMA_MIN]))[0])


def _tx_ecef(tx, tx_idx: np.ndarray, t_ev: np.ndarray):
    packed = {k: np.asarray(v)[tx_idx] for k, v in tx._packed.items()}
    packed["epoch"] = packed["epoch"] - t_ev
    r_eci, v_eci = _propagate_j2_from_arrays(packed, 0.0)
    r = eci_to_ecef_batch(r_eci, t_ev)
    omega = np.array([0.0, 0.0, EARTH_ROT_RATE])
    v = eci_to_ecef_batch(v_eci, t_ev) - np.cross(omega, r)
    return r, v


def _solve_deputy(cat, r_tx: np.ndarray, r_d: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    sp = np.full_like(cat.event_r_specular_ecef_m, np.nan)
    ok = np.zeros(cat.event_epoch_idx.size, dtype=bool)
    ep = cat.event_epoch_idx
    for k in np.unique(ep):
        m = np.flatnonzero(ep == k)
        pos, conv, *_ = find_specular_points_lean_batch(
            r_d[k], r_tx[m], init_ecef_m=cat.event_r_specular_ecef_m[m],
        )
        sp[m] = pos
        ok[m] = conv
    return sp, ok


def _enu(sp: np.ndarray):
    up = _surface_normal_batch(sp)
    lon = np.arctan2(up[:, 1], up[:, 0])
    east = np.column_stack((-np.sin(lon), np.cos(lon), np.zeros(sp.shape[0])))
    north = np.cross(up, east)
    return east, north


def _surface(origin: np.ndarray, dirs: np.ndarray, radius: np.ndarray) -> np.ndarray:
    raw = origin[:, None, :] + radius[:, :, None] * dirs
    flat = raw.reshape(-1, 3)
    good = np.isfinite(flat).all(axis=1) & (np.linalg.norm(flat, axis=1) > 1.0)
    out = np.full_like(flat, np.nan)
    if np.any(good):
        out[good] = _project_onto_ellipsoid_batch(flat[good])
    return out.reshape(raw.shape)


def _path(pts: np.ndarray, r_tx: np.ndarray, r_rx: np.ndarray) -> np.ndarray:
    dt = pts - r_tx[:, None, :]
    dr = pts - r_rx[:, None, :]
    return np.linalg.norm(dt, axis=-1) + np.linalg.norm(dr, axis=-1)


def _doppler(pts, r_tx, v_tx, r_rx, v_rx, carrier_hz: float) -> np.ndarray:
    dt = pts - r_tx[:, None, :]
    dr = pts - r_rx[:, None, :]
    rt = np.linalg.norm(dt, axis=-1)
    rr = np.linalg.norm(dr, axis=-1)
    rate = -(np.sum(dt * v_tx[:, None, :], axis=-1) / rt) - (
        np.sum(dr * v_rx[:, None, :], axis=-1) / rr
    )
    return -rate * carrier_hz / C_LIGHT


def _trace_ring(sp, dirs, r_tx, r_c, path0, tau_m, r_max, n_iter: int):
    b, n_az = dirs.shape[0], dirs.shape[1]
    lo = np.zeros((b, n_az))
    hi = np.broadcast_to(r_max[:, None], (b, n_az)).copy()
    edge = _path(_surface(sp, dirs, hi), r_tx, r_c)
    reachable = edge - path0[:, None] >= tau_m
    for _ in range(n_iter):
        mid = 0.5 * (lo + hi)
        above = _path(_surface(sp, dirs, mid), r_tx, r_c) - path0[:, None] >= tau_m
        hi = np.where(above, mid, hi)
        lo = np.where(above, lo, mid)
    rad = np.where(reachable, 0.5 * (lo + hi), np.nan)
    return _surface(sp, dirs, np.nan_to_num(rad, nan=0.0))


def _pair_fraction(
    sp_c, r_tx, v_tx, r_c, v_c, r_d, v_d, sp_d, deputy_ok,
    chip_m: float, delay_bin: float, carrier_hz: float, h_e: np.ndarray,
    tau_gz: float,
) -> tuple[np.ndarray, dict]:
    """Resolved fraction of chief delay-Doppler pairs, one value per event.

    ``sp_d`` is the solved deputy specular point. A surface point is inside
    the deputy's overlap ring when its excess path above the path through
    ``sp_d`` is at most ``tau_gz``.
    """
    n = sp_c.shape[0]
    out = np.full(n, np.nan)
    path_d0 = np.linalg.norm(sp_d - r_tx, axis=1) + np.linalg.norm(sp_d - r_d, axis=1)
    stats = {
        "n_pairs": 0,
        "n_resolved_one": 0,
        "n_resolved_both": 0,
        "n_unresolved_neither": 0,
        "n_unresolved_both": 0,
    }
    east, north = _enu(sp_c)
    az = np.linspace(0.0, 2.0 * np.pi, N_AZ, endpoint=False)
    dirs = (
        np.cos(az)[None, :, None] * east[:, None, :]
        + np.sin(az)[None, :, None] * north[:, None, :]
    )
    path0 = np.linalg.norm(sp_c - r_tx, axis=1) + np.linalg.norm(sp_c - r_c, axis=1)
    dop0 = _doppler(sp_c[:, None, :], r_tx, v_tx, r_c, v_c, carrier_hz)[:, 0]
    tau = (np.arange(1, N_BINS + 1) * delay_bin)
    zone = np.sqrt(2.0 * (N_BINS * delay_bin) / np.clip(h_e, 1e-12, None))
    r_max = np.clip(1.5 * zone, 2.0e3, 2.0e5)
    n_pairs = np.zeros(n)
    n_hit = np.zeros(n)
    saturated = 0
    for level, tau_m in enumerate(tau, start=1):
        ring = _trace_ring(sp_c, dirs, r_tx, r_c, path0, tau_m, r_max, N_BISECT)
        # tau_m is scalar from the array; pass the vector by event (same for all).
        dop = _doppler(ring, r_tx, v_tx, r_c, v_c, carrier_hz) - dop0[:, None]
        finite = np.isfinite(dop)
        if not np.any(finite):
            continue
        span = np.nanmax(np.abs(np.where(finite, dop, np.nan)))
        nlev = int(np.ceil(span / DOPPLER_BIN_HZ))
        if nlev < 1:
            continue
        if nlev > 160:
            saturated += 1
            nlev = 160
        levels = np.arange(-nlev, nlev + 1) * DOPPLER_BIN_HZ
        g = dop[:, :, None] - levels[None, None, :]
        g2 = np.roll(g, -1, axis=1)
        cross = np.isfinite(g) & np.isfinite(g2) & (g * g2 <= 0.0) & (g != g2)
        ncross = cross.sum(axis=1)
        valid = ncross == 2
        if not np.any(valid):
            continue
        c1 = np.argmax(cross, axis=1)
        wiped = cross.copy()
        bb = np.arange(n)[:, None]
        ll = np.arange(levels.size)[None, :]
        wiped[bb, c1, ll] = False
        c2 = np.argmax(wiped, axis=1)
        g1 = g[bb, c1, ll]
        g2v = g[bb, (c1 + 1) % N_AZ, ll]
        w = (g1 / (g1 - g2v))[..., None]
        p1 = (1.0 - w) * ring[bb, c1] + w * ring[bb, (c1 + 1) % N_AZ]
        g1b = g[bb, c2, ll]
        g2b = g[bb, (c2 + 1) % N_AZ, ll]
        w2 = (g1b / (g1b - g2b))[..., None]
        p2 = (1.0 - w2) * ring[bb, c2] + w2 * ring[bb, (c2 + 1) % N_AZ]
        for arr in (p1, p2):
            flat = arr.reshape(-1, 3)
            good = np.isfinite(flat).all(axis=1)
            proj = np.full_like(flat, np.nan)
            if np.any(good):
                proj[good] = _project_onto_ellipsoid_batch(flat[good])
            arr[...] = proj.reshape(arr.shape)
        path1 = _path(p1, r_tx, r_d)
        path2 = _path(p2, r_tx, r_d)
        d_path = np.abs(path1 - path2)
        d_dop = np.abs(
            _doppler(p1, r_tx, v_tx, r_d, v_d, carrier_hz)
            - _doppler(p2, r_tx, v_tx, r_d, v_d, carrier_hz)
        )
        zone = np.asarray(deputy_ok, dtype=bool)[:, None]
        see1 = zone & np.isfinite(path1) & (path1 - path_d0[:, None] <= tau_gz)
        see2 = zone & np.isfinite(path2) & (path2 - path_d0[:, None] <= tau_gz)
        one = see1 ^ see2
        both = see1 & see2
        split = (d_path >= delay_bin) | (d_dop >= DOPPLER_BIN_HZ)
        resolved = one | (both & split)
        take = valid
        stats["n_pairs"] += int(take.sum())
        stats["n_resolved_one"] += int((take & one).sum())
        stats["n_resolved_both"] += int((take & both & split).sum())
        stats["n_unresolved_neither"] += int((take & ~see1 & ~see2).sum())
        stats["n_unresolved_both"] += int((take & both & ~split).sum())
        n_pairs += take.sum(axis=1)
        n_hit += (take & resolved).sum(axis=1)
        print(f"    ring {level}/{N_BINS}  pairs so far {int(n_pairs.sum())}", flush=True)
    have = n_pairs > 0
    out[have] = n_hit[have] / n_pairs[have]
    if saturated:
        print(f"    Doppler grid saturated on {saturated} rings", flush=True)
    return out, stats


def _run_case(name: str, path: Path) -> dict:
    design = json.loads(path.read_text())
    x = np.array([
        design["delta_lambda_km"], design["delta_ex"],
        design["delta_ey"], design["delta_iy_km"],
    ], dtype=float)
    chief = _load_cyg_mean_chief(1)
    window = window_for_chief(chief, [name])
    print(format_window(window), flush=True)
    print(f"{name} design δλ={x[0]:.3f} km  δi_y={x[3]:.3f} km", flush=True)
    scorer = OrekitRefineScorer.build(
        chief, [name],
        n_orbits=float(window.n_chief),
        sample_dt_s=300.0,
        sigma_min=SIGMA_MIN,
        orekit_cfg=OrekitPropagationConfig(enable_third_body=True),
        overlap_alpha=OVERLAP_ALPHA,
    )
    cat = scorer.catalogs[name]
    dyn = _dyn_times(scorer.times_s)
    delta = _delta0(
        float(chief.a),
        dlambda_m=float(x[0]) * 1000.0,
        dex=float(x[1]), dey=float(x[2]),
        diy_m=float(x[3]) * 1000.0,
    )
    dep0 = reconstruct_deputy_from_relative(chief, delta)
    r0, v0 = classical_mean_to_eci_osculating(dep0)
    print("Propagating Orekit deputy...", flush=True)
    t0 = time.perf_counter()
    ok_d = orekit_propagate_rv_history(
        r0, v0, EPOCH_UTC,
        scorer.times_s, config=scorer.orekit_cfg, include_osculating=False,
    )
    print(f"  deputy Orekit prop: {time.perf_counter() - t0:.1f} s", flush=True)
    r_d_eci = np.asarray(ok_d["pos_eci_m"], dtype=float)
    v_d_eci = np.asarray(ok_d["vel_eci_mps"], dtype=float)
    r_d = eci_to_ecef_batch(r_d_eci, dyn)
    omega = np.array([0.0, 0.0, EARTH_ROT_RATE])
    v_d = eci_to_ecef_batch(v_d_eci, dyn) - np.cross(omega, r_d)
    r_c = eci_to_ecef_batch(scorer.r_chief_eci_m, dyn)
    v_c = eci_to_ecef_batch(scorer.v_chief_eci_mps, dyn) - np.cross(omega, r_c)

    ep = cat.event_epoch_idx
    t_ev = dyn[ep]
    print("Transmitter states at the catalog events...", flush=True)
    from tx_constellation_propagator import TxConstellationPropagator
    tx = TxConstellationPropagator.from_socrates(name)
    r_tx, v_tx = _tx_ecef(tx, cat.event_tx_idx, t_ev)

    print("SigDDGI on this catalog...", flush=True)
    sigma = kappa_for_catalog(cat, r_d, scorer.delay_bins_m[name])
    gated = kappa_for_catalog(
        cat, r_d, scorer.delay_bins_m[name],
        outer_ring_path_m=scorer.outer_rings_m[name],
        overlap_alpha=OVERLAP_ALPHA,
    )
    overlap_newton = np.isfinite(gated)
    c_sigma = float(np.mean(np.nan_to_num(gated, nan=-1.0) >= SIGMA_MIN))
    print(f"  SigDDGI C={c_sigma:.4f}  n={sigma.size}", flush=True)

    print("True deputy specular points...", flush=True)
    t0 = time.perf_counter()
    sp_d, conv = _solve_deputy(cat, r_tx, r_d)
    print(
        f"  deputy SP {time.perf_counter() - t0:.1f} s  "
        f"converged {int(conv.sum())}/{conv.size}",
        flush=True,
    )
    sp_c = cat.event_r_specular_ecef_m
    sep = np.linalg.norm(sp_d - sp_c, axis=1)
    r_outer = np.sqrt(2.0 * float(scorer.outer_rings_m[name]) / np.clip(cat.event_h_e, 1e-12, None))
    overlap_true = conv & (sep <= OVERLAP_ALPHA * r_outer)

    carrier = SIGNALS[name][0]
    chip = C_LIGHT / SIGNALS[name][1]
    delay = float(delay_bin_m(name))
    tau_gz = float(scorer.outer_rings_m[name])
    print("Chief ambiguity pairs...", flush=True)
    r_true = np.full(sigma.shape, np.nan)
    pair_stats = {
        "n_pairs": 0,
        "n_resolved_one": 0,
        "n_resolved_both": 0,
        "n_unresolved_neither": 0,
        "n_unresolved_both": 0,
    }
    t0 = time.perf_counter()
    for i0 in range(0, sigma.size, CHUNK):
        i1 = min(sigma.size, i0 + CHUNK)
        sl = slice(i0, i1)
        print(f"  events {i0}:{i1}", flush=True)
        r_true[sl], part = _pair_fraction(
            sp_c[sl], r_tx[sl], v_tx[sl], r_c[ep[sl]], v_c[ep[sl]],
            r_d[ep[sl]], v_d[ep[sl]], sp_d[sl], conv[sl],
            chip, delay, carrier, cat.event_h_e[sl], tau_gz,
        )
        for key in pair_stats:
            pair_stats[key] += int(part[key])
    print(f"  pairs {time.perf_counter() - t0:.1f} s", flush=True)

    r_cut = _r_cut()
    resolved = np.isfinite(r_true) & (r_true >= r_cut)
    c_true = float(np.mean(resolved & overlap_true))
    pred = overlap_newton & (sigma >= SIGMA_MIN)
    agree = float(np.mean(pred == (resolved & overlap_true)))
    r_hat = _r_of_sigma(sigma)
    both = np.isfinite(r_true) & np.isfinite(sigma)
    summary = {
        "constellation": name,
        "design": {k: design[k] for k in (
            "delta_lambda_km", "delta_ex", "delta_ey", "delta_iy_km", "C_kappa", "n_viable",
        )},
        "n": int(sigma.size),
        "n_deputy_converged": int(conv.sum()),
        "C_sigddgi": c_sigma,
        "C_true": c_true,
        "R_cut": r_cut,
        "agreement": agree,
        "mean_R_sigma": float(np.mean(r_hat[np.isfinite(sigma)])),
        "mean_R_true": float(np.mean(r_true[np.isfinite(r_true)])),
        "median_sep_km": float(np.nanmedian(sep) / 1000.0),
        "overlap_newton_fail": int(np.sum(~overlap_newton)),
        "overlap_true_fail": int(np.sum(~overlap_true)),
        "n_with_pairs": int(np.sum(np.isfinite(r_true))),
        "pair_visibility": pair_stats,
        "median_abs_R_diff": float(np.median(np.abs(r_true[both] - r_hat[both]))) if np.any(both) else float("nan"),
    }
    print(json.dumps(summary, indent=2), flush=True)
    out = FIG_DIR / f"true_deputy_sp_{name.lower()}.npz"
    np.savez(
        out,
        sp_chief_m=sp_c,
        sp_deputy_m=sp_d,
        deputy_converged=conv,
        sigma=sigma,
        R_sigma=r_hat,
        R_true=r_true,
        sep_m=sep,
        overlap_newton=overlap_newton,
        overlap_true=overlap_true,
        epoch_idx=ep,
        tx_idx=cat.event_tx_idx,
    )
    summary["catalog"] = str(out)
    (FIG_DIR / f"true_deputy_sp_{name.lower()}.json").write_text(json.dumps(summary, indent=2))
    return summary


def _draw_panel(row: dict) -> None:
    """One fleet, drawn large enough that agreeing points and the tail both read."""
    z = np.load(row["catalog"])
    rs = np.asarray(z["R_sigma"], dtype=float)
    rt = np.asarray(z["R_true"], dtype=float)
    sigma = np.asarray(z["sigma"], dtype=float)
    pred = np.asarray(z["overlap_newton"], dtype=bool) & (sigma >= SIGMA_MIN)
    truth = np.isfinite(rt) & (rt >= row["R_cut"]) & np.asarray(z["overlap_true"], dtype=bool)
    show = np.isfinite(rs) & np.isfinite(rt)
    agree = show & (pred == truth)
    differ = show & (pred != truth)
    # A dense catalog needs smaller marks so the tail stays a cloud.
    dense = int(agree.sum()) > 20000
    fig, ax = plt.subplots(figsize=(4.8, 4.6))
    ax.scatter(
        rs[agree], rt[agree],
        s=5.5 if dense else 14.0,
        c="#2c5aa0",
        alpha=0.22 if dense else 0.55,
        linewidths=0,
        rasterized=True,
        zorder=2,
    )
    ax.scatter(
        rs[differ], rt[differ],
        s=4.0 if dense else 16.0,
        c="#b3392c",
        alpha=0.18 if dense else 0.9,
        linewidths=0,
        rasterized=True,
        zorder=3,
    )
    ax.plot([0, 1], [0, 1], color="0.35", lw=1.0, zorder=1)
    ax.axvline(row["R_cut"], color="0.15", ls="--", lw=1.0, zorder=1)
    ax.axhline(row["R_cut"], color="0.15", ls="--", lw=1.0, zorder=1)
    ax.set_xlim(-0.02, 1.02)
    ax.set_ylim(-0.02, 1.02)
    ax.set_xlabel(r"$R(\sigma)$")
    ax.set_ylabel("pair fraction")
    ax.set_title(row["constellation"])
    ax.set_aspect("equal")
    ax.grid(True, alpha=0.3)
    fig.tight_layout()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    path = OUT_DIR / f"sim_cyg01_{row['constellation'].lower()}_true_specular.png"
    fig.savefig(path, dpi=200)
    plt.close(fig)
    print(
        f"Wrote {path}  agree={int(agree.sum())}  differ={int(differ.sum())}",
        flush=True,
    )


def _figure(rows: list[dict]) -> None:
    for row in rows:
        _draw_panel(row)


def redraw_saved_figures() -> None:
    for name in ("GPS", "MUOS", "Starlink"):
        meta = json.loads((FIG_DIR / f"true_deputy_sp_{name.lower()}.json").read_text())
        _draw_panel(meta)


def main() -> None:
    import argparse
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--constellations", nargs="+", default=["GPS", "MUOS", "Starlink"])
    args = p.parse_args()
    rows = []
    for name in args.constellations:
        rows.append(_run_case(name, CASES[name]))
    _figure(rows)
    (FIG_DIR / "true_deputy_sp_summary.json").write_text(json.dumps(rows, indent=2))
    print("Wrote", FIG_DIR / "true_deputy_sp_summary.json", flush=True)


if __name__ == "__main__":
    main()
