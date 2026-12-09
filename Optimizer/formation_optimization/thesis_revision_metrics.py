#!/usr/bin/env python3
"""Sequential look, contour-model breakdown, and GPS navigation error.

All three use the CYG01 mean orbit and the GPS repeating-track catalog
already used by the analytic screen: sigma_min = 0.338, overlap alpha = 1,
three-chip GPS glistening path, incidence at most 60 deg.

The sequential deputy is the same orbit 3.5 s ahead (positive delta-lambda
only). The contour check compares the local quadratic path and the linear
Doppler model with the path and Doppler evaluated on the ellipsoid. The
navigation check holds the published GPS deputy and shifts its relative
state, then rescores the same objective.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
OPTIMIZER = HERE.parent
sys.path.insert(0, str(OPTIMIZER))
sys.path.insert(0, str(HERE))

from bayes_opt_roe import MultiConstellationScorer  # noqa: E402
from cygnss_chief import _load_cyg_mean_chief  # noqa: E402
from j2_roe_core import MU_EARTH, classical_elements_to_eci_batch  # noqa: E402
from repeating_track import format_window, window_for_chief  # noqa: E402
from roe_design import _delta0  # noqa: E402
from roe_propagation import (  # noqa: E402
    propagate_from_chief_and_relative,
    roe_classical_element_histories,
    roe_deputy_classical_history,
)
from signal_models import C_LIGHT, delay_bin_m, outer_ring_path_m  # noqa: E402
from specular_catalog import (  # noqa: E402
    _dyn_times,
    _run_angle_case_with_catalog,
    kappa_for_catalog,
)
from specular_point import (  # noqa: E402
    EARTH_ROT_RATE,
    _project_onto_ellipsoid_batch,
    _surface_normal_batch,
    eci_to_ecef_batch,
)
from tx_orbit_j2 import _propagate_j2_from_arrays  # noqa: E402

SIGMA_MIN = 0.338
OVERLAP_ALPHA = 1.0
DT_AHEAD_S = 3.5
N_BINS = 12
DOPPLER_BIN_HZ = 500.0
GPS_CHIP_M = C_LIGHT / 1.023e6
# Published Orekit-refined CYG01 / GPS deputy (Chapter 4).
X_GPS = np.array([1.361, -6.48e-5, -4.67e-6, -28.967], dtype=float)
NAV_SIGMA_M = (10.0, 100.0, 1000.0)
NAV_TRIALS = 24
RNG_SEED = 21
OUT_DIR = OPTIMIZER.parent / "Documentation" / "Thesis" / "graphics"
SUMMARY_PATH = HERE / "figures" / "thesis_revision_metrics.json"


def _resolvable(sigma: np.ndarray) -> np.ndarray:
    """R(sigma) for N_b = 12. Non-finite sigma scores zero."""
    k = np.arange(1, N_BINS + 1, dtype=float)
    w = np.sqrt(k)
    s = np.asarray(sigma, dtype=float)
    out = np.zeros(s.shape, dtype=float)
    finite = np.isfinite(s) & (s > 0.0)
    if not np.any(finite):
        return out
    rad = 1.0 - 1.0 / (8.0 * k * s[finite][:, None] ** 2)
    frac = np.sqrt(np.maximum(rad, 0.0))
    out[finite] = (frac * w).sum(axis=1) / w.sum()
    return out


def _kappa_summary(kappa: np.ndarray, r_c: np.ndarray, r_d: np.ndarray) -> dict:
    kap = np.asarray(kappa, dtype=float)
    finite = np.isfinite(kap)
    sig = kap[finite]
    sep_km = np.linalg.norm(r_d - r_c, axis=1) / 1000.0
    c = float(np.mean(np.nan_to_num(kap, nan=-1.0) >= SIGMA_MIN))
    return {
        "C": c,
        "n": int(kap.size),
        "n_overlap_fail": int(np.sum(~finite)),
        "n_sigma_fail": int(np.sum(finite & (kap < SIGMA_MIN))),
        "sigma_median": float(np.median(sig)) if sig.size else float("nan"),
        "sigma_p10": float(np.percentile(sig, 10)) if sig.size else float("nan"),
        "sigma_p90": float(np.percentile(sig, 90)) if sig.size else float("nan"),
        "R_mean_passing_overlap": float(np.mean(_resolvable(sig))) if sig.size else float("nan"),
        "R_mean_all": float(np.mean(_resolvable(kap))),
        "d_min_km": float(np.min(sep_km)),
        "d_max_km": float(np.max(sep_km)),
        "d_mean_km": float(np.mean(sep_km)),
    }


def _score(scorer: MultiConstellationScorer, x: np.ndarray):
    chief = scorer.chief
    delta = _delta0(
        scorer.a,
        dlambda_m=float(x[0]) * 1000.0,
        dex=float(x[1]),
        dey=float(x[2]),
        diy_m=float(x[3]) * 1000.0,
    )
    cat = scorer.catalogs["GPS"]
    times, states, chief0, _ = propagate_from_chief_and_relative(
        chief, delta, scorer.t_final, scorer.sample_dt_s
    )
    dep = roe_deputy_classical_history(chief0, times, states)
    dyn = np.asarray(scorer._dyn_times, dtype=float)
    r_d_eci, _ = classical_elements_to_eci_batch(
        dep["sma_m"], dep["ecc"], dep["inc_rad"],
        dep["raan_rad"], dep["argp_rad"], dep["M_rad"],
    )
    r_d = eci_to_ecef_batch(r_d_eci, dyn)
    run = _run_angle_case_with_catalog(
        chief, delta, cat, scorer.t_final, scorer.sample_dt_s,
        label="GPS", dof_value=float("nan"), dyn_times=dyn,
        delay_bin_m=scorer.delay_bin_m["GPS"],
        outer_ring_path_m=scorer.outer_ring_path_m["GPS"],
        overlap_alpha=scorer.overlap_alpha,
    )
    return run.kappa_all, cat.r_chief_ecef_m, r_d


def _chief_ecef_velocity(scorer: MultiConstellationScorer) -> np.ndarray:
    chief = scorer.chief
    delta = _delta0(scorer.a)
    times, states, chief0, _ = propagate_from_chief_and_relative(
        chief, delta, scorer.t_final, scorer.sample_dt_s
    )
    hist, _ = roe_classical_element_histories(chief0, times, states)
    dyn = np.asarray(scorer._dyn_times, dtype=float)
    r_eci, v_eci = classical_elements_to_eci_batch(
        hist["sma_m"], hist["ecc"], hist["inc_rad"],
        hist["raan_rad"], hist["argp_rad"], hist["M_rad"],
    )
    r = eci_to_ecef_batch(r_eci, dyn)
    omega = np.array([0.0, 0.0, EARTH_ROT_RATE])
    return eci_to_ecef_batch(v_eci, dyn) - np.cross(omega, r)


def _tx_ecef_state(scorer: MultiConstellationScorer, event_idx: np.ndarray):
    cat = scorer.catalogs["GPS"]
    tx = scorer._tx["GPS"]
    ep = cat.event_epoch_idx[event_idx]
    t_ev = np.asarray(scorer._dyn_times, dtype=float)[ep]
    packed = {k: v[cat.event_tx_idx[event_idx]] for k, v in tx._packed.items()}
    packed["epoch"] = packed["epoch"] - t_ev
    r_eci, v_eci = _propagate_j2_from_arrays(packed, 0.0)
    r = eci_to_ecef_batch(r_eci, t_ev)
    omega = np.array([0.0, 0.0, EARTH_ROT_RATE])
    v = eci_to_ecef_batch(v_eci, t_ev) - np.cross(omega, r)
    return r, v


def _local_models(xs, e_hat, g_hat, r_t, v_t, r_c, v_c, step_m: float = 250.0):
    """Quadratic path and linear Doppler fit at one specular point."""

    def surface(y, chi):
        raw = xs + y * e_hat + chi * g_hat
        return _project_onto_ellipsoid_batch(raw.reshape(1, 3))[0]

    def path_doppler(pt):
        d_t = pt - r_t
        d_c = pt - r_c
        rt = np.linalg.norm(d_t)
        rc = np.linalg.norm(d_c)
        path = rt + rc
        rate = -(d_t @ v_t) / rt - (d_c @ v_c) / rc
        doppler = -rate * 1_575.42e6 / C_LIGHT
        return path, doppler

    origin = surface(0.0, 0.0)
    p0, f0 = path_doppler(origin)
    samples = {
        "yy": (step_m, 0.0),
        "ym": (-step_m, 0.0),
        "cc": (0.0, step_m),
        "cm": (0.0, -step_m),
        "pp": (step_m, step_m),
        "pm": (step_m, -step_m),
    }
    val = {}
    for key, (y, chi) in samples.items():
        val[key] = path_doppler(surface(y, chi))
    hyy = (val["yy"][0] + val["ym"][0] - 2.0 * p0) / step_m**2
    hcc = (val["cc"][0] + val["cm"][0] - 2.0 * p0) / step_m**2
    hyc = (val["pp"][0] + path_doppler(surface(-step_m, -step_m))[0]
           - val["pm"][0] - path_doppler(surface(-step_m, step_m))[0]) / (4.0 * step_m**2)
    dfdy = (val["yy"][1] - val["ym"][1]) / (2.0 * step_m)
    dfdc = (val["cc"][1] - val["cm"][1]) / (2.0 * step_m)

    def predict(y, chi):
        raw = xs + y[:, None] * e_hat + chi[:, None] * g_hat
        pts = _project_onto_ellipsoid_batch(raw)
        d_t = pts - r_t
        d_c = pts - r_c
        rt = np.linalg.norm(d_t, axis=1)
        rc = np.linalg.norm(d_c, axis=1)
        path = rt + rc - p0
        rate = -(d_t @ v_t) / rt - (d_c @ v_c) / rc
        doppler = -rate * 1_575.42e6 / C_LIGHT - f0
        path_q = 0.5 * (hyy * y**2 + 2.0 * hyc * y * chi + hcc * chi**2)
        dop_l = dfdy * y + dfdc * chi
        return path, path_q, doppler, dop_l

    return predict


def _first_crossing(distance_m: np.ndarray, error: np.ndarray, level: float) -> float:
    hit = np.where(error >= level)[0]
    if hit.size == 0:
        return float("nan")
    i = int(hit[0])
    if i == 0:
        return float(distance_m[0])
    e0, e1 = float(error[i - 1]), float(error[i])
    d0, d1 = float(distance_m[i - 1]), float(distance_m[i])
    if e1 == e0:
        return d1
    return d0 + (level - e0) * (d1 - d0) / (e1 - e0)


def _contour_breakdown(scorer: MultiConstellationScorer, v_c_ecef: np.ndarray) -> dict:
    cat = scorer.catalogs["GPS"]
    n_hat = _surface_normal_batch(cat.event_r_specular_ecef_m)
    cos_i = -np.einsum("ij,ij->i", n_hat, cat.event_u_c)
    incidence = np.rad2deg(np.arccos(np.clip(cos_i, -1.0, 1.0)))
    order = np.argsort(incidence)
    picks = [int(order[int(round(q * (order.size - 1)))]) for q in (0.1, 0.3, 0.5, 0.7, 0.85, 0.95)]
    r_t, v_t = _tx_ecef_state(scorer, np.asarray(picks))
    delay_bin = float(delay_bin_m("GPS"))
    radii = np.linspace(0.0, 80_000.0, 321)
    azimuths = np.deg2rad(np.array([0.0, 30.0, 45.0, 60.0, 90.0]))
    per_event = []
    # Curves stacked over events, worst azimuth at each radius.
    path_err_bins = []
    dop_err_hz = []
    zone_radius_km = []
    for j, idx in enumerate(picks):
        xs = cat.event_r_specular_ecef_m[idx]
        e_hat = cat.event_e_hat[idx]
        g = np.cross(n_hat[idx], e_hat)
        g_hat = g / np.linalg.norm(g)
        ep = int(cat.event_epoch_idx[idx])
        predict = _local_models(
            xs, e_hat, g_hat, r_t[j], v_t[j],
            cat.r_chief_ecef_m[ep], v_c_ecef[ep],
        )
        # Model radius of the three-chip iso-delay along e_hat.
        y = radii
        chi0 = np.zeros_like(y)
        path, path_q, dop, dop_l = predict(y, chi0)
        # h_e from the local model: path_q = 0.5 * h_e * y^2 along e_hat.
        hyy = 2.0 * path_q[np.argmin(np.abs(radii - 5_000.0))] / 5_000.0**2
        tau3 = 3.0 * GPS_CHIP_M
        r3 = float(np.sqrt(2.0 * tau3 / hyy)) if hyy > 0 else float("nan")
        zone_radius_km.append(r3 / 1000.0)
        err_path = np.zeros_like(radii)
        err_dop = np.zeros_like(radii)
        for az in azimuths:
            yy = radii * np.cos(az)
            cc = radii * np.sin(az)
            path, path_q, dop, dop_l = predict(yy, cc)
            err_path = np.maximum(err_path, np.abs(path - path_q))
            err_dop = np.maximum(err_dop, np.abs(dop - dop_l))
        path_err_bins.append(err_path / delay_bin)
        dop_err_hz.append(err_dop)
        i3 = int(np.argmin(np.abs(radii - r3))) if np.isfinite(r3) else 0
        per_event.append({
            "incidence_deg": float(incidence[idx]),
            "h_e_per_m": float(cat.event_h_e[idx]),
            "zone_radius_km": float(r3 / 1000.0),
            "path_bins_at_3chip": float(err_path[i3] / delay_bin),
            "doppler_hz_at_3chip": float(err_dop[i3]),
            "path_km_one_bin": float(_first_crossing(radii, err_path, delay_bin) / 1000.0),
            "path_km_quarter_bin": float(_first_crossing(radii, err_path, 0.25 * delay_bin) / 1000.0),
            "doppler_km_one_bin": float(_first_crossing(radii, err_dop, DOPPLER_BIN_HZ) / 1000.0),
        })
        print(
            f"  contour inc={incidence[idx]:5.1f} deg  "
            f"3-chip radius={r3/1000:.1f} km  "
            f"path err there={err_path[i3]/delay_bin:.3f} bin  "
            f"Doppler err there={err_dop[i3]:.1f} Hz  "
            f"1-bin path at {_first_crossing(radii, err_path, delay_bin)/1000:.1f} km",
            flush=True,
        )
    path_err_bins = np.vstack(path_err_bins)
    dop_err_hz = np.vstack(dop_err_hz)
    return {
        "radius_km": (radii / 1000.0).tolist(),
        "path_err_bins_median": np.median(path_err_bins, axis=0).tolist(),
        "path_err_bins_min": np.min(path_err_bins, axis=0).tolist(),
        "path_err_bins_max": np.max(path_err_bins, axis=0).tolist(),
        "doppler_err_hz_median": np.median(dop_err_hz, axis=0).tolist(),
        "doppler_err_hz_min": np.min(dop_err_hz, axis=0).tolist(),
        "doppler_err_hz_max": np.max(dop_err_hz, axis=0).tolist(),
        "events": per_event,
        "zone_radius_km_median": float(np.median(zone_radius_km)),
        "path_bins_at_3chip_median": float(np.median([e["path_bins_at_3chip"] for e in per_event])),
        "path_bins_at_3chip_max": float(np.max([e["path_bins_at_3chip"] for e in per_event])),
        "doppler_hz_at_3chip_median": float(np.median([e["doppler_hz_at_3chip"] for e in per_event])),
        "doppler_hz_at_3chip_max": float(np.max([e["doppler_hz_at_3chip"] for e in per_event])),
        "path_km_one_bin_median": float(np.nanmedian([e["path_km_one_bin"] for e in per_event])),
        "path_km_one_bin_min": float(np.nanmin([e["path_km_one_bin"] for e in per_event])),
        "path_km_quarter_bin_median": float(np.nanmedian([e["path_km_quarter_bin"] for e in per_event])),
        "doppler_km_one_bin_median": float(np.nanmedian([e["doppler_km_one_bin"] for e in per_event])),
        "doppler_km_one_bin_min": float(np.nanmin([e["doppler_km_one_bin"] for e in per_event])),
    }


def _navigation(scorer: MultiConstellationScorer) -> dict:
    rng = np.random.default_rng(RNG_SEED)
    a_km = scorer.a / 1000.0
    rows = []
    for sigma_m in NAV_SIGMA_M:
        sigma_km = sigma_m / 1000.0
        sigma_e = sigma_m / scorer.a
        trials = []
        for _ in range(NAV_TRIALS):
            dx = np.array([
                rng.normal(0.0, sigma_km),
                rng.normal(0.0, sigma_e),
                rng.normal(0.0, sigma_e),
                rng.normal(0.0, sigma_km),
            ])
            kap, r_c, r_d = _score(scorer, X_GPS + dx)
            trials.append(_kappa_summary(kap, r_c, r_d)["C"])
        trials = np.asarray(trials, dtype=float)
        # One-at-a-time shifts, both signs, so the sensitive element is visible.
        axis = {}
        labels = ("delta_lambda_km", "delta_ex", "delta_ey", "delta_iy_km")
        steps = (sigma_km, sigma_e, sigma_e, sigma_km)
        for i, name in enumerate(labels):
            pair = []
            for sign in (+1.0, -1.0):
                dx = np.zeros(4)
                dx[i] = sign * steps[i]
                kap, r_c, r_d = _score(scorer, X_GPS + dx)
                pair.append(_kappa_summary(kap, r_c, r_d)["C"])
            axis[name] = {"plus": pair[0], "minus": pair[1]}
        row = {
            "sigma_m": sigma_m,
            "C_mean": float(np.mean(trials)),
            "C_std": float(np.std(trials)),
            "C_p10": float(np.percentile(trials, 10)),
            "C_p90": float(np.percentile(trials, 90)),
            "C_min": float(np.min(trials)),
            "C_max": float(np.max(trials)),
            "axis": axis,
            "a_km": a_km,
        }
        rows.append(row)
        print(
            f"  nav σ={sigma_m:g} m  C={row['C_mean']:.4f} "
            f"[{row['C_p10']:.4f}, {row['C_p90']:.4f}]",
            flush=True,
        )
    return {"trials": NAV_TRIALS, "levels": rows}


def _figures(seq_kappa: np.ndarray, contour: dict, nav: dict, base_c: float) -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    finite = seq_kappa[np.isfinite(seq_kappa)]
    hi = max(float(np.percentile(finite, 99)), SIGMA_MIN) * 1.05
    bins = np.linspace(0.0, hi, 40)
    fig, ax = plt.subplots(figsize=(6.4, 4.0))
    ax.hist(finite, bins=bins, color="C0", edgecolor="white", linewidth=0.4)
    ax.axvline(SIGMA_MIN, color="C3", lw=1.4, label=rf"$\sigma_{{\min}}={SIGMA_MIN:g}$")
    ax.set_xlim(0.0, 0.42)
    ax.set_xlabel(r"$\sigma$")
    ax.set_ylabel("specular points")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=9)
    fig.tight_layout()
    fig.savefig(OUT_DIR / "sim_cyg01_gps_sequential.png", dpi=160)
    plt.close(fig)

    r = np.asarray(contour["radius_km"])
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.6))
    ax = axes[0]
    ax.fill_between(r, contour["path_err_bins_min"], contour["path_err_bins_max"], color="C0", alpha=0.25)
    ax.plot(r, contour["path_err_bins_median"], color="C0", lw=1.6)
    ax.axhline(1.0, color="C3", lw=1.0)
    ax.axvline(contour["zone_radius_km_median"], color="0.3", ls="--", lw=1.0)
    ax.set_xlabel("distance from specular point (km)")
    ax.set_ylabel("excess-path error (delay bins)")
    ax.set_xlim(0, 80)
    ax.set_ylim(0, max(2.0, float(np.max(contour["path_err_bins_max"])) * 1.05))
    ax.grid(True, alpha=0.3)
    ax = axes[1]
    ax.fill_between(
        r, np.asarray(contour["doppler_err_hz_min"]) / DOPPLER_BIN_HZ,
        np.asarray(contour["doppler_err_hz_max"]) / DOPPLER_BIN_HZ,
        color="C1", alpha=0.25,
    )
    ax.plot(r, np.asarray(contour["doppler_err_hz_median"]) / DOPPLER_BIN_HZ, color="C1", lw=1.6)
    ax.axhline(1.0, color="C3", lw=1.0)
    ax.axvline(contour["zone_radius_km_median"], color="0.3", ls="--", lw=1.0)
    ax.set_xlabel("distance from specular point (km)")
    ax.set_ylabel("Doppler error (500 Hz bins)")
    ax.set_xlim(0, 80)
    ax.grid(True, alpha=0.3)
    fig.tight_layout()
    fig.savefig(OUT_DIR / "sim_cyg01_gps_contour_error.png", dpi=160)
    plt.close(fig)

    levels = nav["levels"]
    x = np.arange(len(levels))
    mean = [row["C_mean"] for row in levels]
    lo = [row["C_mean"] - row["C_p10"] for row in levels]
    hi = [row["C_p90"] - row["C_mean"] for row in levels]
    fig, ax = plt.subplots(figsize=(6.2, 3.8))
    ax.errorbar(x, mean, yerr=np.vstack([lo, hi]), fmt="o", color="C0", capsize=4, lw=1.2)
    ax.axhline(base_c, color="0.3", ls="--", lw=1.0)
    ax.set_xticks(x, [f"{int(row['sigma_m'])} m" for row in levels])
    ax.set_xlabel(r"state perturbation, $1\sigma$")
    ax.set_ylabel(r"$C$")
    lo_c = min(row["C_p10"] for row in levels)
    hi_c = max(row["C_p90"] for row in levels)
    pad = max(0.01, 0.15 * (hi_c - lo_c))
    ax.set_ylim(min(lo_c, base_c) - pad, min(1.0, max(hi_c, base_c) + pad))
    ax.grid(True, alpha=0.3)
    fig.tight_layout()
    fig.savefig(OUT_DIR / "sim_cyg01_gps_nav_error.png", dpi=160)
    plt.close(fig)


def main() -> None:
    chief = _load_cyg_mean_chief(1)
    window = window_for_chief(chief, ["GPS"])
    print(format_window(window), flush=True)
    n = chief.a * np.sqrt(MU_EARTH / chief.a**3)
    dlambda_km = n * DT_AHEAD_S / 1000.0
    print(f"sequential δλ = {dlambda_km:.3f} km  (a n Δt, Δt=+{DT_AHEAD_S:g} s)", flush=True)
    scorer = MultiConstellationScorer(
        chief, ["GPS"],
        n_orbits=float(window.n_chief),
        sigma_min=SIGMA_MIN,
        overlap_alpha=OVERLAP_ALPHA,
    )
    x_seq = np.array([dlambda_km, 0.0, 0.0, 0.0])
    print("Scoring sequential deputy...", flush=True)
    kap_seq, r_c, r_d_seq = _score(scorer, x_seq)
    seq = _kappa_summary(kap_seq, r_c, r_d_seq)
    print("sequential", json.dumps(seq), flush=True)
    print("Scoring published GPS deputy on the same catalog...", flush=True)
    kap_opt, r_c, r_d_opt = _score(scorer, X_GPS)
    opt = _kappa_summary(kap_opt, r_c, r_d_opt)
    print("optimal", json.dumps(opt), flush=True)
    print("Contour breakdown...", flush=True)
    v_c = _chief_ecef_velocity(scorer)
    contour = _contour_breakdown(scorer, v_c)
    print("Navigation perturbations...", flush=True)
    nav = _navigation(scorer)
    _figures(kap_seq, contour, nav, opt["C"])
    # Curves are long; keep the summary the thesis is written from.
    contour_brief = {k: v for k, v in contour.items() if not k.endswith(("_median", "_min", "_max")) or k.startswith("zone") or k.startswith("path_") or k.startswith("doppler_")}
    # Drop the sampled curves from the JSON; the figure has them.
    for key in (
        "radius_km", "path_err_bins_median", "path_err_bins_min", "path_err_bins_max",
        "doppler_err_hz_median", "doppler_err_hz_min", "doppler_err_hz_max",
    ):
        contour_brief.pop(key, None)
    payload = {
        "delta_t_s": DT_AHEAD_S,
        "delta_lambda_km": dlambda_km,
        "delay_bin_m": float(delay_bin_m("GPS")),
        "outer_ring_path_m": float(outer_ring_path_m("GPS")),
        "n_chief_orbits": int(window.n_chief),
        "sequential": seq,
        "optimal_mean_orbit": opt,
        "contour": contour_brief,
        "navigation": nav,
    }
    SUMMARY_PATH.parent.mkdir(parents=True, exist_ok=True)
    SUMMARY_PATH.write_text(json.dumps(payload, indent=2))
    # Keep the curves for the figure in a sidecar, already drawn.
    np.savez(
        SUMMARY_PATH.with_suffix(".npz"),
        kappa_sequential=kap_seq,
        radius_km=np.asarray(contour["radius_km"]),
        path_err_bins_median=np.asarray(contour["path_err_bins_median"]),
        path_err_bins_min=np.asarray(contour["path_err_bins_min"]),
        path_err_bins_max=np.asarray(contour["path_err_bins_max"]),
        doppler_err_hz_median=np.asarray(contour["doppler_err_hz_median"]),
        doppler_err_hz_min=np.asarray(contour["doppler_err_hz_min"]),
        doppler_err_hz_max=np.asarray(contour["doppler_err_hz_max"]),
    )
    print(f"Wrote {SUMMARY_PATH}", flush=True)


if __name__ == "__main__":
    main()
