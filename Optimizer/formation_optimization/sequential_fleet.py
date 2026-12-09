#!/usr/bin/env python3
"""+3.5 s single-receiver score on one CYGNSS mean orbit.

Same GPS catalog rules as the CYG01 sequential case: sigma_min = 0.338,
overlap alpha = 1, incidence at most 60 deg. The deputy is the chief
3.5 s later, delta-lambda = a*n*dt and the other relative elements zero.

Also records how the chief iso-Doppler direction sits relative to the
along-track and cross-track directions in the tangent plane.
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
from repeating_track import window_for_chief  # noqa: E402
from specular_point import _surface_normal_batch  # noqa: E402
from roe_design import _delta0  # noqa: E402
from roe_propagation import (  # noqa: E402
    propagate_from_chief_and_relative,
    roe_deputy_classical_history,
)
from specular_catalog import _run_angle_case_with_catalog  # noqa: E402
from specular_point import EARTH_ROT_RATE, eci_to_ecef_batch  # noqa: E402
from thesis_revision_metrics import (  # noqa: E402
    DT_AHEAD_S,
    OUT_DIR,
    OVERLAP_ALPHA,
    SIGMA_MIN,
    _chief_ecef_velocity,
    _kappa_summary,
)
from tx_orbit_j2 import _propagate_j2_from_arrays  # noqa: E402

OUT = HERE / "figures"


def _score_fleet(scorer: MultiConstellationScorer, name: str, x: np.ndarray):
    chief = scorer.chief
    delta = _delta0(
        scorer.a,
        dlambda_m=float(x[0]) * 1000.0,
        dex=float(x[1]),
        dey=float(x[2]),
        diy_m=float(x[3]) * 1000.0,
    )
    cat = scorer.catalogs[name]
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
        label=name, dof_value=float("nan"), dyn_times=dyn,
        delay_bin_m=scorer.delay_bin_m[name],
        outer_ring_path_m=scorer.outer_ring_path_m[name],
        overlap_alpha=scorer.overlap_alpha,
    )
    return run.kappa_all, cat.r_chief_ecef_m, r_d


def _alignment(scorer: MultiConstellationScorer, name: str, v_c: np.ndarray) -> dict:
    """Absolute dots of e_hat with the tangent along-track and cross-track axes."""
    cat = scorer.catalogs[name]
    ep = cat.event_epoch_idx
    n_hat = _surface_normal_batch(cat.event_r_specular_ecef_m)
    v = v_c[ep]
    v_tan = v - np.einsum("ij,ij->i", n_hat, v)[:, None] * n_hat
    v_hat = v_tan / np.linalg.norm(v_tan, axis=1, keepdims=True)
    c_hat = np.cross(n_hat, v_hat)
    e = cat.event_e_hat
    along = np.abs(np.einsum("ij,ij->i", e, v_hat))
    cross = np.abs(np.einsum("ij,ij->i", e, c_hat))
    return {
        "along_median": float(np.median(along)),
        "along_p90": float(np.percentile(along, 90)),
        "cross_median": float(np.median(cross)),
        "cross_p10": float(np.percentile(cross, 10)),
        "fraction_closer_to_cross": float(np.mean(cross >= along)),
    }


def _gradient_share(scorer: MultiConstellationScorer, name: str, v_c: np.ndarray) -> dict:
    """Transmitter and receiver pieces of the tangential Doppler gradient."""
    cat = scorer.catalogs[name]
    ep = cat.event_epoch_idx
    tx = scorer._tx[name]
    t_ev = np.asarray(scorer._dyn_times, dtype=float)[ep]
    packed = {k: v[cat.event_tx_idx] for k, v in tx._packed.items()}
    packed["epoch"] = packed["epoch"] - t_ev
    r_eci, v_eci = _propagate_j2_from_arrays(packed, 0.0)
    r_t = eci_to_ecef_batch(r_eci, t_ev)
    omega = np.array([0.0, 0.0, EARTH_ROT_RATE])
    v_t = eci_to_ecef_batch(v_eci, t_ev) - np.cross(omega, r_t)
    xs = cat.event_r_specular_ecef_m
    r_c = cat.r_chief_ecef_m[ep]
    vc = v_c[ep]

    def perp(u, vec):
        return vec - np.einsum("ij,ij->i", u, vec)[:, None] * u

    d_t = xs - r_t
    d_c = xs - r_c
    rho_t = np.linalg.norm(d_t, axis=1, keepdims=True)
    rho_c = np.linalg.norm(d_c, axis=1, keepdims=True)
    n_hat = _surface_normal_batch(xs)
    g_t = perp(n_hat, perp(d_t / rho_t, v_t) / rho_t)
    g_c = perp(n_hat, perp(d_c / rho_c, vc) / rho_c)
    gt = np.linalg.norm(g_t, axis=1)
    gc = np.linalg.norm(g_c, axis=1)
    return {
        "tx_over_rx_median": float(np.median(gt / np.maximum(gc, 1e-30))),
        "tx_fraction_median": float(np.median(gt / np.maximum(gt + gc, 1e-30))),
    }


def _sigma_histogram(kappa: np.ndarray, path: Path) -> None:
    """Same histogram as the GPS sequential figure, with the axis set by the data."""
    finite = np.asarray(kappa, dtype=float)
    finite = finite[np.isfinite(finite)]
    hi = max(float(np.percentile(finite, 99)), SIGMA_MIN) * 1.05
    bins = np.linspace(0.0, hi, 40)
    fig, ax = plt.subplots(figsize=(6.4, 4.0))
    ax.hist(finite, bins=bins, color="C0", edgecolor="white", linewidth=0.4)
    ax.axvline(SIGMA_MIN, color="C3", lw=1.4, label=rf"$\sigma_{{\min}}={SIGMA_MIN:g}$")
    ax.set_xlim(0.0, hi)
    ax.set_xlabel(r"$\sigma$")
    ax.set_ylabel("specular points")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=9)
    fig.tight_layout()
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=160)
    plt.close(fig)
    print(f"Wrote {path}", flush=True)


def main() -> None:
    sat = int(sys.argv[1])
    name = sys.argv[2] if len(sys.argv) > 2 else "GPS"
    chief = _load_cyg_mean_chief(sat)
    window = window_for_chief(chief, [name])
    n = chief.a * np.sqrt(MU_EARTH / chief.a**3)
    dlambda_km = float(n * DT_AHEAD_S / 1000.0)
    print(
        f"CYG{sat:02d} {name}  a={chief.a/1000:.3f} km  i={np.rad2deg(chief.i):.3f} deg  "
        f"N_c={window.n_chief}  δλ={dlambda_km:.3f} km",
        flush=True,
    )
    scorer = MultiConstellationScorer(
        chief, [name],
        n_orbits=float(window.n_chief),
        sigma_min=SIGMA_MIN,
        overlap_alpha=OVERLAP_ALPHA,
    )
    v_c = _chief_ecef_velocity(scorer)
    kap, r_c, r_d = _score_fleet(scorer, name, np.array([dlambda_km, 0.0, 0.0, 0.0]))
    summary = _kappa_summary(kap, r_c, r_d)
    align = _alignment(scorer, name, v_c)
    share = _gradient_share(scorer, name, v_c)
    payload = {
        "sat": sat,
        "constellation": name,
        "a_km": chief.a / 1000.0,
        "inc_deg": float(np.rad2deg(chief.i)),
        "n_chief": int(window.n_chief),
        "delta_lambda_km": dlambda_km,
        "C": summary["C"],
        "n": summary["n"],
        "n_overlap_fail": summary["n_overlap_fail"],
        "n_sigma_fail": summary["n_sigma_fail"],
        "sigma_median": summary["sigma_median"],
        "sigma_p10": summary["sigma_p10"],
        "sigma_p90": summary["sigma_p90"],
        "R_mean_all": summary["R_mean_all"],
        "alignment": align,
        "gradient": share,
    }
    OUT.mkdir(parents=True, exist_ok=True)
    tag = "" if name == "GPS" else f"_{name.lower()}"
    if name != "GPS":
        _sigma_histogram(kap, OUT_DIR / f"sim_cyg{sat:02d}_{name.lower()}_sequential.png")
    path = OUT / f"sequential_cyg{sat:02d}{tag}.json"
    path.write_text(json.dumps(payload, indent=2))
    print(f"CYG{sat:02d}  C={summary['C']:.4f}  n={summary['n']}  wrote {path}", flush=True)
    print(json.dumps(payload), flush=True)


if __name__ == "__main__":
    main()
