#!/usr/bin/env python3
"""
Diagnostic plots for a refined design: SigDDGI score and long-window Orekit
relative dynamics (RTN).

Does not re-run Bayesian optimization. Uses a saved best design (JSON/CSV row)
or explicit ROE components.

Examples::

    python plot_refine_diagnostics.py \\
      --best figures/refine_orekit_Cr0.873_o1_gps_refine_r90_gps_best.json \\
      --constellations GPS --r-cut 0.873 --plot-dt-s 30

    # Two-week relative dynamics only
    python plot_refine_diagnostics.py \\
      --best figures/refine_orekit_Cr0.873_o1_gps_refine_r90_gps_best.json \\
      --duration-days 14 --plot-dt-s 60 --tag 14d --relative-only
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

OPTIMIZER_DIR = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(OPTIMIZER_DIR))
sys.path.insert(0, str(Path(__file__).resolve().parent))

from j2_roe_core import (  # noqa: E402
    MU_EARTH,
    classical_mean_to_eci_osculating,
    reconstruct_deputy_from_relative,
)
from cygnss_chief import (  # noqa: E402
    EPOCH_UTC,
    _true_relative_rtn,
    add_chief_arguments,
    load_chief,
)
from roe_design import _delta0  # noqa: E402
from propagator_orekit.propagate import (  # noqa: E402
    OrekitPropagationConfig,
    orekit_propagate_rv_history,
)
from refine_roe_local import (  # noqa: E402
    FIG_DIR,
    OrekitRefineScorer,
    _plot_relative_dynamics_3d,
    _slug,
)
from signal_models import sigma_for_resolvable_fraction  # noqa: E402

SAMPLE_DT_S = 300.0


def _load_x(path: Path) -> np.ndarray:
    data = json.loads(path.read_text())
    if isinstance(data, list):
        data = data[0]
    return np.array(
        [
            float(data["delta_lambda_km"]),
            float(data["delta_ex"]),
            float(data["delta_ey"]),
            float(data["delta_iy_km"]),
        ],
        dtype=float,
    )


def _propagate_rtn(
    chief,
    x_phys: np.ndarray,
    *,
    duration_s: float,
    plot_dt_s: float,
    cfg: OrekitPropagationConfig,
) -> tuple[np.ndarray, np.ndarray]:
    times = np.arange(0.0, float(duration_s) + 0.5 * plot_dt_s, plot_dt_s)
    delta = _delta0(
        float(chief.a),
        dlambda_m=float(x_phys[0]) * 1000.0,
        dex=float(x_phys[1]),
        dey=float(x_phys[2]),
        diy_m=float(x_phys[3]) * 1000.0,
    )
    dep0 = reconstruct_deputy_from_relative(chief, delta)
    # Mean-line design → Kozai-forward osculating Cartesian ICs for Cowell.
    r_c0, v_c0 = classical_mean_to_eci_osculating(chief)
    r_d0, v_d0 = classical_mean_to_eci_osculating(dep0)
    print(
        f"Orekit prop: duration={duration_s / 86400:.2f} day, "
        f"dt={plot_dt_s:g} s, n={times.size}",
        flush=True,
    )
    t0 = time.perf_counter()
    ok_c = orekit_propagate_rv_history(r_c0, v_c0, EPOCH_UTC, times, config=cfg)
    ok_d = orekit_propagate_rv_history(r_d0, v_d0, EPOCH_UTC, times, config=cfg)
    print(f"  done in {time.perf_counter() - t0:.1f} s", flush=True)
    rtn = (
        _true_relative_rtn(
            np.asarray(ok_c["pos_eci_m"], dtype=float),
            np.asarray(ok_c["vel_eci_mps"], dtype=float),
            np.asarray(ok_d["pos_eci_m"], dtype=float),
        )
        / 1000.0
    )
    return times, rtn


def _plot_long_window(
    times_s: np.ndarray,
    rtn_km: np.ndarray,
    *,
    title: str,
) -> plt.Figure:
    """RTN 3D + components vs time for long-window diagnostics."""
    fig = plt.figure(figsize=(12.5, 9.0))
    gs = fig.add_gridspec(3, 2, height_ratios=[2.2, 1.0, 1.0], hspace=0.35, wspace=0.28)
    ax3d = fig.add_subplot(gs[0, :], projection="3d")
    ax_r = fig.add_subplot(gs[1, 0])
    ax_t = fig.add_subplot(gs[1, 1])
    ax_n = fig.add_subplot(gs[2, 0])
    ax_d = fig.add_subplot(gs[2, 1])

    r, t, n = rtn_km[:, 0], rtn_km[:, 1], rtn_km[:, 2]
    days = times_s / 86400.0
    # Color by time so evolution is visible in 3D.
    for i in range(0, times_s.size - 1, max(1, times_s.size // 400)):
        j = min(i + max(1, times_s.size // 400), times_s.size)
        frac = float(i) / max(times_s.size - 1, 1)
        color = plt.cm.viridis(frac)
        ax3d.plot(n[i:j], t[i:j], r[i:j], color=color, lw=0.9)
    ax3d.scatter([n[0]], [t[0]], [r[0]], color="tab:green", marker="o", s=36, label="t=0")
    ax3d.scatter([n[-1]], [t[-1]], [r[-1]], color="tab:red", marker="x", s=48, label="t_end")
    nt_span = max(float(np.ptp(n)), float(np.ptp(t)), 1.0)
    r_span = max(float(np.ptp(r)), 1.0)
    n_mid = 0.5 * (float(n.min()) + float(n.max()))
    t_mid = 0.5 * (float(t.min()) + float(t.max()))
    pad = 0.1
    half = 0.5 * nt_span * (1.0 + 2.0 * pad)
    ax3d.set_xlim(n_mid - half, n_mid + half)
    ax3d.set_ylim(t_mid - half, t_mid + half)
    ax3d.set_zlim(float(r.min()) - pad * r_span, float(r.max()) + pad * r_span)
    ax3d.set_xlabel("N [km]")
    ax3d.set_ylabel("T [km]")
    ax3d.set_zlabel("R [km]")
    ax3d.view_init(elev=28, azim=-60)
    ax3d.set_title("Relative trajectory (color = time)")
    ax3d.legend(loc="upper left", fontsize=8)

    ax_r.plot(days, r, color="tab:blue", lw=1.0)
    ax_r.set_ylabel("R [km]")
    ax_r.set_title("Radial")
    ax_r.grid(True, alpha=0.3)
    ax_t.plot(days, t, color="tab:orange", lw=1.0)
    ax_t.set_ylabel("T [km]")
    ax_t.set_title("Along-track")
    ax_t.grid(True, alpha=0.3)
    ax_n.plot(days, n, color="tab:green", lw=1.0)
    ax_n.set_xlabel("Time [days]")
    ax_n.set_ylabel("N [km]")
    ax_n.set_title("Cross-track")
    ax_n.grid(True, alpha=0.3)
    dist = np.linalg.norm(rtn_km, axis=1)
    ax_d.plot(days, dist, color="0.2", lw=1.1)
    ax_d.set_xlabel("Time [days]")
    ax_d.set_ylabel("|Δr| [km]")
    ax_d.set_title(
        f"|Δr| ∈ [{dist.min():.1f}, {dist.max():.1f}] km"
    )
    ax_d.grid(True, alpha=0.3)

    fig.suptitle(title, fontsize=11)
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    return fig


def main(argv: list[str] | None = None) -> None:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--best", type=Path, required=True, help="Best-design JSON from refine")
    p.add_argument("--constellations", nargs="+", default=["MUOS"])
    p.add_argument(
        "--r-cut",
        type=float,
        default=0.873,
        help="Specular point counts when R(σ) is at least this resolved-pair fraction",
    )
    p.add_argument(
        "--n-orbits",
        type=float,
        default=None,
        help="Scoring window in chief orbits (default: repeating space track)",
    )
    p.add_argument(
        "--duration-days",
        type=float,
        default=None,
        help="If set, propagate this many days for relative dynamics (overrides n-orbits for RTN)",
    )
    p.add_argument("--plot-dt-s", type=float, default=30.0)
    p.add_argument(
        "--relative-only",
        action="store_true",
        help="Skip the specular catalog and score only the Orekit relative orbit",
    )
    p.add_argument("--tag", default="")
    p.add_argument(
        "--chief-sat",
        type=int,
        default=2,
        help="CYGNSS satellite number used as the chief (mean elements from its L1 file)",
    )
    add_chief_arguments(p)
    args = p.parse_args(argv)

    x = _load_x(args.best)
    names = list(args.constellations)
    chief = load_chief(args)
    if args.n_orbits is None:
        from repeating_track import format_window, window_for_chief
        window = window_for_chief(chief, names)
        n_orbits = float(window.n_chief)
        print(format_window(window), flush=True)
    else:
        n_orbits = float(args.n_orbits)
    a = float(chief.a)
    period = 2.0 * np.pi * np.sqrt(a**3 / MU_EARTH)
    cfg = OrekitPropagationConfig(enable_third_body=True)
    tag = f"_{args.tag}" if args.tag else ""
    slug = _slug(names)
    args.sigma_min = sigma_for_resolvable_fraction(args.r_cut)
    band = f"r{args.r_cut:g}"
    FIG_DIR.mkdir(parents=True, exist_ok=True)

    print(
        f"Design: δλ={x[0]:.3f} km, δe_x={x[1]:.6f}, δe_y={x[2]:.6f}, δi_y={x[3]:.3f} km",
        flush=True,
    )

    if not args.relative_only:
        scorer = OrekitRefineScorer.build(
            chief,
            names,
            n_orbits=n_orbits,
            sample_dt_s=SAMPLE_DT_S,
            sigma_min=args.sigma_min,
            orekit_cfg=cfg,
        )
        print("Scoring best design (specular cadence)...", flush=True)
        best_ev, _, _ = scorer.evaluate_detailed(x)
        print(f"C={best_ev.C_band:.4f} at R≥{args.r_cut:g} (σ≥{args.sigma_min:.4f})", flush=True)

        times_plot, rtn_km = scorer.relative_rtn_dense_km(x, plot_dt_s=args.plot_dt_s)
        rtn_path = FIG_DIR / f"refine_orekit_C{band}_{slug}{tag}_relative_rtn.png"
        rtn_fig = _plot_relative_dynamics_3d(
            times_plot,
            rtn_km,
            title=(
                f"Orekit relative dynamics — best refine design ({', '.join(names)})\n"
                f"|Δr| ∈ [{np.min(np.linalg.norm(rtn_km, axis=1)):.1f}, "
                f"{np.max(np.linalg.norm(rtn_km, axis=1)):.1f}] km; "
                f"plot dt={args.plot_dt_s:g} s"
            ),
        )
        rtn_fig.savefig(rtn_path, dpi=160)
        plt.close(rtn_fig)
        print(f"Saved: {rtn_path}", flush=True)

    if args.duration_days is not None or args.relative_only:
        days = float(args.duration_days) if args.duration_days is not None else (
            float(n_orbits) * period / 86400.0
        )
        duration_s = days * 86400.0
        times, rtn = _propagate_rtn(
            chief, x, duration_s=duration_s, plot_dt_s=args.plot_dt_s, cfg=cfg
        )
        day_tag = f"{days:g}d".replace(".", "p")
        out = FIG_DIR / f"orekit_relative_{slug}{tag}_{day_tag}.png"
        fig = _plot_long_window(
            times,
            rtn,
            title=(
                f"Orekit relative dynamics over {days:g} days ({', '.join(names)})\n"
                rf"$\delta\lambda={x[0]:.2f}$ km, $\delta e_x={x[1]:.5f}$, "
                rf"$\delta e_y={x[2]:.5f}$, $\delta i_y={x[3]:.2f}$ km; "
                f"dt={args.plot_dt_s:g} s"
            ),
        )
        fig.savefig(out, dpi=160)
        plt.close(fig)
        dist = np.linalg.norm(rtn, axis=1)
        print(
            f"Saved: {out}\n"
            f"  |Δr| range over {days:g} d: [{dist.min():.1f}, {dist.max():.1f}] km",
            flush=True,
        )


if __name__ == "__main__":
    main()
