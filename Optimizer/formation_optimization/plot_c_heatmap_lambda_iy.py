#!/usr/bin/env python3
"""
Grid heatmap of κ-compliance C over (δλ, δi_y) at fixed eccentricity.

Default eccentricity is the last distance-ON α=1 BO optimum; override with
--delta-ex / --delta-ey and name outputs via --stem / --out-stem / --tag.
Only jointly distance-feasible cells are scored. Outputs PNG + CSV under
figures/.
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
import time
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

OPTIMIZER_DIR = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(OPTIMIZER_DIR))
sys.path.insert(0, str(Path(__file__).resolve().parent))

from cygnss_chief import _load_cyg_mean_chief  # noqa: E402
from j2_roe_core import MU_EARTH  # noqa: E402
from bayes_opt_roe import MultiConstellationScorer  # noqa: E402
from roe_distance_bounds import (  # noqa: E402
    DEFAULT_DISTANCE_METHOD,
    DEFAULT_R_MAX_KM,
    DistanceConstraints,
    sampling_envelope_phys,
)
from signal_models import MAX_INCIDENCE_DEG, sigma_for_resolvable_fraction  # noqa: E402
from specular_catalog import SAMPLE_DT_S  # noqa: E402

FIG_DIR = Path(__file__).resolve().parent / "figures"

# Published CYG01 GPS deputy from the thesis (Orekit refinement of the r90 screen).
LASTOPT_JSON = (
    FIG_DIR / "refine_orekit_Ck0.338_o1_gps_refine_r90_gps_best.json"
)
MUOS_JSON = (
    FIG_DIR / "refine_orekit_Ck0.338_o1_muos_refine_map180_muos_dmin_best.json"
)

DEFAULT_DEX = 0.0005554924851268878
DEFAULT_DEY = 0.0005432390109570868
DEFAULT_LASTOPT_LAM = 0.854675590908542
DEFAULT_LASTOPT_IY = -21.437451972195618


def _load_marker(path: Path | None) -> tuple[float, float, float] | None:
    if path is None or not path.is_file():
        return None
    d = json.loads(path.read_text())
    return (
        float(d["delta_lambda_km"]),
        float(d["delta_iy_km"]),
        float(d.get("C_kappa", d.get("C_k0.25_o1", d.get("C_k0.25", float("nan"))))),
    )


def _parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--chief-sat", type=int, default=2)
    p.add_argument("--constellations", nargs="+", default=["GPS"])
    p.add_argument(
        "--n-orbits",
        type=float,
        default=None,
        help="Chief-orbit window (default: repeating space track of the fleets)",
    )
    p.add_argument("--n-grid", type=int, default=30, help="points per axis (~30×30)")
    p.add_argument("--r-max-km", type=float, default=DEFAULT_R_MAX_KM)
    p.add_argument("--r-min-km", type=float, default=None)
    p.add_argument(
        "--r-cut",
        type=float,
        default=0.873,
        help="Specular point counts when R(σ) is at least this resolved-pair fraction",
    )
    p.add_argument("--overlap-alpha", type=float, default=1.0)
    p.add_argument("--max-incidence-deg", type=float, default=MAX_INCIDENCE_DEG)
    p.add_argument("--delta-ex", type=float, default=DEFAULT_DEX)
    p.add_argument("--delta-ey", type=float, default=DEFAULT_DEY)
    p.add_argument("--lastopt-json", type=Path, default=LASTOPT_JSON)
    p.add_argument("--distfree-json", type=Path, default=None)
    p.add_argument(
        "--stem",
        "--out-stem",
        dest="stem",
        type=str,
        default="c_heatmap_gps",
        help="output basename under figures/ (PNG+CSV)",
    )
    p.add_argument(
        "--tag",
        type=str,
        default=None,
        help="if set, replaces the 'lastopt' token in the default stem "
        "(ignored when --stem/--out-stem is given explicitly)",
    )
    p.add_argument(
        "--e-note",
        type=str,
        default=None,
        help="optional subtitle note about the fixed eccentricity slice "
        "(e.g. GPS-lastopt e for cross-Tx comparison)",
    )
    p.add_argument(
        "--muos-best-json",
        type=Path,
        default=None,
        help="optional MUOS distON best.json to overlay as a secondary marker",
    )
    p.add_argument(
        "--marker-label",
        type=str,
        default=None,
        help="legend label for the primary (δλ,δi_y) marker; default depends "
        "on constellation (GPS lastopt vs GPS lastopt reference)",
    )
    p.add_argument(
        "--solutions-json",
        type=Path,
        default=None,
        help="multi-start solutions JSON; each entry is marked on the slice",
    )
    p.add_argument(
        "--no-legacy-markers",
        action="store_true",
        help="do not overlay the stored distfree or MUOS reference markers",
    )
    p.add_argument(
        "--designs-csv",
        type=Path,
        default=None,
        help="BO history CSV; every evaluation is drawn on the (δλ, δi_y) slice",
    )
    p.add_argument(
        "--guide",
        action="append",
        default=[],
        metavar="LAM,IY,LABEL",
        help="Extra marker on the slice, comma-separated. Repeatable.",
    )
    return p.parse_args()


def main() -> None:
    args = _parse_args()
    args.sigma_min = sigma_for_resolvable_fraction(args.r_cut)
    t_wall0 = time.perf_counter()

    default_stem = "c_heatmap_gps"
    if args.tag and args.stem == default_stem:
        args.stem = default_stem.replace("lastopt", str(args.tag), 1)

    lastopt = _load_marker(args.lastopt_json)
    if lastopt is not None:
        last_lam, last_iy, last_c_ref = lastopt
    else:
        last_lam, last_iy, last_c_ref = (
            DEFAULT_LASTOPT_LAM,
            DEFAULT_LASTOPT_IY,
            float("nan"),
        )
    distfree = None if args.no_legacy_markers else _load_marker(args.distfree_json)
    muos_best = (
        None
        if args.no_legacy_markers
        else (
            _load_marker(args.muos_best_json) if args.muos_best_json is not None else None
        )
    )
    if muos_best is None and not args.no_legacy_markers:
        muos_best = _load_marker(MUOS_JSON)
        if muos_best is not None:
            print(f"MUOS marker from {MUOS_JSON.name}", flush=True)

    chief = _load_cyg_mean_chief(args.chief_sat)
    a = float(chief.a)
    period = 2.0 * np.pi * np.sqrt(a**3 / MU_EARTH)
    names_for_window = [n.strip() for n in args.constellations]
    if args.n_orbits is None:
        from repeating_track import format_window, window_for_chief
        window = window_for_chief(chief, names_for_window)
        n_orbits = float(window.n_chief)
        print(format_window(window), flush=True)
    else:
        n_orbits = float(args.n_orbits)
    dex = float(args.delta_ex)
    dey = float(args.delta_ey)
    names = [n.strip() for n in args.constellations]
    cons_label = "+".join(names)
    gps_only = len(names) == 1 and names[0].upper() == "GPS"
    if args.marker_label:
        marker_label = args.marker_label
    elif gps_only:
        marker_label = r"lastopt distON $(\delta\lambda,\delta i_y)$"
    else:
        marker_label = r"GPS lastopt $(\delta\lambda,\delta i_y)$ reference"

    # Auto e-slice note for cross-Tx runs that reuse GPS lastopt / 2× eccentricity.
    e_note = args.e_note
    if e_note is None and not gps_only:
        if abs(dex) < 1e-18 and abs(dey) < 1e-18:
            e_note = "fixed δe = 0 (zero-e slice)"
        elif abs(dex - DEFAULT_DEX) < 1e-15 and abs(dey - DEFAULT_DEY) < 1e-15:
            e_note = "δe = GPS-lastopt eccentricity (cross-Tx comparison)"
        elif (
            abs(dex - 2.0 * DEFAULT_DEX) < 1e-15
            and abs(dey - 2.0 * DEFAULT_DEY) < 1e-15
        ):
            e_note = "δe = 2× GPS-lastopt eccentricity (cross-Tx comparison)"

    envelope = sampling_envelope_phys(
        a,
        r_max_km=float(args.r_max_km),
        chief=chief,
        method=DEFAULT_DISTANCE_METHOD,
        signed=True,
    )
    lam_lo, lam_hi = float(envelope[0, 0]), float(envelope[0, 1])
    iy_lo, iy_hi = float(envelope[3, 0]), float(envelope[3, 1])
    n = max(5, int(args.n_grid))
    lam_axis = np.linspace(lam_lo, lam_hi, n)
    iy_axis = np.linspace(iy_lo, iy_hi, n)

    constraints = DistanceConstraints(
        a_m=a,
        r_max_km=float(args.r_max_km),
        r_min_km=args.r_min_km,
        method=DEFAULT_DISTANCE_METHOD,
        chief=chief,
    )

    print(
        f"Chief: CYG{args.chief_sat:02d}\n"
        f"Constellations: {names}\n"
        f"Score: R ≥ {args.r_cut:g} (σ ≥ {args.sigma_min:.4f}), overlap α={args.overlap_alpha:g}, "
        f"inc≤{args.max_incidence_deg:g}°\n"
        f"Window: {n_orbits:.0f} chief orbits @ {SAMPLE_DT_S:.0f} s "
        f"(T≈{n_orbits * period / 86400:.4f} day)\n"
        f"Fixed δe = ({dex:.6g}, {dey:.6g})\n"
        f"Distance: ON ({DEFAULT_DISTANCE_METHOD}, "
        f"r_min={0.0 if args.r_min_km is None else args.r_min_km:g}, "
        f"r_max={args.r_max_km:g} km)\n"
        f"Grid: {n}×{n} over δλ∈[{lam_lo:.2f},{lam_hi:.2f}] km, "
        f"δi_y∈[{iy_lo:.2f},{iy_hi:.2f}] km",
        flush=True,
    )

    print("Building MultiConstellationScorer...", flush=True)
    t_cat0 = time.perf_counter()
    scorer = MultiConstellationScorer(
        chief,
        names,
        n_orbits=n_orbits,
        sigma_min=float(args.sigma_min),
        max_incidence_deg=float(args.max_incidence_deg),
        overlap_alpha=float(args.overlap_alpha),
    )
    print(f"  catalog ready in {time.perf_counter() - t_cat0:.1f} s", flush=True)

    C = np.full((n, n), np.nan, dtype=float)
    n_viable = np.full((n, n), -1, dtype=int)
    feasible = np.zeros((n, n), dtype=bool)

    print("Feasibility + scoring grid...", flush=True)
    t_grid0 = time.perf_counter()
    n_feas = 0
    for j, iy in enumerate(iy_axis):
        for i, lam in enumerate(lam_axis):
            x = np.array([lam, dex, dey, iy], dtype=float)
            if not constraints.is_feasible(x):
                continue
            feasible[j, i] = True
            n_feas += 1
            res = scorer.evaluate(x)
            C[j, i] = float(res.C_kappa)
            n_viable[j, i] = int(res.n_viable)
        if (j + 1) % max(1, n // 5) == 0 or j + 1 == n:
            print(
                f"  row {j + 1}/{n}: feasible so far {n_feas}  "
                f"({time.perf_counter() - t_grid0:.1f} s)",
                flush=True,
            )
    t_grid = time.perf_counter() - t_grid0

    n_grid = n * n
    feas_C = C[feasible]
    c_min = float(np.min(feas_C)) if feas_C.size else float("nan")
    c_max = float(np.max(feas_C)) if feas_C.size else float("nan")
    c_mean = float(np.mean(feas_C)) if feas_C.size else float("nan")

    # Nearest grid cell to lastopt (δλ, δi_y).
    i_near = int(np.argmin(np.abs(lam_axis - last_lam)))
    j_near = int(np.argmin(np.abs(iy_axis - last_iy)))
    c_near = float(C[j_near, i_near])
    feas_near = bool(feasible[j_near, i_near])
    # Exact lastopt point (may differ slightly from nearest cell).
    x_last = np.array([last_lam, dex, dey, last_iy], dtype=float)
    last_feasible = constraints.is_feasible(x_last)
    if last_feasible:
        c_last_exact = float(scorer.evaluate(x_last).C_kappa)
    else:
        c_last_exact = float("nan")

    FIG_DIR.mkdir(parents=True, exist_ok=True)
    stem = args.stem
    csv_path = FIG_DIR / f"{stem}.csv"
    png_path = FIG_DIR / f"{stem}.png"

    with csv_path.open("w", newline="") as f:
        w = csv.DictWriter(
            f,
            fieldnames=[
                "delta_lambda_km",
                "delta_iy_km",
                "delta_ex",
                "delta_ey",
                "feasible",
                "C_kappa",
                "n_viable",
            ],
        )
        w.writeheader()
        for j, iy in enumerate(iy_axis):
            for i, lam in enumerate(lam_axis):
                w.writerow(
                    {
                        "delta_lambda_km": lam,
                        "delta_iy_km": iy,
                        "delta_ex": dex,
                        "delta_ey": dey,
                        "feasible": int(feasible[j, i]),
                        "C_kappa": "" if not feasible[j, i] else f"{C[j, i]:.10g}",
                        "n_viable": "" if n_viable[j, i] < 0 else n_viable[j, i],
                    }
                )

    # pcolormesh needs cell edges; center grid on axis samples.
    dlam = (lam_axis[1] - lam_axis[0]) if n > 1 else 1.0
    diy = (iy_axis[1] - iy_axis[0]) if n > 1 else 1.0
    lam_edges = np.concatenate(
        [lam_axis - 0.5 * dlam, [lam_axis[-1] + 0.5 * dlam]]
    )
    iy_edges = np.concatenate(
        [iy_axis - 0.5 * diy, [iy_axis[-1] + 0.5 * diy]]
    )

    fig, ax = plt.subplots(figsize=(7.2, 6.0))
    # Light gray background for infeasible / unscored cells.
    ax.set_facecolor("0.88")
    cmap = plt.get_cmap("viridis").copy()
    cmap.set_bad(color="0.88")
    pcm = ax.pcolormesh(
        lam_edges,
        iy_edges,
        np.ma.masked_invalid(C),
        cmap=cmap,
        shading="flat",
        vmin=0.0,
        vmax=1.0,
    )
    cbar = fig.colorbar(pcm, ax=ax, pad=0.02)
    cbar.set_label(r"$C_\kappa$ ($\alpha=1$)")

    if args.designs_csv is not None and args.designs_csv.is_file():
        with args.designs_csv.open(newline="") as f:
            design_rows = list(csv.DictReader(f))
        c_keys = [k for k in design_rows[0] if k.startswith("C_k") and "GPS" not in k]
        c_col = c_keys[0] if c_keys else "C_kappa"
        dlam_pts = np.array([float(r["delta_lambda_km"]) for r in design_rows])
        diy_pts = np.array([float(r["delta_iy_km"]) for r in design_rows])
        dc = np.array(
            [
                float(r[c_col]) if str(r.get(c_col, "")).strip() else np.nan
                for r in design_rows
            ]
        )
        dc = np.nan_to_num(dc, nan=0.0)
        ax.scatter(
            dlam_pts,
            diy_pts,
            c=dc,
            cmap=cmap,
            vmin=0.0,
            vmax=1.0,
            s=28,
            edgecolors="0.05",
            linewidths=0.45,
            zorder=4,
            label="multi-start evaluations",
        )

    guide_styles = (
        dict(marker="x", c="white", s=70, linewidths=1.6),
        dict(marker="P", c="white", s=70, linewidths=1.2),
        dict(marker="D", facecolors="none", edgecolors="white", s=60, linewidths=1.3),
    )
    for gi, spec in enumerate(args.guide):
        parts = [p.strip() for p in spec.split(",")]
        if len(parts) < 3:
            raise SystemExit(f"--guide expects LAM,IY,LABEL, got {spec!r}")
        style = guide_styles[gi % len(guide_styles)]
        ax.scatter(
            [float(parts[0])],
            [float(parts[1])],
            zorder=6,
            label=",".join(parts[2:]),
            **style,
        )

    ax.scatter(
        [last_lam],
        [last_iy],
        s=110,
        marker="*",
        c="red",
        edgecolors="white",
        linewidths=0.6,
        zorder=5,
        label=marker_label
        + (
            (
                f"\n$C_\\kappa={last_c_ref:.3f}$"
                + (" (published GPS deputy)" if args.lastopt_json == LASTOPT_JSON else "")
            )
            if np.isfinite(last_c_ref)
            else ""
        ),
    )
    if distfree is not None and gps_only:
        df_lam, df_iy, df_c = distfree
        ax.scatter(
            [df_lam],
            [df_iy],
            s=70,
            marker="D",
            facecolors="none",
            edgecolors="cyan",
            linewidths=1.6,
            zorder=5,
            label=rf"distfree nc10 best"
            + (f" ($C={df_c:.3f}$)" if np.isfinite(df_c) else ""),
        )
    if muos_best is not None:
        m_lam, m_iy, m_c = muos_best
        ax.scatter(
            [m_lam],
            [m_iy],
            s=80,
            marker="s",
            facecolors="none",
            edgecolors="orange",
            linewidths=1.8,
            zorder=5,
            label=rf"MUOS distON best"
            + (f" ($C={m_c:.3f}$)" if np.isfinite(m_c) else ""),
        )
    if (
        args.designs_csv is None
        and args.solutions_json is not None
        and args.solutions_json.is_file()
    ):
        sols = json.loads(args.solutions_json.read_text())
        labeled = False
        for sol in sols:
            ax.scatter(
                [float(sol["delta_lambda_km"])],
                [float(sol["delta_iy_km"])],
                s=90,
                marker="o",
                facecolors="none",
                edgecolors="0.1",
                linewidths=1.3,
                zorder=6,
                label="multi-start optima" if not labeled else None,
            )
            labeled = True
            ax.annotate(
                str(sol.get("solution_rank", sol.get("start_idx", ""))),
                (float(sol["delta_lambda_km"]), float(sol["delta_iy_km"])),
                textcoords="offset points",
                xytext=(5, 4),
                fontsize=7,
                color="0.1",
            )
    if args.designs_csv is None:
        ax.scatter(
            [lam_axis[i_near]],
            [iy_axis[j_near]],
            s=40,
            marker="o",
            facecolors="none",
            edgecolors="0.15",
            linewidths=1.0,
            zorder=4,
            label=rf"nearest cell $C={c_near:.3f}$"
            if feas_near and np.isfinite(c_near)
            else "nearest cell (infeasible)",
        )

    ax.set_xlabel(r"$\delta\lambda$ [km]")
    ax.set_ylabel(r"$\delta i_y$ [km]")
    ax.set_xlim(lam_edges[0], lam_edges[-1])
    ax.set_ylim(iy_edges[0], iy_edges[-1])
    ax.set_aspect("equal", adjustable="box")
    ax.grid(True, alpha=0.25)
    ax.legend(loc="best", fontsize=8, framealpha=0.9)
    title_lines = [
        f"CYG{args.chief_sat:02d} · {cons_label} · R≥{args.r_cut:g}, "
        f"α={args.overlap_alpha:g}",
        f"{n_orbits:.0f} chief orbits @ {SAMPLE_DT_S:.0f} s · "
        f"fixed δe_x={dex:.6g}, δe_y={dey:.6g} · distance-feasible region",
    ]
    if e_note:
        title_lines.append(e_note)
    ax.set_title("\n".join(title_lines), fontsize=10)
    fig.tight_layout()
    fig.savefig(png_path, dpi=160)
    plt.close(fig)

    t_wall = time.perf_counter() - t_wall0
    print(
        f"\n=== Summary ===\n"
        f"grid: {n}×{n} = {n_grid}\n"
        f"feasible: {n_feas}/{n_grid} ({100.0 * n_feas / n_grid:.1f}%)\n"
        f"C on feasible: min={c_min:.4f}  max={c_max:.4f}  mean={c_mean:.4f}\n"
        f"lastopt (δλ,δi_y)=({last_lam:.4f},{last_iy:.4f}) km; "
        f"feasible={last_feasible}; C_exact={c_last_exact:.4f}\n"
        f"nearest cell (δλ,δi_y)=({lam_axis[i_near]:.4f},{iy_axis[j_near]:.4f}); "
        f"feasible={feas_near}; C={c_near:.4f}\n"
        f"grid wall: {t_grid:.1f} s; total wall: {t_wall:.1f} s\n"
        f"Saved: {csv_path}\n"
        f"Saved: {png_path}",
        flush=True,
    )


if __name__ == "__main__":
    main()
