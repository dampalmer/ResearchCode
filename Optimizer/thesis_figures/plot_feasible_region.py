#!/usr/bin/env python3
"""
Thesis figure: pairwise feasible-region cross sections of the free ROEs.

Pairwise feasibility maps for J2-invariant ROEs with non-plotted elements fixed.

For the free ROEs
    x = (delta_lambda [km], delta_e_x [-], delta_e_y [-], delta_i_y [km]),
this script evaluates the joint distance-feasible region for each unique 2D
pairwise slice while fixing the other two coordinates to zero.

No Bayesian optimization or angle/compliance scoring is used here. Each grid
cell is simply classified as feasible/infeasible under the joint |Delta r|
constraint over one relative cycle.

Example::

    python plot_feasible_region.py --n-steps 81
"""

from __future__ import annotations

import argparse
import csv
import sys
import time
from pathlib import Path

import matplotlib.colors as mcolors
import matplotlib.pyplot as plt
import numpy as np

OPTIMIZER_DIR = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(OPTIMIZER_DIR))
sys.path.insert(0, str(OPTIMIZER_DIR / "formation_optimization"))

from cygnss_chief import _load_cyg02_mean_chief  # noqa: E402
from roe_distance_bounds import (  # noqa: E402
    DEFAULT_DISTANCE_METHOD,
    DEFAULT_R_MAX_KM,
    DEFAULT_R_MIN_KM,
    DistanceConstraints,
    sampling_envelope_phys,
)

FIG_DIR = Path(__file__).resolve().parent / "figures"
DIM_NAMES = ("delta_lambda_km", "delta_ex", "delta_ey", "delta_iy_km")
DIM_LABELS = (
    r"$\delta\lambda$ [km]",
    r"$\delta e_x$ [-]",
    r"$\delta e_y$ [-]",
    r"$\delta i_y$ [km]",
)
PAIR_ORDER = ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3))


def _edges(x: np.ndarray) -> np.ndarray:
    if x.size == 1:
        return np.array([x[0] - 0.5, x[0] + 0.5], dtype=float)
    dx = np.diff(x)
    return np.concatenate(
        [[x[0] - 0.5 * dx[0]], 0.5 * (x[:-1] + x[1:]), [x[-1] + 0.5 * dx[-1]]]
    )


def _pair_grid(
    constraints: DistanceConstraints,
    envelope_phys: np.ndarray,
    i: int,
    j: int,
    n_steps: int,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, float]:
    xi = np.linspace(envelope_phys[i, 0], envelope_phys[i, 1], n_steps)
    xj = np.linspace(envelope_phys[j, 0], envelope_phys[j, 1], n_steps)
    feasible = np.zeros((xj.size, xi.size), dtype=bool)

    t0 = time.perf_counter()
    total = int(xi.size * xj.size)
    done = 0
    for row, vj in enumerate(xj):
        for col, vi in enumerate(xi):
            x = np.zeros(4, dtype=float)
            x[i] = float(vi)
            x[j] = float(vj)
            feasible[row, col] = constraints.is_feasible(x)
            done += 1
        if (row + 1) % max(1, xj.size // 4) == 0 or row + 1 == xj.size:
            elapsed = time.perf_counter() - t0
            print(
                f"  {DIM_NAMES[i]} vs {DIM_NAMES[j]}: row {row + 1}/{xj.size} "
                f"({100.0 * done / total:.0f}%, {elapsed:.1f} s)",
                flush=True,
            )
    return xi, xj, feasible, time.perf_counter() - t0


def _plot_pair(
    ax: plt.Axes,
    xi: np.ndarray,
    xj: np.ndarray,
    feasible: np.ndarray,
    i: int,
    j: int,
) -> None:
    cmap = mcolors.ListedColormap(["#d9d9d9", "#1a6b3c"])
    norm = mcolors.BoundaryNorm([-0.5, 0.5, 1.5], cmap.N)
    pcm = ax.pcolormesh(
        _edges(xi),
        _edges(xj),
        feasible.astype(float),
        shading="flat",
        cmap=cmap,
        norm=norm,
    )
    frac = float(np.mean(feasible))
    ax.set_xlabel(DIM_LABELS[i])
    ax.set_ylabel(DIM_LABELS[j])
    ax.set_title(
        f"{DIM_NAMES[i]} vs {DIM_NAMES[j]}\nfeasible = {100.0 * frac:.1f}% of grid",
        fontsize=10,
    )
    if xi[0] < -1e-12 or xi[-1] > 1e-12:
        ax.axvline(0.0, color="0.35", lw=0.6, zorder=2)
    if xj[0] < -1e-12 or xj[-1] > 1e-12:
        ax.axhline(0.0, color="0.35", lw=0.6, zorder=2)
    ax.set_xlim(float(xi[0]), float(xi[-1]))
    ax.set_ylim(float(xj[0]), float(xj[-1]))
    ax.set_aspect("auto")
    cb = ax.figure.colorbar(pcm, ax=ax, ticks=[0.25, 0.75], pad=0.02, fraction=0.046)
    cb.ax.set_yticklabels(["infeasible", "feasible"])


def _parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--n-steps", type=int, default=81)
    p.add_argument(
        "--method",
        choices=("linear", "propagated_rtn", "propagated_eci"),
        default=DEFAULT_DISTANCE_METHOD,
    )
    p.add_argument(
        "--r-max-km",
        type=float,
        default=DEFAULT_R_MAX_KM,
        help="Maximum |Delta r| over one relative cycle [km].",
    )
    p.add_argument(
        "--r-min-km",
        type=float,
        default=None,
        help="Optional minimum |Delta r| over one relative cycle [km].",
    )
    p.add_argument(
        "--positive",
        action="store_true",
        help="Diagnostic: restrict each axis to [0, max] instead of the "
        "default signed envelope [-max, +max].",
    )
    p.add_argument("--slug", default="", help="Output filename suffix.")
    return p.parse_args(argv)


def main(argv: list[str] | None = None) -> None:
    args = _parse_args(argv)
    chief = _load_cyg02_mean_chief()
    a = float(chief.a)
    r_min = args.r_min_km if args.r_min_km is not None else DEFAULT_R_MIN_KM
    constraints = DistanceConstraints(
        a_m=a,
        r_max_km=float(args.r_max_km),
        r_min_km=r_min,
        method=args.method,
        chief=chief,
    )
    envelope_phys = sampling_envelope_phys(
        a,
        r_max_km=constraints.r_max_km,
        chief=chief,
        method=args.method,
        signed=not args.positive,
    )

    slug = args.slug or ("positive" if args.positive else "signed")
    print(
        f"Pairwise feasibility maps: grid={args.n_steps}x{args.n_steps}, "
        f"method={args.method}, signed={not args.positive}",
        flush=True,
    )
    for k, name in enumerate(DIM_NAMES):
        lo, hi = envelope_phys[k]
        print(f"  {name}: [{lo:.6g}, {hi:.6g}]", flush=True)

    results: list[tuple[int, int, np.ndarray, np.ndarray, np.ndarray, float]] = []
    for i, j in PAIR_ORDER:
        print(f"Evaluating {DIM_NAMES[i]} vs {DIM_NAMES[j]}...", flush=True)
        xi, xj, feasible, elapsed = _pair_grid(
            constraints, envelope_phys, i, j, args.n_steps
        )
        results.append((i, j, xi, xj, feasible, elapsed))
        print(
            f"  {DIM_NAMES[i]} vs {DIM_NAMES[j]}: "
            f"{100.0 * np.mean(feasible):.1f}% feasible, {elapsed:.1f} s",
            flush=True,
        )

    fig, axes = plt.subplots(2, 3, figsize=(16, 10), squeeze=False)
    for ax, (i, j, xi, xj, feasible, _) in zip(axes.ravel(), results):
        _plot_pair(ax, xi, xj, feasible, i, j)
    if args.r_min_km is None:
        bound = rf"$|\Delta r| \leq {args.r_max_km:g}$ km"
    else:
        bound = rf"${args.r_min_km:g} \leq |\Delta r| \leq {args.r_max_km:g}$ km"
    fig.suptitle(
        rf"Pairwise feasibility slices ($\delta a=\delta i_x=0$; non-plotted ROEs fixed at 0)"
        "\n"
        rf"Joint distance constraint: {args.method}, {bound}",
        fontsize=13,
    )
    fig.tight_layout(rect=(0, 0, 1, 0.95))

    FIG_DIR.mkdir(parents=True, exist_ok=True)
    base = FIG_DIR / f"pairwise_feasible_{slug}_{args.method}"
    fig_path = base.with_suffix(".png")
    csv_path = base.with_suffix(".csv")
    fig.savefig(fig_path, dpi=160, bbox_inches="tight")
    plt.close(fig)

    with csv_path.open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(
            [
                "x_dim",
                "y_dim",
                "x_value",
                "y_value",
                "feasible",
                "method",
                "signed",
                "r_min_km",
                "r_max_km",
            ]
        )
        for i, j, xi, xj, feasible, _ in results:
            for row, yv in enumerate(xj):
                for col, xv in enumerate(xi):
                    w.writerow(
                        [
                            DIM_NAMES[i],
                            DIM_NAMES[j],
                            f"{xv:.9g}",
                            f"{yv:.9g}",
                            int(feasible[row, col]),
                            args.method,
                            int(not args.positive),
                            "" if r_min is None else f"{float(r_min):.9g}",
                            f"{float(args.r_max_km):.9g}",
                        ]
                    )

    print(f"Saved: {fig_path}", flush=True)
    print(f"Saved: {csv_path}", flush=True)


if __name__ == "__main__":
    main()
