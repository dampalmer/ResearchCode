#!/usr/bin/env python3
"""
Figures for one multi-start ROE screen.

Reads the bayes_opt_roe CSV (including the logged acquisition and EI) and writes:

  bo_convergence.png     best-so-far of every start; init vs improvement
  bo_ei_trace.png        EI of each improvement query on the best start
  bo_ei_slices.png       posterior mean and EI over (δλ, δi_y) just after
                         the initial design and just before the last
                         EI-chosen improvement
  bo_designs.png         every evaluation in the δλ–δi_y plane, colored by C
  bo_distance.png        cycle |Δr| of each evaluation against C

The two-dimensional slices are the expected-improvement function the
optimizer maximized. Eccentricity is held at the incumbent of that step.
Cells that violate the relative-distance constraint are left blank.
"""

from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
OPTIMIZER_DIR = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(OPTIMIZER_DIR))
sys.path.insert(0, str(Path(__file__).resolve().parent))

from bayes_opt_roe import (  # noqa: E402
    _from_unit,
    _to_unit,
    expected_improvement,
    fit_gp,
)
from cygnss_chief import _load_cyg_mean_chief  # noqa: E402
from roe_distance_bounds import (  # noqa: E402
    DEFAULT_DISTANCE_METHOD,
    DEFAULT_R_MAX_KM,
    DistanceConstraints,
    sampling_envelope_phys,
)

DIMS = ("delta_lambda_km", "delta_ex", "delta_ey", "delta_iy_km")
PALETTE = [
    "#1f77b4", "#ff7f0e", "#2ca02c", "#d62728",
    "#9467bd", "#8c564b", "#e377c2", "#7f7f7f",
]


def _load(path: Path) -> list[dict]:
    with path.open(newline="") as f:
        rows = list(csv.DictReader(f))
    if not rows:
        raise SystemExit(f"Empty CSV: {path}")
    return rows


def _f(row: dict, key: str) -> float:
    raw = row.get(key, "")
    if raw is None or str(raw).strip() == "":
        return float("nan")
    return float(raw)


def _x(row: dict) -> np.ndarray:
    return np.array([_f(row, k) for k in DIMS], dtype=float)


def _starts(rows: list[dict]) -> list[int]:
    return sorted({int(r["start_idx"]) for r in rows})


def _c_key(rows: list[dict]) -> str:
    for k in rows[0]:
        if (k.startswith("C_k") or k.startswith("C_r")) and "GPS" not in k and k != "C_kappa":
            return k
    if "C_kappa" in rows[0]:
        return "C_kappa"
    raise SystemExit("No compliance column in the CSV")


def _slice_fields(
    rows: list[dict],
    envelope: np.ndarray,
    constraints: DistanceConstraints,
    *,
    ex: float,
    ey: float,
    y_best: float,
    xi: float,
    n: int,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Posterior mean and EI on a δλ–δi_y grid at fixed eccentricity."""
    X = np.vstack([_x(r) for r in rows])
    y = np.array([_f(r, _c_key(rows)) for r in rows], dtype=float)
    y = np.nan_to_num(y, nan=0.0)
    print(f"  fitting GP on {len(rows)} designs...", flush=True)
    gp = fit_gp(_to_unit(X, envelope), y)
    lam = np.linspace(envelope[0, 0], envelope[0, 1], n)
    iy = np.linspace(envelope[3, 0], envelope[3, 1], n)
    LL, II = np.meshgrid(lam, iy, indexing="xy")
    pts = np.column_stack(
        [
            LL.ravel(),
            np.full(LL.size, ex),
            np.full(LL.size, ey),
            II.ravel(),
        ]
    )
    print(f"  feasibility mask on {pts.shape[0]} cells...", flush=True)
    feas = np.array([constraints.is_feasible(p) for p in pts])
    print(f"  feasible {int(feas.sum())}/{pts.shape[0]}; predicting...", flush=True)
    mu = np.full(pts.shape[0], np.nan)
    ei = np.full(pts.shape[0], np.nan)
    if np.any(feas):
        mu_f, var_f = gp.predict(_to_unit(pts[feas], envelope))
        mu[feas] = mu_f
        ei[feas] = expected_improvement(mu_f, var_f, y_best, xi=xi)
    return lam, iy, mu.reshape(LL.shape), ei.reshape(LL.shape), feas.reshape(LL.shape)


def _incumbent(rows: list[dict], c_key: str) -> dict:
    finite = [r for r in rows if np.isfinite(_f(r, c_key))]
    return max(finite, key=lambda r: _f(r, c_key))


def _panel(ax, lam, iy, field, title, label, vmin, vmax, cmap):
    dlam = lam[1] - lam[0]
    diy = iy[1] - iy[0]
    lam_e = np.concatenate([lam - 0.5 * dlam, [lam[-1] + 0.5 * dlam]])
    iy_e = np.concatenate([iy - 0.5 * diy, [iy[-1] + 0.5 * diy]])
    ax.set_facecolor("0.88")
    cm = plt.get_cmap(cmap).copy()
    cm.set_bad("0.88")
    pcm = ax.pcolormesh(
        lam_e, iy_e, np.ma.masked_invalid(field),
        cmap=cm, shading="flat", vmin=vmin, vmax=vmax,
    )
    ax.set_xlabel(r"$\delta\lambda$ [km]")
    ax.set_ylabel(r"$\delta i_y$ [km]")
    ax.set_title(title, fontsize=10)
    ax.set_aspect("equal", adjustable="box")
    ax.grid(True, alpha=0.25)
    return pcm


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--csv", type=Path, required=True)
    p.add_argument("--out-dir", type=Path, required=True)
    p.add_argument("--chief-sat", type=int, default=2)
    p.add_argument("--fleet", type=str, default="GPS")
    p.add_argument("--r-max-km", type=float, default=DEFAULT_R_MAX_KM)
    p.add_argument("--r-min-km", type=float, default=None)
    p.add_argument("--xi", type=float, default=0.0)
    p.add_argument("--n-grid", type=int, default=81)
    p.add_argument(
        "--floor-c-scale",
        action="store_true",
        help=(
            "Color compliance from the minimum value on the slice, "
            "truncated to one decimal, up to 1."
        ),
    )
    args = p.parse_args()

    rows = _load(args.csv)
    c_key = _c_key(rows)
    starts = _starts(rows)
    by_start = {si: [r for r in rows if int(r["start_idx"]) == si] for si in starts}
    best_si = max(starts, key=lambda si: max(_f(r, c_key) for r in by_start[si]))
    best_rows = by_start[best_si]
    best_seed = int(best_rows[0]["start_seed"])

    chief = _load_cyg_mean_chief(args.chief_sat)
    envelope = sampling_envelope_phys(
        float(chief.a),
        r_max_km=float(args.r_max_km),
        chief=chief,
        method=DEFAULT_DISTANCE_METHOD,
        signed=True,
    )
    constraints = DistanceConstraints(
        a_m=float(chief.a),
        r_max_km=float(args.r_max_km),
        r_min_km=args.r_min_km,
        method=DEFAULT_DISTANCE_METHOD,
        chief=chief,
    )
    out = args.out_dir
    out.mkdir(parents=True, exist_ok=True)

    # --- convergence of every start ---
    fig, ax = plt.subplots(figsize=(8.2, 4.6))
    n_init = sum(1 for r in best_rows if r.get("phase") == "init")
    ax.axvspan(-0.5, n_init - 0.5, color="0.85", zorder=0, label="initial design")
    for si in starts:
        group = by_start[si]
        c = np.nan_to_num(np.array([_f(r, c_key) for r in group]), nan=0.0)
        best = np.maximum.accumulate(c)
        kw = dict(lw=2.2 if si == best_si else 1.1, alpha=1.0 if si == best_si else 0.75)
        ax.plot(
            np.arange(c.size),
            best,
            color=PALETTE[si % len(PALETTE)],
            label=f"start {si} (seed {int(group[0]['start_seed'])})",
            **kw,
        )
    ax.axvline(n_init - 0.5, color="0.35", ls="--", lw=1.0)
    ax.set_xlabel("Evaluation index within the start")
    ax.set_ylabel("Best compliance so far")
    ax.set_ylim(0.0, 1.0)
    ax.grid(True, alpha=0.3)
    ax.legend(loc="lower right", fontsize=7, ncol=2)
    ax.set_title(
        f"CYG{args.chief_sat:02d} · {args.fleet} · multi-start best-so-far\n"
        f"{n_init} initial designs, then improvement steps"
    )
    fig.tight_layout()
    fig.savefig(out / "bo_convergence.png", dpi=160)
    plt.close(fig)

    # --- EI trace on the best start ---
    fig, axes = plt.subplots(2, 1, figsize=(8.2, 6.4), sharex=True)
    c = np.nan_to_num(np.array([_f(r, c_key) for r in best_rows]), nan=0.0)
    axes[0].axvspan(-0.5, n_init - 0.5, color="0.85", zorder=0)
    axes[0].plot(c, "o", ms=4.5, color="0.35", label="evaluated C")
    axes[0].plot(np.maximum.accumulate(c), "-", lw=2.0, color="tab:red", label="best so far")
    axes[0].axvline(n_init - 0.5, color="0.35", ls="--", lw=1.0)
    axes[0].set_ylabel("Compliance C")
    axes[0].set_ylim(0.0, 1.0)
    axes[0].grid(True, alpha=0.3)
    axes[0].legend(loc="lower right", fontsize=8)
    axes[0].set_title(
        f"Best start {best_si} (seed {best_seed}): "
        "initial design, then expected improvement"
    )

    bo = [(i, r) for i, r in enumerate(best_rows) if r.get("phase") == "bo"]
    ei_style = {
        "ei": ("tab:blue", "o", "EI maximizer"),
        "explore": ("tab:orange", "s", "random explore"),
        "explore-fallback": ("tab:red", "D", "EI infeasible, random fallback"),
    }
    seen = set()
    for i, r in bo:
        acq = r.get("acq") or "ei"
        color, marker, label = ei_style.get(acq, ("0.3", "o", acq))
        axes[1].scatter(
            [i],
            [_f(r, "ei")],
            c=color,
            marker=marker,
            s=36,
            zorder=3,
            label=label if acq not in seen else None,
        )
        seen.add(acq)
    axes[1].axvline(n_init - 0.5, color="0.35", ls="--", lw=1.0)
    axes[1].set_xlabel("Evaluation index")
    axes[1].set_ylabel("EI at the chosen design")
    axes[1].grid(True, alpha=0.3)
    axes[1].legend(loc="upper right", fontsize=8)
    fig.tight_layout()
    fig.savefig(out / "bo_ei_trace.png", dpi=160)
    plt.close(fig)

    # --- all designs in the plane ---
    fig, ax = plt.subplots(figsize=(7.2, 6.0))
    Xall = np.vstack([_x(r) for r in rows])
    Call = np.nan_to_num(np.array([_f(r, c_key) for r in rows]), nan=0.0)
    sc = ax.scatter(
        Xall[:, 0], Xall[:, 3], c=Call, cmap="viridis",
        vmin=0.0, vmax=1.0, s=28, edgecolors="0.2", linewidths=0.3,
    )
    fig.colorbar(sc, ax=ax, pad=0.02, label="C")
    glob = max(rows, key=lambda r: _f(r, c_key))
    ax.scatter(
        [float(glob["delta_lambda_km"])],
        [float(glob["delta_iy_km"])],
        marker="*", s=160, c="red", edgecolors="white", linewidths=0.5,
        zorder=5, label=f"best C={_f(glob, c_key):.3f}",
    )
    ax.set_xlabel(r"$\delta\lambda$ [km]")
    ax.set_ylabel(r"$\delta i_y$ [km]")
    ax.set_aspect("equal", adjustable="box")
    ax.grid(True, alpha=0.3)
    ax.legend(loc="best", fontsize=8)
    fig.tight_layout()
    fig.savefig(out / "bo_designs.png", dpi=160)
    plt.close(fig)

    # --- distance vs compliance ---
    fig, ax = plt.subplots(figsize=(7.4, 4.8))
    print("Distance of evaluated designs...", flush=True)
    for si in starts:
        group = by_start[si]
        d_hi = []
        cc = []
        for r in group:
            _lo, hi = constraints.distance_range_km(_x(r))
            d_hi.append(hi)
            cc.append(_f(r, c_key))
        ax.scatter(
            d_hi, cc, s=22, alpha=0.8,
            color=PALETTE[si % len(PALETTE)],
            label=f"start {si}",
        )
    ax.axvline(float(args.r_max_km), color="0.2", ls="--", lw=1.0, label=rf"$d_{{\mathrm{{hi}}}}$ = {args.r_max_km:g} km")
    ax.set_xlabel(r"Maximum relative distance over one cycle [km]")
    ax.set_ylabel("Compliance C")
    ax.set_ylim(0.0, 1.0)
    ax.grid(True, alpha=0.3)
    ax.legend(loc="best", fontsize=7, ncol=2)
    ax.set_title("Compliance against the relative-distance cap")
    fig.tight_layout()
    fig.savefig(out / "bo_distance.png", dpi=160)
    plt.close(fig)

    # --- EI function slices ---
    init_rows = [r for r in best_rows if r.get("phase") == "init"]
    ei_steps = [i for i, r in enumerate(best_rows) if r.get("acq") == "ei"]
    if not ei_steps:
        ei_steps = [i for i, r in enumerate(best_rows) if r.get("phase") == "bo"]
    late_i = ei_steps[-1]
    late_train = best_rows[:late_i]
    snapshots = [
        ("After the initial design", init_rows, best_rows[n_init]),
        ("Before the last EI improvement", late_train, best_rows[late_i]),
    ]
    fields = []
    for title, train, nxt in snapshots:
        inc = _incumbent(train, c_key)
        y_best = _f(inc, c_key)
        lam, iy, mu, ei, _feas = _slice_fields(
            train,
            envelope,
            constraints,
            ex=float(inc["delta_ex"]),
            ey=float(inc["delta_ey"]),
            y_best=y_best,
            xi=float(args.xi),
            n=int(args.n_grid),
        )
        fields.append((title, inc, nxt, lam, iy, mu, ei, y_best))

    ei_vmax = max(float(np.nanmax(f[6])) for f in fields)
    ei_vmax = max(ei_vmax, 1e-6)
    c_vmin = 0.0
    if args.floor_c_scale:
        mu_min = min(float(np.nanmin(f[5])) for f in fields)
        c_vmin = min(np.floor(mu_min * 10.0) / 10.0, 0.9)
        print(f"GP mean color scale {c_vmin:.1f} to 1 (slice min {mu_min:.4f})", flush=True)

    fig = plt.figure(figsize=(12.4, 10.2))
    gs = fig.add_gridspec(
        2, 3, width_ratios=[1.0, 1.0, 0.045], wspace=0.32, hspace=0.42,
    )
    ax_mu = [fig.add_subplot(gs[0, c]) for c in range(2)]
    ax_ei = [fig.add_subplot(gs[1, c]) for c in range(2)]
    cax_mu = fig.add_subplot(gs[0, 2])
    cax_ei = fig.add_subplot(gs[1, 2])
    pcm_mu = pcm_ei = None
    for col, (title, inc, nxt, lam, iy, mu, ei, y_best) in enumerate(fields):
        pcm_mu = _panel(
            ax_mu[col], lam, iy, mu,
            f"{title}\nGP mean of C, incumbent {y_best:.3f}",
            "mean", c_vmin, 1.0, "viridis",
        )
        pcm_ei = _panel(
            ax_ei[col], lam, iy, ei,
            "expected improvement",
            "EI", 0.0, ei_vmax, "magma",
        )
        for ax in (ax_mu[col], ax_ei[col]):
            ax.scatter(
                [float(inc["delta_lambda_km"])],
                [float(inc["delta_iy_km"])],
                marker="*", s=120, c="red", edgecolors="white",
                linewidths=0.5, zorder=5, label="incumbent",
            )
            ax.scatter(
                [float(nxt["delta_lambda_km"])],
                [float(nxt["delta_iy_km"])],
                marker="o", s=70, facecolors="none", edgecolors="cyan",
                linewidths=1.6, zorder=5,
                label=f"next ({nxt.get('acq', 'bo')})",
            )
            ax.legend(loc="upper right", fontsize=7, framealpha=0.92)
        ax_ei[col].set_xlabel(
            ax_ei[col].get_xlabel()
            + "\n"
            + rf"$\delta e_x={float(inc['delta_ex']):.5f},\;"
            + rf"\delta e_y={float(inc['delta_ey']):.5f}$"
        )
    fig.colorbar(pcm_mu, cax=cax_mu, label="GP mean of C")
    fig.colorbar(pcm_ei, cax=cax_ei, label="EI")
    fig.suptitle(
        f"CYG{args.chief_sat:02d} · {args.fleet} · start {best_si} (seed {best_seed})\n"
        r"Slice at the incumbent eccentricity. Blank cells exceed the "
        "relative-distance limit.",
        fontsize=12,
    )
    fig.savefig(out / "bo_ei_slices.png", dpi=160, bbox_inches="tight")
    plt.close(fig)

    print(f"Best start {best_si} seed {best_seed} C={_f(glob, c_key):.4f}")
    print(f"Saved under {out}")


if __name__ == "__main__":
    main()
