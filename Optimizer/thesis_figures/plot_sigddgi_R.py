#!/usr/bin/env python3
"""Measured resolvable fraction against SigDDGI for one GPS example.

Each row of the GPS resolvability catalog is one specular. kappa in that
file is sigma = s / sqrt(delta_tau * h_e) at the quarter-chip bin, and R is
the fraction of the chief ambiguity pairs the deputy resolves there. The
curve is equation R(sigma) with one ring on each delay bin, M = 12.
No threshold is marked.
"""

from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

Q = 1
M_RINGS = 12
ROOT = Path(__file__).resolve().parents[2]
CATALOG = (
    ROOT
    / "Optimizer"
    / "Delay_Doppler"
    / "figures"
    / "ambiguity_resolvability_cyg02_gps.csv"
)
OUT = ROOT / "Documentation" / "Thesis" / "graphics" / "sigddgi_R.png"
# The expression has reached R = 0.99 by sigma = 1, so the axis stops
# where the rise and the scatter are still visible.
SIGMA_MAX = 1.2


def resolvable_fraction(sigma: np.ndarray, q: int = Q, n_rings: int = M_RINGS) -> np.ndarray:
    m = np.arange(1, n_rings + 1, dtype=float)
    s = np.atleast_1d(np.asarray(sigma, dtype=float))[:, None]
    inside = np.clip(1.0 - 1.0 / (8.0 * m * q * s**2), 0.0, None)
    weights = np.sqrt(m)
    return (weights * np.sqrt(inside)).sum(axis=1) / weights.sum()


def main() -> None:
    catalog = pd.read_csv(CATALOG)
    measured = catalog.loc[catalog["n_pairs"] > 0, ["kappa", "R"]].to_numpy(dtype=float)
    sigma_pts = measured[:, 0]
    fraction_pts = measured[:, 1]
    shown = sigma_pts <= SIGMA_MAX

    sigma = np.linspace(1e-6, SIGMA_MAX, 800)
    fraction = resolvable_fraction(sigma)

    fig, ax = plt.subplots(figsize=(6.4, 4.2))
    ax.scatter(
        sigma_pts[shown],
        fraction_pts[shown],
        s=14,
        c="#4C78A8",
        alpha=0.45,
        linewidths=0,
        zorder=2,
        label="GPS speculars",
    )
    ax.plot(sigma, fraction, color="0.1", lw=1.8, zorder=3, label=r"$R(\sigma)$")
    ax.set_xlim(0.0, SIGMA_MAX)
    ax.set_ylim(0.0, 1.02)
    ax.set_xlabel(r"SigDDGI, $\sigma$")
    ax.set_ylabel(r"Resolvable fraction, $R$")
    ax.grid(True, alpha=0.3)
    ax.legend(loc="lower right", fontsize=9, framealpha=0.9)
    fig.tight_layout()
    OUT.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT, dpi=170)
    plt.close(fig)

    resid = fraction_pts[shown] - resolvable_fraction(sigma_pts[shown])
    print(f"Saved {OUT}")
    print(
        f"shown {int(shown.sum())}/{len(shown)}  "
        f"R<1 on axis {(fraction_pts[shown] < 1).sum()}  "
        f"resid mean {resid.mean():+.4f} std {resid.std():.4f}"
    )


if __name__ == "__main__":
    main()
