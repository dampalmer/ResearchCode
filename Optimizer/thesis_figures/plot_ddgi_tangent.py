#!/usr/bin/env python3
"""Tangent-plane delay--Doppler schematic for the SigDDGI derivation.

Draws the quadratic excess-path model with a nonzero cross-curvature, so the
iso-delay ellipses are rotated relative to (eta along g-hat, y along e-hat).
Iso-Doppler lines stay at constant eta. Lengths are in units of
L_e = sqrt(delta_tau / h_e). The picture is the model in eq:ddgi-quad, not
one measured pass.
"""

from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import FancyArrowPatch

# Drawn ellipses are every second delay bin, k = 2, 4, ..., 12, in units
# where one delay bin is δ_τ = 1. The resolvable fraction counts every bin.
Q = 2
M_RINGS = 6
TAUS = tuple(m * Q for m in range(1, M_RINGS + 1))
CHORD_M = 4
CHORD_TAU = CHORD_M * Q
# h_e = 1 in units where the surface length is L_e and delta_tau = 1.
# h_ge != 0 rotates the iso-delay ellipse off (g-hat, e-hat).
H_E = 1.0
H_G = 2.4
H_GE = 0.85
ETA_FRAC = 0.45
DET_H = H_G * H_E - H_GE**2


def e_intercept(tau: float) -> float:
    """Positive intercept of the excess-path ring on the e-hat axis."""
    return float(np.sqrt(2.0 * tau / H_E))


def eta_max_of(tau: float) -> float:
    return float(np.sqrt(2.0 * H_E * tau / DET_H))


def chord_ends(tau: float, eta: float) -> tuple[float, float, float]:
    """Center and the two y coordinates where an iso-Doppler line meets the ring."""
    half = np.sqrt(2.0 * H_E * tau - DET_H * eta**2) / H_E
    center = -H_GE * eta / H_E
    return float(center), float(center - half), float(center + half)


def excess(y: np.ndarray, eta: np.ndarray) -> np.ndarray:
    return 0.5 * (H_G * eta**2 + 2.0 * H_GE * eta * y + H_E * y**2)


def main() -> None:
    eta_max = eta_max_of(CHORD_TAU)
    eta = ETA_FRAC * eta_max
    y_center, y_left, y_right = chord_ends(CHORD_TAU, eta)
    y_touch = -H_GE * eta_max / H_E

    y_grid = np.linspace(-8.2, 8.2, 900)
    eta_grid = np.linspace(-5.6, 5.6, 700)
    yy, ee = np.meshgrid(y_grid, eta_grid)
    field = excess(yy, ee)

    fig, ax = plt.subplots(figsize=(7.8, 6.5))
    for tau in TAUS:
        kw = dict(colors="#b3392c", linewidths=1.15, zorder=2)
        if tau == CHORD_TAU:
            kw = dict(colors="#8e1e16", linewidths=2.0, zorder=3)
        ax.contour(yy, ee, field, levels=[tau], **kw)

    # Iso-Doppler lines are constant eta, whatever the ellipse orientation.
    y_far = 6.6
    eta_far = eta_max_of(TAUS[-1]) + 0.15
    for et in np.linspace(-eta_far, eta_far, 9):
        ax.plot([-y_far, y_far], [et, et], color="#2c5aa0", lw=0.55, alpha=0.28, zorder=1)
    ax.plot([-y_far, y_far], [0.0, 0.0], color="#2c5aa0", lw=1.0, alpha=0.9, zorder=1)
    ax.plot([-y_far, y_far], [eta, eta], color="#1d4e89", lw=1.35, zorder=3)
    ax.plot(
        [y_touch - 1.15, y_touch + 1.15],
        [eta_max, eta_max],
        color="#1d4e89",
        lw=1.15,
        ls=(0, (2.2, 1.6)),
        zorder=3,
    )

    ax.plot([y_left, y_right], [eta, eta], color="#111111", lw=2.6, zorder=4, solid_capstyle="butt")
    ax.scatter([y_left, y_right], [eta, eta], s=42, c="#111111", zorder=5)
    ax.scatter([y_touch], [eta_max], s=28, c="#1d4e89", zorder=5)
    ax.scatter(
        [0.0],
        [0.0],
        marker="*",
        s=160,
        c="#b3392c",
        zorder=6,
        linewidths=0.4,
        edgecolors="k",
    )

    arrow_kw = dict(arrowstyle="-|>", mutation_scale=12, lw=1.3, color="#111111", zorder=4)
    ax.add_patch(FancyArrowPatch((0.2, 0.0), (y_far - 0.15, 0.0), **arrow_kw))
    ax.add_patch(FancyArrowPatch((0.0, 0.16), (0.0, eta_far + 0.35), **arrow_kw))

    # Along e-hat the cross term vanishes. The mark is one delay bin,
    # measured from the first drawn ellipse (bin 2) to the next bin.
    y_in = e_intercept(Q)
    y_half = e_intercept(Q + 1)
    tick = 0.16
    for y_tick in (y_in, y_half):
        ax.plot([y_tick, y_tick], [-tick, tick], color="#8e1e16", lw=0.9, zorder=5)
    ax.annotate(
        "",
        xy=(y_half, 0.28),
        xytext=(y_in, 0.28),
        arrowprops=dict(arrowstyle="<->", color="#8e1e16", lw=1.05),
        zorder=5,
    )
    ax.annotate(
        "",
        xy=(1.0, 0.40),
        xytext=(0.10, 0.40),
        arrowprops=dict(arrowstyle="<->", color="#333333", lw=0.9),
        zorder=4,
    )

    ax.text(-0.16, -0.32, r"$\mathbf{x}_s$", fontsize=12, ha="right", va="top")
    ax.text(y_far - 0.05, -0.22, r"$\hat{\mathbf{e}},\; y$", fontsize=13, ha="left", va="top")
    ax.text(0.14, eta_far + 0.42, r"$\hat{\mathbf{g}},\;\chi$", fontsize=13, ha="left", va="bottom")
    ax.text(0.55, 0.46, r"$L_e$", fontsize=11, ha="center", va="bottom", color="#333333")
    ax.text(0.5 * (y_in + y_half), 0.34, r"$\delta_\tau$", fontsize=11, ha="center", va="bottom", color="#8e1e16")
    ax.text(-1.7, -1.25, r"$\otimes\,\hat{\mathbf{n}}$", fontsize=12, ha="center", va="center")

    # Long-axis direction, upper left, where equal path steps are farthest apart.
    # Labels sit just outside each ring and run along it.
    axis = np.array([-2.119, 1.0])
    axis = axis / np.linalg.norm(axis)
    tangent = np.array([-axis[1], axis[0]])
    rotation = float(np.degrees(np.arctan2(tangent[1], tangent[0])))
    if rotation > 90.0:
        rotation -= 180.0
    elif rotation < -90.0:
        rotation += 180.0
    quad = H_G * axis[1] ** 2 + 2.0 * H_GE * axis[0] * axis[1] + H_E * axis[0] ** 2
    for tau in TAUS:
        name = rf"$k={int(tau)}$"
        scale = float(np.sqrt(2.0 * tau / quad))
        point = scale * axis + 0.28 * axis
        ax.text(
            point[0],
            point[1],
            name,
            fontsize=8,
            color="#8e1e16",
            ha="center",
            va="center",
            rotation=rotation,
            rotation_mode="anchor",
        )
    ax.text(y_left + 1.35, eta - 0.22, r"$w$", fontsize=13, ha="center", va="top")
    ax.text(
        y_center,
        eta + 0.28,
        "ambiguous pair",
        fontsize=9,
        ha="center",
        va="bottom",
    )

    dim_y = y_right + 0.7
    ax.plot([dim_y, dim_y + 0.16], [0.0, 0.0], color="#1d4e89", lw=0.7)
    ax.plot([dim_y, dim_y + 0.16], [eta, eta], color="#1d4e89", lw=0.7)
    ax.annotate(
        "",
        xy=(dim_y, eta),
        xytext=(dim_y, 0.0),
        arrowprops=dict(arrowstyle="<->", color="#1d4e89", lw=1.0),
    )
    ax.text(dim_y + 0.26, 0.5 * eta, r"$\chi$", fontsize=13, color="#1d4e89", ha="left", va="center")
    ax.text(y_touch + 0.16, eta_max + 0.12, r"$\chi_{\max}$", fontsize=12, color="#1d4e89", ha="left", va="bottom")
    ax.text(-6.55, 3.55, "iso-Doppler", fontsize=9, color="#1d4e89", ha="left", va="bottom")
    ax.text(3.15, -2.55, "iso-delay", fontsize=9, color="#8e1e16", ha="left", va="center")

    ax.set_aspect("equal", adjustable="box")
    ax.set_xlim(-7.3, 7.5)
    ax.set_ylim(-4.6, 5.0)
    ax.set_xticks([])
    ax.set_yticks([])
    for spine in ax.spines.values():
        spine.set_color("0.75")
    ax.set_xlabel(r"surface distance along $\hat{\mathbf{e}}$, in units of $L_e$")
    ax.set_ylabel(r"surface distance along $\hat{\mathbf{g}}$, in units of $L_e$")
    fig.tight_layout()

    out = Path(__file__).resolve().parents[2] / "outputs" / "ddgi_tangent_map.png"
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=170)
    print(
        f"det H={DET_H:.3f}  chord y=({y_left:.2f}, {y_right:.2f})  "
        f"touch=({y_touch:.2f}, {eta_max:.2f})"
    )
    print(out)


if __name__ == "__main__":
    main()
