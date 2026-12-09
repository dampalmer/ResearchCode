#!/usr/bin/env python3
"""Tangent-plane delay--Doppler map of the contour-model error.

Uses the same six CYG01 GPS specular points as the contour breakdown.
The two panels are the lowest and highest incidence of that set. Solid
curves are the bistatic path and Doppler on the GRS80 ellipsoid. Dashed
curves are the quadratic excess path and the linear Doppler fit at the
specular point, the local model behind R(sigma). The window is the 80 km
distance used in that breakdown.
"""

from __future__ import annotations

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D

HERE = Path(__file__).resolve().parent
OPTIMIZER = HERE.parent
sys.path.insert(0, str(OPTIMIZER))
sys.path.insert(0, str(HERE))

from bayes_opt_roe import MultiConstellationScorer  # noqa: E402
from cygnss_chief import _load_cyg_mean_chief  # noqa: E402
from j2_roe_core import MU_EARTH  # noqa: E402
from repeating_track import window_for_chief  # noqa: E402
from specular_point import _surface_normal_batch  # noqa: E402
from thesis_revision_metrics import (  # noqa: E402
    DOPPLER_BIN_HZ,
    GPS_CHIP_M,
    OUT_DIR,
    OVERLAP_ALPHA,
    SIGMA_MIN,
    _chief_ecef_velocity,
    _local_models,
    _tx_ecef_state,
)

HALF_M = 80_000.0
N_GRID = 401
DELAY_COLOR = "#b3392c"
DOPPLER_COLOR = "#2c5aa0"
# Ends of the incidence quantile set used by the contour breakdown.
PANEL_SLOTS = (0, -1)


def _picks(scorer: MultiConstellationScorer) -> tuple[list[int], np.ndarray]:
    cat = scorer.catalogs["GPS"]
    n_hat = _surface_normal_batch(cat.event_r_specular_ecef_m)
    cos_i = -np.einsum("ij,ij->i", n_hat, cat.event_u_c)
    incidence = np.rad2deg(np.arccos(np.clip(cos_i, -1.0, 1.0)))
    order = np.argsort(incidence)
    picks = [int(order[int(round(q * (order.size - 1)))]) for q in (0.1, 0.3, 0.5, 0.7, 0.85, 0.95)]
    return picks, incidence


def _delay_levels(path_q: np.ndarray, chip: float) -> np.ndarray:
    """Integer-chip levels whose model ellipse still meets the window."""
    # Largest excess that still belongs to the drawn window, not the corners past it.
    edge = float(np.percentile(path_q, 98.0))
    n_chip = int(np.floor(edge / chip))
    n_chip = max(n_chip, 1)
    stride = 1
    while int(np.ceil(n_chip / stride)) > 8:
        stride += 1
    levels = [k * chip for k in range(stride, n_chip + 1, stride)]
    three = 3.0 * chip
    if three < edge and not any(abs(lv - three) < 0.25 * chip for lv in levels):
        levels.append(three)
    levels = sorted(lv for lv in levels if 0.5 * chip <= lv <= edge)
    return np.asarray(levels, dtype=float)


def _doppler_levels(dop_l: np.ndarray) -> tuple[np.ndarray, int]:
    """Symmetric 500 Hz multiples, about nine lines across the window."""
    span = float(np.percentile(np.abs(dop_l), 99.5))
    if span <= 0.0:
        return np.array([0.0]), 1
    # Nine lines: four on each side of zero.
    step_bins = max(1, int(round(span / (4.0 * DOPPLER_BIN_HZ))))
    step = step_bins * DOPPLER_BIN_HZ
    n = int(np.floor(span / step))
    levels = step * np.arange(-n, n + 1)
    return levels, step_bins


def _intercept(coord: np.ndarray, value: np.ndarray, level: float) -> float:
    """First outward crossing of ``level`` along a ray from the origin."""
    hit = np.where(value >= level)[0]
    if hit.size == 0:
        return float("nan")
    i = int(hit[0])
    if i == 0:
        return float(coord[0])
    v0, v1 = float(value[i - 1]), float(value[i])
    c0, c1 = float(coord[i - 1]), float(coord[i])
    if v1 == v0:
        return c1
    return c0 + (level - v0) * (c1 - c0) / (v1 - v0)


def _panel(ax, predict, incidence_deg: float) -> dict:
    axis = np.linspace(-HALF_M, HALF_M, N_GRID)
    yy, cc = np.meshgrid(axis, axis, indexing="xy")
    path, path_q, dop, dop_l = predict(yy.ravel(), cc.ravel())
    path = path.reshape(yy.shape)
    path_q = path_q.reshape(yy.shape)
    dop = dop.reshape(yy.shape)
    dop_l = dop_l.reshape(yy.shape)
    # predict() takes y then chi. meshgrid indexing='xy' makes yy vary on axis 1
    # and cc on axis 0, and ravel is C-order, so the reshape matches.
    x_km = axis / 1000.0
    y_km = axis / 1000.0

    chip = float(GPS_CHIP_M)
    d_levels = _delay_levels(path_q, chip)
    f_levels, step_bins = _doppler_levels(dop_l)

    ax.contour(
        x_km, y_km, path_q, levels=d_levels,
        colors=DELAY_COLOR, linewidths=1.05, linestyles="dashed",
    )
    ax.contour(
        x_km, y_km, path, levels=d_levels,
        colors=DELAY_COLOR, linewidths=1.25, linestyles="solid",
    )
    ax.contour(
        x_km, y_km, dop_l, levels=f_levels,
        colors=DOPPLER_COLOR, linewidths=0.9, linestyles="dashed",
        negative_linestyles="dashed",
    )
    ax.contour(
        x_km, y_km, dop, levels=f_levels,
        colors=DOPPLER_COLOR, linewidths=1.15, linestyles="solid",
        negative_linestyles="solid",
    )
    ax.plot(0.0, 0.0, marker="*", ms=11, color=DELAY_COLOR, mec="k", mew=0.4, zorder=6)
    ax.set_xlim(-80, 80)
    ax.set_ylim(-80, 80)
    ax.set_aspect("equal")
    ax.set_xlabel(r"$y$ along $\hat{\mathbf{e}}$ (km)")
    ax.set_ylabel(r"$\chi$ along $\hat{\mathbf{g}}$ (km)")
    ax.set_title(f"incidence ${incidence_deg:.1f}^\\circ$")
    ax.grid(True, alpha=0.25)

    ray = np.linspace(0.0, HALF_M, 1601)
    zero = np.zeros_like(ray)
    p_ray, q_ray, f_ray, fl_ray = predict(ray, zero)
    three = 3.0 * chip
    info = {
        "incidence_deg": float(incidence_deg),
        "delay_chips": (d_levels / chip).tolist(),
        "doppler_step_bins": int(step_bins),
        "doppler_levels_hz": f_levels.tolist(),
        "three_chip_km_model": float(_intercept(ray, q_ray, three) / 1000.0),
        "three_chip_km_true": float(_intercept(ray, p_ray, three) / 1000.0),
        "path_q_at_80_km": float(q_ray[-1]),
        "path_at_80_km": float(p_ray[-1]),
        "doppler_linear_at_80_km": float(fl_ray[-1]),
        "doppler_true_at_80_km": float(f_ray[-1]),
    }
    print(
        f"  inc={incidence_deg:5.1f}  delay chips={info['delay_chips']}  "
        f"Doppler step={step_bins} x 500 Hz  "
        f"3-chip along e: model {info['three_chip_km_model']:.1f} km, "
        f"true {info['three_chip_km_true']:.1f} km  "
        f"path at 80 km: model {info['path_q_at_80_km']:.0f} m, "
        f"true {info['path_at_80_km']:.0f} m",
        flush=True,
    )
    return info


def main() -> None:
    chief = _load_cyg_mean_chief(1)
    window = window_for_chief(chief, ["GPS"])
    scorer = MultiConstellationScorer(
        chief, ["GPS"],
        n_orbits=float(window.n_chief),
        sigma_min=SIGMA_MIN,
        overlap_alpha=OVERLAP_ALPHA,
    )
    picks, incidence = _picks(scorer)
    chosen = [picks[i] for i in PANEL_SLOTS]
    r_t, v_t = _tx_ecef_state(scorer, np.asarray(chosen))
    v_c = _chief_ecef_velocity(scorer)
    cat = scorer.catalogs["GPS"]
    n_hat = _surface_normal_batch(cat.event_r_specular_ecef_m)

    fig, axes = plt.subplots(1, 2, figsize=(8.4, 4.5), sharey=True)
    infos = []
    for ax, idx, j in zip(axes, chosen, range(len(chosen))):
        xs = cat.event_r_specular_ecef_m[idx]
        e_hat = cat.event_e_hat[idx]
        g = np.cross(n_hat[idx], e_hat)
        g_hat = g / np.linalg.norm(g)
        ep = int(cat.event_epoch_idx[idx])
        predict = _local_models(
            xs, e_hat, g_hat, r_t[j], v_t[j],
            cat.r_chief_ecef_m[ep], v_c[ep],
        )
        infos.append(_panel(ax, predict, float(incidence[idx])))

    handles = [
        Line2D([0], [0], color=DELAY_COLOR, lw=1.25, label="bistatic iso-delay"),
        Line2D([0], [0], color=DELAY_COLOR, lw=1.05, ls="--", label="elliptical iso-delay"),
        Line2D([0], [0], color=DOPPLER_COLOR, lw=1.15, label="bistatic iso-Doppler"),
        Line2D([0], [0], color=DOPPLER_COLOR, lw=0.9, ls="--", label="linear iso-Doppler"),
    ]
    fig.legend(handles=handles, loc="lower center", ncol=4, fontsize=8, frameon=False)
    fig.tight_layout(rect=(0, 0.06, 1, 1))
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    out = OUT_DIR / "sim_cyg01_gps_contour_ddm.png"
    fig.savefig(out, dpi=160)
    plt.close(fig)
    print(f"Wrote {out}", flush=True)
    for info in infos:
        print(info, flush=True)


if __name__ == "__main__":
    main()
