#!/usr/bin/env python3
"""
Position error of the first-order ROE Hill map against relative distance.

The chief is the mean orbit of CYGNSS Satellite 1. The figure does not name
that spacecraft. One relative element is stepped at a time. The linear map is
the near-circular form used in the thesis (instantaneous, so the along-track
drift term in delta-u is zero). The reference is the Hill-frame separation of
the two absolute orbits.
"""

from __future__ import annotations

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

OPTIMIZER_DIR = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(OPTIMIZER_DIR))
sys.path.insert(0, str(OPTIMIZER_DIR / "formation_optimization"))

from cygnss_chief import _load_cyg_mean_chief, _rtn_basis  # noqa: E402
from j2_roe_core import (  # noqa: E402
    classical_elements_to_eci,
    reconstruct_deputy_from_relative,
    true_anomaly_from_mean,
)

FIG_PATH = (
    Path(__file__).resolve().parents[2]
    / "Documentation"
    / "Thesis"
    / "graphics"
    / "leo_roe_map_error.png"
)
DIST_CAP_KM = 100.0
N_STEPS = 240

ELEMENTS = (
    ("da", r"$\delta a$", 0),
    ("dl", r"$\delta\lambda$", 1),
    ("dex", r"$\delta e_x$", 2),
    ("dey", r"$\delta e_y$", 3),
    ("dix", r"$\delta i_x$", 4),
    ("diy", r"$\delta i_y$", 5),
)


def linear_rtn_m(chief, delta: np.ndarray) -> np.ndarray:
    """Near-circular ROE map at the chief argument of latitude, in meters."""
    nu = float(true_anomaly_from_mean(np.array([chief.M]), chief.e)[0])
    u = float(chief.omega + nu)
    a = float(chief.a)
    da, dl, dex, dey, dix, diy = (float(x) for x in delta[:6])
    rr = a * (da - dex * np.cos(u) - dey * np.sin(u))
    rt = a * (dl + 2.0 * dex * np.sin(u) - 2.0 * dey * np.cos(u))
    rn = a * (dix * np.sin(u) - diy * np.cos(u))
    return np.array([rr, rt, rn], dtype=float)


def true_rtn_m(chief, delta: np.ndarray) -> np.ndarray:
    deputy = reconstruct_deputy_from_relative(chief, delta)
    r_c, v_c = classical_elements_to_eci(chief)
    r_d, _ = classical_elements_to_eci(deputy)
    er, et, en = _rtn_basis(r_c, v_c)
    dr = r_d - r_c
    return np.array([np.dot(dr, er), np.dot(dr, et), np.dot(dr, en)], dtype=float)


def _sweep_scale(chief, index: int) -> np.ndarray:
    """Element magnitudes whose true separation stays within the cap."""
    # A separation of DIST_CAP is about a*|element| for these definitions.
    step = (DIST_CAP_KM * 1000.0) / float(chief.a) / (N_STEPS - 1)
    # Eccentricity and inclination components can be up to twice as efficient,
    # and a near-zero trigonometric factor needs a larger element. Grow until
    # the true distance crosses the cap, then keep the samples inside it.
    scale = step
    best = np.array([0.0])
    for _ in range(12):
        values = np.linspace(0.0, scale * (N_STEPS - 1), N_STEPS)
        dist_km = np.empty(values.size, dtype=float)
        for k, value in enumerate(values):
            delta = np.zeros(6, dtype=float)
            delta[index] = float(value)
            dist_km[k] = np.linalg.norm(true_rtn_m(chief, delta)) / 1000.0
        inside = dist_km <= DIST_CAP_KM + 1e-9
        if np.count_nonzero(inside) >= 2:
            best = values[inside]
        if dist_km[-1] >= DIST_CAP_KM:
            return best
        scale *= 2.0
    return best


def sweep(chief, index: int) -> dict[str, np.ndarray]:
    values = _sweep_scale(chief, index)
    dist = np.empty(values.size, dtype=float)
    err = np.empty((values.size, 3), dtype=float)
    for k, value in enumerate(values):
        delta = np.zeros(6, dtype=float)
        delta[index] = float(value)
        truth = true_rtn_m(chief, delta)
        mapped = linear_rtn_m(chief, delta)
        dist[k] = np.linalg.norm(truth) / 1000.0
        err[k] = (mapped - truth) / 1000.0
    order = np.argsort(dist)
    return {
        "value": values[order],
        "dist_km": dist[order],
        "err_km": err[order],
    }


def _at(result: dict[str, np.ndarray], target_km: float) -> tuple[float, np.ndarray, float]:
    dist = result["dist_km"]
    if dist[-1] < target_km - 1.0:
        return float("nan"), np.full(3, np.nan), float("nan")
    k = int(np.argmin(np.abs(dist - target_km)))
    err = result["err_km"][k]
    return float(dist[k]), err, float(result["value"][k])


def main() -> None:
    chief = _load_cyg_mean_chief(1)
    nu = float(true_anomaly_from_mean(np.array([chief.M]), chief.e)[0])
    u = float(chief.omega + nu)
    print(
        f"chief a={chief.a/1000:.3f} km  e={chief.e:.6e}  "
        f"i={np.degrees(chief.i):.3f} deg  u={np.degrees(u):.2f} deg"
    )
    print(f"sin u={np.sin(u):.4f}  cos u={np.cos(u):.4f}")

    results = []
    print(f"{'element':8s} {'d[km]':8s} {'|err|':10s} {'radial':10s} {'along':10s} {'cross':10s} {'value':12s}")
    for key, label, index in ELEMENTS:
        result = sweep(chief, index)
        results.append(result)
        for target in (25.0, 50.0, 80.0, 100.0):
            dist, err, value = _at(result, target)
            print(
                f"{key:8s} {dist:8.2f} {np.linalg.norm(err)*1000:8.1f} m "
                f"{err[0]*1000:8.1f} {err[1]*1000:8.1f} {err[2]*1000:8.1f}  {value:.6e}"
            )

    fig, axes = plt.subplots(3, 2, figsize=(7.4, 8.2), sharex=True)
    styles = (
        ("k", "-", "norm"),
        ("C0", ":", "radial"),
        ("C1", "--", "along-track"),
        ("C2", "-.", "cross-track"),
    )
    for ax, (key, label, _), result in zip(axes.ravel(), ELEMENTS, results):
        dist = result["dist_km"]
        err = result["err_km"]
        series = (
            np.linalg.norm(err, axis=1),
            err[:, 0],
            err[:, 1],
            err[:, 2],
        )
        for (color, ls, name), y in zip(styles, series):
            ax.plot(dist, y, color=color, linestyle=ls, linewidth=1.3, label=name)
        ax.axhline(0.0, color="0.5", linewidth=0.6)
        ax.set_xlim(0.0, DIST_CAP_KM)
        ax.set_title(f"Error from {label}")
        ax.grid(True, alpha=0.3)
        ax.legend(fontsize=7, loc="best")
    for ax in axes[-1, :]:
        ax.set_xlabel("Relative distance [km]")
    for ax in axes[:, 0]:
        ax.set_ylabel("Approximation error [km]")
    fig.tight_layout()
    FIG_PATH.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIG_PATH, dpi=200)
    print(f"wrote {FIG_PATH}")


if __name__ == "__main__":
    main()
