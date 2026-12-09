#!/usr/bin/env python3
"""
Thesis figure: effect of each free J2-invariant ROE on the relative orbit.

One-at-a-time panels (baseline + a few values of each of δλ, δe_x, δe_y, δi_y)
of the R–T and N–T relative trajectories and |Δr|(t) over a few chief orbits,
with δa = δi_x = 0 throughout. Uses averaged J2 ROE propagation and the
first-order RTN map (CYG02 chief). Produces ``DOF_test.png`` in the thesis.
"""

from __future__ import annotations

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

OPTIMIZER_DIR = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(OPTIMIZER_DIR))
sys.path.insert(0, str(OPTIMIZER_DIR / "formation_optimization"))

from cygnss_chief import (  # noqa: E402
    _classical_list_from_roe_hist,
    _load_cyg02_mean_chief,
)
from j2_roe_core import MU_EARTH, true_anomaly_from_mean  # noqa: E402
from roe_design import BASE_ALONG_M, BASE_DEX, BASE_DEY, BASE_DIY_M, _delta0  # noqa: E402
from roe_propagation import (  # noqa: E402
    propagate_from_chief_and_relative,
    roe_classical_element_histories,
)

FIG_DIR = Path(__file__).resolve().parent / "figures"
FIG_OAT = FIG_DIR / "dof_one_at_a_time_hill.png"
N_ORBITS = 3.0
TRAJ_SAMPLES_PER_ORBIT = 120

# One-at-a-time sweep values (meters for λ / i_y; dimensionless for e components)
OAT_DLAMBDA_M = (0.0, 30_000.0, 60_000.0)
OAT_DEX = (0.0, 0.0010, 0.0020)
OAT_DEY = (0.0, 0.0010, 0.0020)
OAT_DIY_M = (0.0, 20_000.0, 40_000.0)


def _roe_to_rtn_km(chief_hist, delta_hist: np.ndarray) -> np.ndarray:
    n = delta_hist.shape[0]
    out = np.zeros((n, 3), dtype=float)
    nu = np.array(
        [float(true_anomaly_from_mean(np.array([c.M], dtype=float), c.e)[0]) for c in chief_hist],
        dtype=float,
    )
    u = np.unwrap(np.array([c.omega for c in chief_hist], dtype=float) + nu)
    du = u - u[0]
    for k in range(n):
        c = chief_hist[k]
        da, dl, dex, dey, dix, diy = delta_hist[k]
        uk = u[k]
        rr = c.a * (da - dex * np.cos(uk) - dey * np.sin(uk))
        rt = c.a * (-1.5 * da * du[k] + dl + 2.0 * dex * np.sin(uk) - 2.0 * dey * np.cos(uk))
        rn = c.a * (dix * np.sin(uk) - diy * np.cos(uk))
        out[k] = [rr, rt, rn]
    return out / 1000.0


def _propagate_rtn(chief, delta0: np.ndarray, t_final: float, dt: float) -> np.ndarray:
    times, states, chief0, _ = propagate_from_chief_and_relative(chief, delta0, t_final, dt)
    chief_hist, _ = roe_classical_element_histories(chief0, times, states)
    chief_cls = _classical_list_from_roe_hist(chief_hist)
    return _roe_to_rtn_km(chief_cls, states)


def _label_delta(delta: np.ndarray, a_m: float) -> str:
    return (
        f"δλ={delta[1]*a_m/1000:.0f}km, "
        f"δe_x={delta[2]:.4f}, δe_y={delta[3]:.4f}, "
        f"δi_y={delta[5]*a_m/1000:.0f}km"
    )


def _plot_oat(cases: dict[str, list[tuple[str, np.ndarray]]], n_orbits: float) -> plt.Figure:
    """Four panels (one per free DOF), each with R-T, N-T, and |Δr|(t)."""
    fig = plt.figure(figsize=(14, 12))
    outer = fig.add_gridspec(4, 1, hspace=0.38, left=0.06, right=0.98, top=0.93, bottom=0.06)
    colors = ["0.45", "tab:blue", "tab:orange", "tab:green"]
    for row, (dof_name, series) in enumerate(cases.items()):
        inner = outer[row].subgridspec(1, 3, wspace=0.28)
        ax_rt = fig.add_subplot(inner[0, 0])
        ax_nt = fig.add_subplot(inner[0, 1])
        ax_dist = fig.add_subplot(inner[0, 2])
        for (label, rtn), color in zip(series, colors):
            t = np.linspace(0.0, n_orbits, rtn.shape[0])
            ax_rt.plot(rtn[:, 1], rtn[:, 0], color=color, lw=1.2, label=label)
            ax_nt.plot(rtn[:, 1], rtn[:, 2], color=color, lw=1.2, label=label)
            ax_dist.plot(t, np.linalg.norm(rtn, axis=1), color=color, lw=1.2, label=label)
            ax_rt.scatter(rtn[0, 1], rtn[0, 0], color=color, s=18, zorder=3)
            ax_nt.scatter(rtn[0, 1], rtn[0, 2], color=color, s=18, zorder=3)
        ax_rt.set_xlabel("T [km]")
        ax_rt.set_ylabel("R [km]")
        ax_rt.set_title(f"{dof_name}: R vs T")
        ax_rt.grid(True, alpha=0.3)
        ax_nt.set_xlabel("T [km]")
        ax_nt.set_ylabel("N [km]")
        ax_nt.set_title(f"{dof_name}: N vs T")
        ax_nt.grid(True, alpha=0.3)
        ax_dist.set_xlabel("Time [orbits]")
        ax_dist.set_ylabel("|Δr| [km]")
        ax_dist.set_title(f"{dof_name}: distance")
        ax_dist.grid(True, alpha=0.3)
        ax_dist.legend(loc="best", fontsize=7)
    fig.suptitle(
        "J2-invariant DOFs — one-at-a-time effect on chief Hill relative trajectory\n"
        r"$\delta a=\delta i_x=0$; ROE first-order map; "
        f"{n_orbits:.0f} orbits",
        fontsize=11,
    )
    return fig


def main() -> None:
    chief = _load_cyg02_mean_chief()
    a = float(chief.a)
    period = 2.0 * np.pi * np.sqrt(a**3 / MU_EARTH)
    t_final = N_ORBITS * period
    dt = period / TRAJ_SAMPLES_PER_ORBIT
    print(
        f"Chief a={a/1000:.3f} km, T={period/60:.1f} min; "
        f"propagating {N_ORBITS:.0f} orbits at dt={dt:.1f} s"
    )

    baseline = _delta0(
        a,
        dlambda_m=BASE_ALONG_M,
        dex=BASE_DEX,
        dey=BASE_DEY,
        diy_m=BASE_DIY_M,
    )
    rtn_base = _propagate_rtn(chief, baseline, t_final, dt)

    oat_cases: dict[str, list[tuple[str, np.ndarray]]] = {}

    series_l: list[tuple[str, np.ndarray]] = [
        ("baseline", rtn_base),
    ]
    for val_m in OAT_DLAMBDA_M:
        d = _delta0(a, dlambda_m=val_m, dex=BASE_DEX, dey=BASE_DEY, diy_m=BASE_DIY_M)
        if np.allclose(d, baseline):
            continue
        series_l.append((f"δλ→{val_m/1000:.0f} km", _propagate_rtn(chief, d, t_final, dt)))
    oat_cases[r"$\delta\lambda$"] = series_l

    series_ex: list[tuple[str, np.ndarray]] = [("baseline", rtn_base)]
    for val in OAT_DEX:
        d = _delta0(a, dlambda_m=BASE_ALONG_M, dex=val, dey=BASE_DEY, diy_m=BASE_DIY_M)
        if np.allclose(d, baseline):
            continue
        series_ex.append((f"δe_x→{val:.4f}", _propagate_rtn(chief, d, t_final, dt)))
    oat_cases[r"$\delta e_x$"] = series_ex

    series_ey: list[tuple[str, np.ndarray]] = [("baseline", rtn_base)]
    for val in OAT_DEY:
        d = _delta0(a, dlambda_m=BASE_ALONG_M, dex=BASE_DEX, dey=val, diy_m=BASE_DIY_M)
        if np.allclose(d, baseline):
            continue
        series_ey.append((f"δe_y→{val:.4f}", _propagate_rtn(chief, d, t_final, dt)))
    oat_cases[r"$\delta e_y$"] = series_ey

    series_iy: list[tuple[str, np.ndarray]] = [("baseline", rtn_base)]
    for val_m in OAT_DIY_M:
        d = _delta0(a, dlambda_m=BASE_ALONG_M, dex=BASE_DEX, dey=BASE_DEY, diy_m=val_m)
        if np.allclose(d, baseline):
            continue
        series_iy.append((f"δi_y→{val_m/1000:.0f} km", _propagate_rtn(chief, d, t_final, dt)))
    oat_cases[r"$\delta i_y$"] = series_iy

    FIG_DIR.mkdir(parents=True, exist_ok=True)
    fig_oat = _plot_oat(oat_cases, N_ORBITS)
    fig_oat.savefig(FIG_OAT, dpi=160)
    plt.close(fig_oat)
    print(f"Saved: {FIG_OAT}")

    print(f"Baseline: {_label_delta(baseline, a)}")
    print(f"One-at-a-time panels: {list(oat_cases.keys())}")


if __name__ == "__main__":
    main()
