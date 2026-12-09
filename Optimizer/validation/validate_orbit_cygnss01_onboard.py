#!/usr/bin/env python3
"""
Validate ROE (mean) and Orekit (osculating) against CYG01 onboard L1 ECEF RV.

ROE chief is initialized from mean-line Kepler elements at epoch; Orekit uses
the osculating EME2000 state from reported onboard position/velocity.
"""

from __future__ import annotations

import argparse
import subprocess
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

OPTIMIZER_DIR = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(OPTIMIZER_DIR))

from j2_roe_core import ClassicalElements, mean_chief_for_roe_propagation  # noqa: E402
from propagator_orekit.cygnss_onboard import (  # noqa: E402
    ecef_to_eci_rv,
    rv_to_osculating_coe_teme,
    unix_to_datetime,
)
from propagator_orekit.propagate import (  # noqa: E402
    OrekitPropagationConfig,
    orekit_propagate_rv_history,
)
from roe_propagation import (  # noqa: E402
    propagate_from_chief_and_relative,
    roe_classical_element_histories,
)

VAL_DIR = OPTIMIZER_DIR / "validation"
POS_NPZ = VAL_DIR / "cygnss01_positions.npz"
FETCH_SCRIPT = VAL_DIR / "fetch_cygnss01_positions.py"
FIGURES_DIR = VAL_DIR / "figures"
OUTPUT_PNG = FIGURES_DIR / "orbit_cygnss01_onboard_validation.png"
CACHE_PATH = FIGURES_DIR / "orbit_cygnss01_onboard_cache.npz"

T_FINAL_S = 14.0 * 86400.0
OUTPUT_DT_S = 3600.0
CYG_ELEMENT_STRIDE = 12
START_DATE = "2026-05-01"
FETCH_DAYS = 15


def sma_m_to_a_km(sma_m: np.ndarray) -> np.ndarray:
    return np.asarray(sma_m, dtype=float) / 1000.0


def _deg_for_plot(rad: np.ndarray, ref0_deg: float | None = None) -> np.ndarray:
    deg = np.rad2deg(np.unwrap(np.asarray(rad, dtype=float)))
    if ref0_deg is not None:
        deg = deg + 360.0 * np.round((ref0_deg - deg[0]) / 360.0)
    return deg


def _mask_plot_gaps(times_s: np.ndarray, values: np.ndarray, *, gap_s: float = 7200.0) -> np.ndarray:
    """NaN only the first point after a time gap (avoid chord, keep later data)."""
    t = np.asarray(times_s, dtype=float).reshape(-1)
    out = np.asarray(values, dtype=float).copy()
    if t.size < 2:
        return out
    for idx in np.where(np.diff(t) > gap_s)[0]:
        out[idx + 1] = np.nan
    return out


def ensure_state_npz(*, download: bool) -> dict[str, np.ndarray]:
    need_fetch = download or not POS_NPZ.is_file()
    if POS_NPZ.is_file() and not need_fetch:
        data = dict(np.load(POS_NPZ))
        if "vel_ecef_mps" not in data:
            need_fetch = True
    if need_fetch:
        cmd = [
            sys.executable,
            str(FETCH_SCRIPT),
            "--start",
            START_DATE,
            "--days",
            str(FETCH_DAYS),
            "-o",
            str(POS_NPZ),
        ]
        if not download:
            cmd.append("--no-download")
        subprocess.run(cmd, check=True, cwd=OPTIMIZER_DIR)
    if not POS_NPZ.is_file():
        raise SystemExit(f"Missing state file: {POS_NPZ}")
    data = dict(np.load(POS_NPZ))
    if "vel_ecef_mps" not in data:
        raise SystemExit(f"{POS_NPZ} missing vel_ecef_mps; re-run fetch from raw L1 files.")
    return data


def load_window(
    data: dict[str, np.ndarray],
) -> tuple[datetime, np.ndarray, np.ndarray, np.ndarray]:
    t_unix = np.asarray(data["time_unix"], dtype=float)
    pos = np.asarray(data["pos_ecef_m"], dtype=float)
    vel = np.asarray(data["vel_ecef_mps"], dtype=float)
    epoch = unix_to_datetime(t_unix[0])
    t_end = t_unix[0] + T_FINAL_S
    mask = t_unix <= t_end + 0.5
    t_unix = t_unix[mask]
    pos = pos[mask]
    vel = vel[mask]
    if t_unix[-1] < t_unix[0] + 0.95 * T_FINAL_S:
        span = (t_unix[-1] - t_unix[0]) / 86400.0
        raise SystemExit(f"CYG01 span {span:.2f} d < 14 d; download more L1 days.")
    return epoch, t_unix, pos, vel


def epoch_states_from_onboard(
    epoch: datetime,
    t_unix: np.ndarray,
    pos_ecef: np.ndarray,
    vel_ecef: np.ndarray,
    cyg_osc: dict[str, np.ndarray],
    times_elem: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, ClassicalElements, dict[str, float]]:
    """Orekit osculating IC from reported RV; ROE chief from mean-line elements."""
    r0, v0 = ecef_to_eci_rv(t_unix[:1], pos_ecef[:1], vel_ecef[:1])
    r0, v0 = r0[0], v0[0]
    osc0 = rv_to_osculating_coe_teme(epoch, np.array([0.0]), r0.reshape(1, 3), v0.reshape(1, 3))
    osc_epoch = {k: float(osc0[k][0]) for k in osc0}
    chief_mean = mean_chief_for_roe_propagation(cyg_osc, times_elem, epoch_index=0)
    return r0, v0, chief_mean, osc_epoch


def plot_validation(
    cyg_times_s: np.ndarray,
    cyg_osc: dict[str, np.ndarray],
    roe_times_s: np.ndarray,
    roe_dep: dict[str, np.ndarray],
    orekit_times_s: np.ndarray,
    orekit_osc: dict[str, np.ndarray],
    *,
    epoch: datetime,
    force_label: str,
) -> plt.Figure:
    cyg_days = cyg_times_s / 86400.0
    roe_days = roe_times_s / 86400.0
    ok_days = orekit_times_s / 86400.0

    ref_raan0 = np.rad2deg(cyg_osc["raan_rad"][0])
    ref_argp0 = np.rad2deg(cyg_osc["argp_rad"][0])

    cyg_a = _mask_plot_gaps(cyg_times_s, sma_m_to_a_km(cyg_osc["sma_m"]))
    cyg_e = _mask_plot_gaps(cyg_times_s, cyg_osc["ecc"])
    cyg_i = _mask_plot_gaps(cyg_times_s, np.rad2deg(cyg_osc["inc_rad"]))

    panels = {
        "Semi-major axis a [km]": (
            cyg_a,
            sma_m_to_a_km(roe_dep["sma_m"]),
            sma_m_to_a_km(orekit_osc["sma_m"]),
        ),
        "Eccentricity e [-]": (cyg_e, roe_dep["ecc"], orekit_osc["ecc"]),
        "Inclination i [deg]": (
            cyg_i,
            np.rad2deg(roe_dep["inc_rad"]),
            np.rad2deg(orekit_osc["inc_rad"]),
        ),
        "RAAN Ω [deg]": (
            _mask_plot_gaps(cyg_times_s, _deg_for_plot(cyg_osc["raan_rad"], ref_raan0)),
            _deg_for_plot(roe_dep["raan_rad"], ref_raan0),
            _deg_for_plot(orekit_osc["raan_rad"], ref_raan0),
        ),
        "Arg. perigee ω [deg]": (
            _mask_plot_gaps(cyg_times_s, _deg_for_plot(cyg_osc["argp_rad"], ref_argp0)),
            _deg_for_plot(roe_dep["argp_rad"], ref_argp0),
            _deg_for_plot(orekit_osc["argp_rad"], ref_argp0),
        ),
    }

    fig, axes = plt.subplots(len(panels), 1, figsize=(11, 13), sharex=True)
    for ax, (ylabel, (cyg_y, roe_y, ok_y)) in zip(axes, panels.items()):
        ax.plot(cyg_days, cyg_y, color="0.35", linewidth=0.8, alpha=0.85, label="CYG01 onboard (osc)")
        ax.plot(roe_days, roe_y, color="tab:blue", linewidth=1.2, label="ROE mean (δα=0)")
        ax.plot(ok_days, ok_y, color="tab:green", linewidth=0.9, label="Orekit (osc)")
        ax.set_ylabel(ylabel)
        ax.grid(True, alpha=0.3)
        if ax is axes[0]:
            ax.legend(loc="best", fontsize=9)

    axes[-1].set_xlabel("Time since epoch [days]")
    fig.suptitle(
        f"CYG01 onboard vs ROE (mean) vs Orekit (osc) — NORAD 41884\n"
        f"Epoch {epoch.strftime('%Y-%m-%d %H:%M:%S')} UTC  |  δα = 0  |  Orekit: {force_label}",
        fontsize=11,
    )
    fig.tight_layout()
    return fig


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--replot-only", action="store_true")
    parser.add_argument("--no-download", action="store_true")
    parser.add_argument("--j2-only", action="store_true")
    args = parser.parse_args()

    if args.replot_only:
        if not CACHE_PATH.is_file():
            raise SystemExit(f"No cache at {CACHE_PATH}; run without --replot-only first.")
        cache = np.load(CACHE_PATH)
        times_prop = cache["times_prop"]
        times_elem = cache["times_cyg"]
        cyg_osc = {
            "sma_m": cache["cyg_osc_sma"],
            "ecc": cache["cyg_osc_ecc"],
            "inc_rad": cache["cyg_osc_inc"],
            "raan_rad": cache["cyg_osc_raan"],
            "argp_rad": cache["cyg_osc_argp"],
        }
        deputy_roe = {
            "sma_m": cache["roe_dep_sma"],
            "ecc": cache["roe_dep_ecc"],
            "inc_rad": cache["roe_dep_inc"],
            "raan_rad": cache["roe_dep_raan"],
            "argp_rad": cache["roe_dep_argp"],
        }
        orekit_osc = {
            "sma_m": cache["orekit_osc_sma"],
            "ecc": cache["orekit_osc_ecc"],
            "inc_rad": cache["orekit_osc_inc"],
            "raan_rad": cache["orekit_osc_raan"],
            "argp_rad": cache["orekit_osc_argp"],
        }
        force_label = str(cache["orekit_force_label"])
        epoch = unix_to_datetime(float(cache["epoch_unix"]))
        print("=== CYG01 onboard validation — replot ===\n")
    else:
        data = ensure_state_npz(download=not args.no_download)
        epoch, t_unix, pos_ecef, vel_ecef = load_window(data)

        stride = CYG_ELEMENT_STRIDE
        elem_idx = np.arange(0, t_unix.size, stride, dtype=int)
        print(
            f"Converting onboard ECEF RV to TEME osculating elements "
            f"({stride * 5} min samples) ...",
            flush=True,
        )
        r_elem, v_elem = ecef_to_eci_rv(t_unix, pos_ecef, vel_ecef, output_indices=elem_idx)
        times_elem = t_unix[elem_idx] - t_unix[0]
        cyg_osc = rv_to_osculating_coe_teme(epoch, times_elem, r_elem, v_elem)

        r0, v0, chief_mean, osc_epoch = epoch_states_from_onboard(
            epoch, t_unix, pos_ecef, vel_ecef, cyg_osc, times_elem
        )

        times_prop = np.arange(0.0, T_FINAL_S + 0.5 * OUTPUT_DT_S, OUTPUT_DT_S)
        delta_alpha0 = np.zeros(6, dtype=float)

        if args.j2_only:
            orekit_config = OrekitPropagationConfig(
                grav_degree=2, grav_order=0, enable_drag=False, enable_srp=False, enable_third_body=False
            )
        else:
            orekit_config = OrekitPropagationConfig(enable_third_body=True)

        print("=== CYG01 onboard validation (ROE mean + Orekit osc) ===")
        print(f"Positions: {POS_NPZ.name}  ({len(elem_idx)} element samples)")
        print(f"Epoch UTC: {epoch.isoformat()}")
        print(
            f"Onboard osculating IC: a={osc_epoch['sma_m']/1e3:.3f} km  e={osc_epoch['ecc']:.6f}  "
            f"i={np.rad2deg(osc_epoch['inc_rad']):.4f}°"
        )
        print(
            f"ROE mean chief IC:     a={chief_mean.a/1e3:.3f} km  e={chief_mean.e:.6f}  "
            f"i={np.rad2deg(chief_mean.i):.4f}°  M={np.rad2deg(chief_mean.M):.2f}°  "
            f"(orbit-mean osc → mean line)"
        )
        print(f"Span: {T_FINAL_S/86400:.0f} d  |  propagator output dt: {OUTPUT_DT_S:.0f} s\n")

        times_prop, states, chief_out, _ = propagate_from_chief_and_relative(
            chief_mean,
            delta_alpha0,
            t_final=T_FINAL_S,
            output_dt=OUTPUT_DT_S,
        )
        _, deputy_roe = roe_classical_element_histories(chief_out, times_prop, states)

        print(
            f"Orekit forces: grav ({orekit_config.grav_degree},{orekit_config.grav_order}), "
            f"drag={orekit_config.enable_drag}, SRP={orekit_config.enable_srp}, "
            f"3rd body={orekit_config.enable_third_body}"
        )
        t0 = time.time()
        hist = orekit_propagate_rv_history(r0, v0, epoch, times_prop, config=orekit_config)
        print(f"Orekit propagation wall time: {time.time() - t0:.1f} s\n")
        orekit_osc = hist["osc"]
        force_label = hist["force_label"]

        print(
            "Epoch ICs (onboard osc | Orekit osc | ROE mean t=0):\n"
            f"  a [km]: {osc_epoch['sma_m']/1e3:.3f}  "
            f"{orekit_osc['sma_m'][0]/1e3:.3f}  {deputy_roe['sma_m'][0]/1e3:.3f}\n"
            f"  e [-]:  {osc_epoch['ecc']:.6f}  "
            f"{orekit_osc['ecc'][0]:.6f}  {deputy_roe['ecc'][0]:.6f}\n"
            f"  i [deg]: {np.rad2deg(osc_epoch['inc_rad']):.4f}  "
            f"{np.rad2deg(orekit_osc['inc_rad'][0]):.4f}  "
            f"{np.rad2deg(deputy_roe['inc_rad'][0]):.4f}\n"
        )

        FIGURES_DIR.mkdir(parents=True, exist_ok=True)
        np.savez(
            CACHE_PATH,
            epoch_unix=np.array(t_unix[0]),
            times_prop=times_prop,
            times_cyg=times_elem,
            orekit_force_label=np.array(force_label),
            cyg_osc_sma=cyg_osc["sma_m"],
            cyg_osc_ecc=cyg_osc["ecc"],
            cyg_osc_inc=cyg_osc["inc_rad"],
            cyg_osc_raan=cyg_osc["raan_rad"],
            cyg_osc_argp=cyg_osc["argp_rad"],
            roe_dep_sma=deputy_roe["sma_m"],
            roe_dep_ecc=deputy_roe["ecc"],
            roe_dep_inc=deputy_roe["inc_rad"],
            roe_dep_raan=deputy_roe["raan_rad"],
            roe_dep_argp=deputy_roe["argp_rad"],
            orekit_osc_sma=orekit_osc["sma_m"],
            orekit_osc_ecc=orekit_osc["ecc"],
            orekit_osc_inc=orekit_osc["inc_rad"],
            orekit_osc_raan=orekit_osc["raan_rad"],
            orekit_osc_argp=orekit_osc["argp_rad"],
        )

    fig = plot_validation(
        times_elem,
        cyg_osc,
        times_prop,
        deputy_roe,
        times_prop,
        orekit_osc,
        epoch=epoch,
        force_label=force_label,
    )
    FIGURES_DIR.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUTPUT_PNG, dpi=160)
    plt.close(fig)
    print(f"Saved: {OUTPUT_PNG}")


if __name__ == "__main__":
    main()
