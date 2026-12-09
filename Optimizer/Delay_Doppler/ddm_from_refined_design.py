#!/usr/bin/env python3
"""
Chief + deputy delay-Doppler maps for an Orekit-refined formation design.

Rebuilds the refine scoring setup (Orekit chief and deputy on the scoring
grid, LOS-gated specular catalog for one constellation) and plots one
delay-Doppler map, the chief and the deputy overlaid, at the specular event
nearest the requested incidence.

Example::

    CYGNSS_EPOCH_DATE=20260110 python ddm_from_refined_design.py \\
      --best ../formation_optimization/figures/refine_orekit_Cr0.873_o1_gps_refine_r90_gps_best.json \\
      --constellation GPS --chief-sat 1
"""

from __future__ import annotations

import argparse
import json
import sys
from dataclasses import dataclass
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

HERE = Path(__file__).resolve().parent
OPTIMIZER_DIR = HERE.parent
sys.path.insert(0, str(OPTIMIZER_DIR))
sys.path.insert(0, str(OPTIMIZER_DIR / "formation_optimization"))

from j2_roe_core import (  # noqa: E402
    MU_EARTH,
    classical_mean_to_eci_osculating,
    reconstruct_deputy_from_relative,
)
from cygnss_chief import EPOCH_UTC, _load_cyg_mean_chief  # noqa: E402
from roe_design import _delta0  # noqa: E402
from specular_catalog import SAMPLE_DT_S, _dyn_times, catalog_from_chief_ecef  # noqa: E402
from specular_point import eci_to_ecef_batch  # noqa: E402
from tx_constellation_propagator import TxConstellationPropagator  # noqa: E402
from propagator_orekit.propagate import (  # noqa: E402
    OrekitPropagationConfig,
    orekit_propagate_rv_history,
)

from delay_doppler_map import (  # noqa: E402
    compute_delay_doppler_map,
    eci_state_to_ecef,
    plot_delay_doppler_map,
    union_extent_deg,
)

from signal_models import SIGNALS  # noqa: E402,F401

DEPUTY_DELAY_COLOR = "#B000FF"
DEPUTY_DOPPLER_COLOR = "#00D000"


def _load_design(path: Path) -> np.ndarray:
    d = json.loads(path.read_text())
    return np.array(
        [d["delta_lambda_km"], d["delta_ex"], d["delta_ey"], d["delta_iy_km"]], dtype=float
    )


@dataclass
class FormationEvents:
    """Orekit chief/deputy states on the scoring grid and the chief's specular events."""

    times: np.ndarray
    dyn_times: np.ndarray
    tx: TxConstellationPropagator
    r_c_eci: np.ndarray
    v_c_eci: np.ndarray
    r_d_eci: np.ndarray
    v_d_eci: np.ndarray
    r_c_ecef: np.ndarray
    r_d_ecef: np.ndarray
    ep: np.ndarray  # event epoch index
    txi: np.ndarray  # event transmitter index
    inc: np.ndarray  # chief incidence at the catalog specular point [deg]

    def ecef_states(self, m: int) -> tuple[np.ndarray, ...]:
        """(tx_pos, tx_vel, chief_pos, chief_vel, deputy_pos, deputy_vel) in ECEF for event m."""
        k, j = int(self.ep[m]), int(self.txi[m])
        dyn_t = float(self.dyn_times[k])
        r_tx, v_tx = self.tx.states_eci(dyn_t)
        return (*eci_state_to_ecef(r_tx[j], v_tx[j], dyn_t),
                *eci_state_to_ecef(self.r_c_eci[k], self.v_c_eci[k], dyn_t),
                *eci_state_to_ecef(self.r_d_eci[k], self.v_d_eci[k], dyn_t))


def build_formation_events(x: np.ndarray, constellation: str, chief_sat: int,
                           n_orbits: float) -> FormationEvents:
    chief = _load_cyg_mean_chief(chief_sat)
    period = 2.0 * np.pi * np.sqrt(chief.a**3 / MU_EARTH)
    times = np.arange(0.0, n_orbits * period + 0.5 * SAMPLE_DT_S, SAMPLE_DT_S)
    dyn_times = _dyn_times(times)
    print(f"Design: δλ={x[0]:.3f} km, δe_x={x[1]:.6f}, δe_y={x[2]:.6f}, δi_y={x[3]:.3f} km")

    cfg = OrekitPropagationConfig(enable_third_body=True)
    dep = reconstruct_deputy_from_relative(
        chief, _delta0(float(chief.a), dlambda_m=x[0] * 1e3, dex=x[1], dey=x[2], diy_m=x[3] * 1e3)
    )
    states = {}
    for label, el in (("chief", chief), ("deputy", dep)):
        r0, v0 = classical_mean_to_eci_osculating(el)
        h = orekit_propagate_rv_history(r0, v0, EPOCH_UTC, times, config=cfg, include_osculating=False)
        states[label] = (np.asarray(h["pos_eci_m"], float), np.asarray(h["vel_eci_mps"], float))
    r_c_eci, v_c_eci = states["chief"]
    r_d_eci, v_d_eci = states["deputy"]
    r_c_ecef = eci_to_ecef_batch(r_c_eci, dyn_times)
    r_d_ecef = eci_to_ecef_batch(r_d_eci, dyn_times)

    tx = TxConstellationPropagator.from_socrates(constellation)
    cat = catalog_from_chief_ecef(r_c_ecef, times, period, tx, dyn_times=dyn_times)
    cat.ensure_packed()
    ep, txi = cat.event_epoch_idx, cat.event_tx_idx
    r_sp = cat.event_r_specular_ecef_m
    up = r_sp / np.linalg.norm(r_sp, axis=1, keepdims=True)
    to_rx = r_c_ecef[ep] - r_sp
    to_rx /= np.linalg.norm(to_rx, axis=1, keepdims=True)
    inc = np.rad2deg(np.arccos(np.einsum("ij,ij->i", up, to_rx)))
    return FormationEvents(times, dyn_times, tx, r_c_eci, v_c_eci, r_d_eci, v_d_eci,
                           r_c_ecef, r_d_ecef, ep, txi, inc)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--best", type=Path, required=True, help="refine *_best.json")
    ap.add_argument("--constellation", default="GPS")
    ap.add_argument("--chief-sat", type=int, default=2)
    ap.add_argument("--n-orbits", type=float, default=None,
                    help="Chief orbits (default: repeating space track of the fleet)")
    ap.add_argument("--target-incidence-deg", type=float, default=30.0)
    ap.add_argument("--max-sep-km", type=float, default=None,
                    help="only consider events with chief-deputy separation <= this; if none "
                         "qualify, use the 1%% closest events of that class")
    ap.add_argument("--delay-step-chips", type=float, default=0.5)
    ap.add_argument("--doppler-step-hz", type=float, default=500.0)
    ap.add_argument("--tag", default="")
    args = ap.parse_args()

    name = args.constellation
    if name not in SIGNALS:
        sys.exit(f"No signal model for {name!r} in SIGNALS (have {', '.join(SIGNALS)})")
    carrier_hz, chip_rate_hz, sig_label = SIGNALS[name]
    x = _load_design(args.best)
    cyg = f"CYG{args.chief_sat:02d}"
    n_orbits = args.n_orbits
    if n_orbits is None:
        from cygnss_chief import _load_cyg_mean_chief
        from repeating_track import window_for_chief
        n_orbits = float(window_for_chief(_load_cyg_mean_chief(args.chief_sat), [name]).n_chief)
    fe = build_formation_events(x, name, args.chief_sat, n_orbits)
    times, tx = fe.times, fe.tx
    ep, txi, inc = fe.ep, fe.txi, fe.inc
    cand = np.flatnonzero(np.isfinite(inc))
    if args.max_sep_km is not None:
        sep = np.linalg.norm(fe.r_d_ecef[ep] - fe.r_c_ecef[ep], axis=1) / 1e3
        close = cand[sep[cand] <= args.max_sep_km]
        if close.size:
            cand = close
    m = int(cand[np.argmin(np.abs(inc[cand] - args.target_incidence_deg))])
    print(f"{name}: {ep.size} specular events; drawing incidence {inc[m]:.1f} deg")

    tag = f"_{args.tag}" if args.tag else ""
    out_dir = HERE / "figures"
    out_dir.mkdir(exist_ok=True)
    signal = dict(carrier_hz=carrier_hz, chip_rate_hz=chip_rate_hz,
                  delay_step_chips=args.delay_step_chips, doppler_step_hz=args.doppler_step_hz)
    k, j = int(ep[m]), int(txi[m])
    tx_pos, tx_vel, rx_pos, rx_vel, dep_pos, dep_vel = fe.ecef_states(m)
    ddm_c = compute_delay_doppler_map(tx_pos, tx_vel, rx_pos, rx_vel, **signal)
    ddm_d = compute_delay_doppler_map(tx_pos, tx_vel, dep_pos, dep_vel, **signal)
    extent = union_extent_deg(ddm_c, ddm_d)
    ddm_c = compute_delay_doppler_map(tx_pos, tx_vel, rx_pos, rx_vel, extent_deg=extent, **signal)
    ddm_d = compute_delay_doppler_map(tx_pos, tx_vel, dep_pos, dep_vel, extent_deg=extent, **signal)

    utc = EPOCH_UTC + np.timedelta64(int(round(times[k])), "s").astype(object)
    tx_name = tx.satellite_names[j]
    sep_km = np.linalg.norm(dep_pos - rx_pos) / 1e3
    sp_sep_km = np.linalg.norm(ddm_d.specular.position_ecef_m - ddm_c.specular.position_ecef_m) / 1e3
    print(
        f"{utc:%Y-%m-%d %H:%M:%S} UTC, {tx_name}: "
        f"chief incidence {np.rad2deg(ddm_c.specular.rx_incidence_rad):.2f} deg, "
        f"chief-deputy {sep_km:.2f} km, specular separation {sp_sep_km:.2f} km"
    )
    summary = dict(
        utc=f"{utc:%Y-%m-%dT%H:%M:%S}Z", t_s=float(times[k]), tx=tx_name,
        chief_incidence_deg=float(np.rad2deg(ddm_c.specular.rx_incidence_rad)),
        deputy_incidence_deg=float(np.rad2deg(ddm_d.specular.rx_incidence_rad)),
        chief_deputy_sep_km=float(sep_km), specular_sep_km=float(sp_sep_km),
        chief_specular_latlon_deg=[ddm_c.specular_lat_deg, ddm_c.specular_lon_deg],
        deputy_specular_latlon_deg=[ddm_d.specular_lat_deg, ddm_d.specular_lon_deg],
    )

    _, ax = plt.subplots(figsize=(7.5, 7.0))
    plot_delay_doppler_map(ddm_c, ax=ax, name="Chief", show_points=False)
    plot_delay_doppler_map(
        ddm_d, ax=ax, name="Deputy", show_points=False,
        delay_color=DEPUTY_DELAY_COLOR, doppler_color=DEPUTY_DOPPLER_COLOR,
        title=(
            f"{cyg} chief + deputy / {tx_name}  {utc:%Y-%m-%d %H:%M} UTC\n"
            f"incidence {np.rad2deg(ddm_c.specular.rx_incidence_rad):.1f}°\n"
            f"{args.delay_step_chips:g}-chip rings, {args.doppler_step_hz:g} Hz lines ({sig_label})"
        ),
    )
    out = out_dir / f"ddm_{cyg.lower()}_{name.lower()}{tag}.png"
    plt.savefig(out, dpi=150, bbox_inches="tight")
    plt.close()
    print(f"  Saved {out}")

    js = out_dir / f"ddm_{cyg.lower()}_{name.lower()}_events{tag}.json"
    js.write_text(json.dumps({"design": dict(zip(
        ("delta_lambda_km", "delta_ex", "delta_ey", "delta_iy_km"), x.tolist())), **summary}, indent=2))
    print(f"Saved {js}")


if __name__ == "__main__":
    main()
