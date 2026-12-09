"""
Relative (chief–deputy) Hill/RTN trajectory over one relative cycle.

Uses the same ``propagated_rtn`` / DEFAULT distance method as BO feasibility
(``roe_distance_bounds.propagated_rtn_trajectory``).

Examples
--------
  python plot_relative_trajectory.py \\
    --best figures/refine_orekit_Ck0.338_o1_gps_refine_r90_gps_best.json \\
    --out figures/rel_traj_gps.png

  python plot_relative_trajectory.py \\
    --csv figures/bayes_opt_roe_Ck0.338_o1_muos_screen_map180_muos.csv \\
    --metric-col C_kappa --interim \\
    --out figures/rel_traj_muos.png
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import MaxNLocator
from mpl_toolkits.mplot3d import Axes3D  # noqa: F401  (registers the 3d projection)

OPTIMIZER_DIR = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(OPTIMIZER_DIR))
sys.path.insert(0, str(Path(__file__).resolve().parent))

from cygnss_chief import _load_cyg_mean_chief  # noqa: E402
from roe_distance_bounds import (  # noqa: E402
  DEFAULT_DISTANCE_METHOD,
  DEFAULT_N_U,
  DistanceConstraints,
  propagated_rtn_trajectory,
)

FIG_DIR = Path(__file__).resolve().parent / "figures"
DIM_KEYS = ("delta_lambda_km", "delta_ex", "delta_ey", "delta_iy_km")


def _x_phys_from_row(row: dict) -> np.ndarray:
  return np.array([float(row[k]) for k in DIM_KEYS], dtype=float)


def load_design_from_best_json(path: Path) -> tuple[np.ndarray, dict]:
  row = json.loads(path.read_text())
  return _x_phys_from_row(row), row


def load_design_from_csv_best(
  path: Path,
  *,
  metric_col: str,
) -> tuple[np.ndarray, dict]:
  with path.open(newline="") as f:
    rows = list(csv.DictReader(f))
  if not rows:
    raise ValueError(f"Empty CSV: {path}")
  scored: list[tuple[float, dict]] = []
  for r in rows:
    raw = r.get(metric_col, "")
    if raw is None or str(raw).strip() == "":
      continue
    try:
      c = float(raw)
    except ValueError:
      continue
    if not np.isfinite(c):
      continue
    scored.append((c, r))
  if not scored:
    raise ValueError(f"No finite {metric_col} rows in {path}")
  scored.sort(key=lambda t: t[0], reverse=True)
  best = scored[0][1]
  return _x_phys_from_row(best), best


def _cycle_angle_rad(u_rad: np.ndarray) -> np.ndarray:
  """Argument of latitude relative to first sample, wrapped to [0, 2π)."""
  du = u_rad - u_rad[0]
  return np.mod(du, 2.0 * np.pi)


def plot_relative_trajectory(
  times_s: np.ndarray,
  rtn_km: np.ndarray,
  u_rad: np.ndarray,
  *,
  title: str,
  subtitle: str | None = None,
) -> plt.Figure:
  r, t, n = rtn_km[:, 0], rtn_km[:, 1], rtn_km[:, 2]
  dist = np.linalg.norm(rtn_km, axis=1)
  d_min = float(np.min(dist))
  d_max = float(np.max(dist))
  d_mean = float(np.mean(dist))
  u_cyc = _cycle_angle_rad(u_rad)
  # Sort by cycle angle for clean |Δr|(u) curve (propagation is already ordered).
  order = np.argsort(u_cyc)
  u_plot = u_cyc[order]
  dist_plot = dist[order]
  r_o, t_o, n_o = r[order], t[order], n[order]

  fig = plt.figure(figsize=(12.6, 13.2))
  gs = fig.add_gridspec(3, 1, height_ratios=[1.85, 1.0, 0.95], hspace=0.46)
  ax3d = fig.add_subplot(gs[0], projection="3d")
  ax_d = fig.add_subplot(gs[1])
  ax_comp = fig.add_subplot(gs[2])

  # Along-track, cross-track, radial. Equal scaling so the thin radial
  # motion is not stretched to the size of the cross-track ellipse.
  ax3d.plot(t_o, n_o, r_o, color="tab:blue", lw=2.0)
  ax3d.scatter(
    [t_o[0]], [n_o[0]], [r_o[0]],
    color="tab:green", s=40, depthshade=False, label="start",
  )
  ax3d.scatter(
    [t_o[-1]], [n_o[-1]], [r_o[-1]],
    color="tab:red", marker="x", s=50, depthshade=False, label="end",
  )
  # The chief is the origin of the Hill frame. A deputy parked far
  # down-track makes a long box; drawing that box at the usual zoom
  # overflows the axes and clips the loop, so the far case is drawn
  # smaller and with more margin.
  spans = np.array([
    float(np.ptp(t_o)), float(np.ptp(n_o)), float(np.ptp(r_o)),
  ])
  center = np.array([
    float(np.mean(t_o)), float(np.mean(n_o)), float(np.mean(r_o)),
  ])
  half = 0.5 * max(float(np.max(spans)), 1.0)
  include_origin = True
  far_chief = float(np.linalg.norm(center)) > half + 2.0
  if include_origin:
    ax3d.scatter(
      [0.0], [0.0], [0.0],
      color="0.15", s=22, depthshade=False, label="chief",
    )
  ax3d.set_xlabel("T [km]", labelpad=2)
  ax3d.set_ylabel("N [km]", labelpad=8)
  ax3d.set_zlabel("R [km]", labelpad=6)
  ax3d.set_title("Hill RTN, equal scale")
  ax3d.tick_params(labelsize=8, pad=3)
  ax3d.xaxis.set_major_locator(MaxNLocator(nbins=4))
  ax3d.yaxis.set_major_locator(MaxNLocator(nbins=5))
  ax3d.zaxis.set_major_locator(MaxNLocator(nbins=3))

  def _lims(series: np.ndarray, include_origin: bool) -> tuple[float, float]:
    lo = float(np.min(series))
    hi = float(np.max(series))
    if include_origin:
      lo = min(lo, 0.0)
      hi = max(hi, 0.0)
    span = max(hi - lo, 1.0)
    frac = 0.28 if far_chief else 0.18
    floor = 1.5 if far_chief else 0.8
    pad = max(frac * span, floor)
    return lo - pad, hi + pad

  t_lim, n_lim, r_lim = (
    _lims(t_o, include_origin),
    _lims(n_o, include_origin),
    _lims(r_o, include_origin),
  )
  ax3d.set_xlim(*t_lim)
  ax3d.set_ylim(*n_lim)
  ax3d.set_zlim(*r_lim)
  # One kilometre has the same length on T, N, and R. zoom only
  # changes how large that box is drawn; it does not stretch an axis.
  ax3d.set_box_aspect((
    t_lim[1] - t_lim[0],
    n_lim[1] - n_lim[0],
    r_lim[1] - r_lim[0],
  ), zoom=0.92 if far_chief else 1.55)
  # Above the along-track / cross-track plane, off the cross-track
  # axis, so the long flat ellipse is seen in plan rather than edge-on.
  ax3d.view_init(elev=32, azim=-58)
  ax3d.legend(loc="upper left", fontsize=8, framealpha=0.92)

  ax_d.plot(u_plot, dist_plot, color="0.15", lw=1.4)
  ax_d.axhline(d_min, color="tab:red", ls="--", lw=1.0, label=f"min = {d_min:.3f} km")
  ax_d.axhline(d_max, color="tab:orange", ls="--", lw=1.0, label=f"max = {d_max:.3f} km")
  ax_d.axhline(d_mean, color="tab:green", ls=":", lw=1.1, label=f"mean = {d_mean:.3f} km")
  ax_d.set_xlabel("Cycle angle u − u₀ [rad]")
  ax_d.set_ylabel("|Δr| [km]")
  ax_d.set_xlim(0.0, 2.0 * np.pi)
  ax_d.set_title(
    f"|Δr|(u)   min = {d_min:.3f} km   mean = {d_mean:.3f} km   max = {d_max:.3f} km"
  )
  ax_d.legend(loc="best", fontsize=9)
  ax_d.grid(True, alpha=0.3)

  ax_comp.plot(u_plot, r_o, color="tab:blue", lw=1.0, label="R")
  ax_comp.plot(u_plot, t_o, color="tab:orange", lw=1.0, label="T")
  ax_comp.plot(u_plot, n_o, color="tab:green", lw=1.0, label="N")
  ax_comp.set_xlabel("Cycle angle u − u₀ [rad]")
  ax_comp.set_ylabel("RTN [km]")
  ax_comp.set_xlim(0.0, 2.0 * np.pi)
  ax_comp.set_title("RTN components vs cycle angle")
  ax_comp.legend(loc="best", fontsize=8, ncol=3)
  ax_comp.grid(True, alpha=0.3)

  full_title = title
  if subtitle:
    full_title = f"{title}\n{subtitle}"
  fig.suptitle(full_title, fontsize=11)
  fig.subplots_adjust(top=0.90, bottom=0.05, left=0.07, right=0.96)
  return fig


def write_samples_csv(
  path: Path,
  times_s: np.ndarray,
  rtn_km: np.ndarray,
  u_rad: np.ndarray,
) -> None:
  dist = np.linalg.norm(rtn_km, axis=1)
  u_cyc = _cycle_angle_rad(u_rad)
  with path.open("w", newline="") as f:
    w = csv.writer(f)
    w.writerow(
      ["t_s", "u_rad", "u_cycle_rad", "R_km", "T_km", "N_km", "dR_km"]
    )
    for i in range(times_s.size):
      w.writerow(
        [
          f"{times_s[i]:.6f}",
          f"{u_rad[i]:.10f}",
          f"{u_cyc[i]:.10f}",
          f"{rtn_km[i, 0]:.8f}",
          f"{rtn_km[i, 1]:.8f}",
          f"{rtn_km[i, 2]:.8f}",
          f"{dist[i]:.8f}",
        ]
      )


def run_one(
  x_phys: np.ndarray,
  meta: dict,
  *,
  chief_sat: int,
  n_u: int,
  out_png: Path,
  out_csv: Path | None,
  label: str,
  interim: bool,
) -> dict:
  chief = _load_cyg_mean_chief(chief_sat)
  constraints = DistanceConstraints(
    a_m=float(chief.a),
    method=DEFAULT_DISTANCE_METHOD,
    chief=chief,
    n_u=n_u,
  )
  d_lo, d_hi = constraints.distance_range_km(x_phys)
  kw = constraints.roe_kwargs(x_phys)
  times, rtn, u_rad = propagated_rtn_trajectory(chief, n_u=n_u, **kw)
  dist = np.linalg.norm(rtn, axis=1)
  d_min = float(np.min(dist))
  d_max = float(np.max(dist))
  d_mean = float(np.mean(dist))

  de = float(np.hypot(x_phys[1], x_phys[2]))
  status = "INTERIM (current CSV best)" if interim else "final best"
  subtitle = (
    f"{label} · {status} · method={DEFAULT_DISTANCE_METHOD} · n_u={n_u}\n"
    f"δλ={x_phys[0]:+.4f} km,  δe=({x_phys[1]:+.6f},{x_phys[2]:+.6f}) "
    f"|δe|={de:.6f},  δi_y={x_phys[3]:+.4f} km"
  )
  C = ""
  for key in ("C_k0.25", "C_k0.25_o1", "C_kappa"):
    if key in meta and meta[key] not in (None, ""):
      C = meta[key]
      break
  if C != "":
    try:
      subtitle += f" · C={float(C):.4f}"
    except (TypeError, ValueError):
      pass

  title = f"Relative trajectory (one cycle) — {label}"
  fig = plot_relative_trajectory(
    times, rtn, u_rad, title=title, subtitle=subtitle
  )
  out_png.parent.mkdir(parents=True, exist_ok=True)
  fig.savefig(out_png, dpi=160)
  plt.close(fig)

  if out_csv is not None:
    write_samples_csv(out_csv, times, rtn, u_rad)

  return {
    "label": label,
    "interim": interim,
    "delta_lambda_km": float(x_phys[0]),
    "delta_ex": float(x_phys[1]),
    "delta_ey": float(x_phys[2]),
    "delta_iy_km": float(x_phys[3]),
    "delta_e": de,
    "d_min_km": d_min,
    "d_max_km": d_max,
    "d_mean_km": d_mean,
    "d_lo_check": d_lo,
    "d_hi_check": d_hi,
    "out_png": str(out_png),
    "out_csv": str(out_csv) if out_csv is not None else None,
  }


def main() -> None:
  p = argparse.ArgumentParser(description=__doc__)
  src = p.add_mutually_exclusive_group(required=True)
  src.add_argument("--best", type=Path, help="Best-design JSON from bayes_opt_roe")
  src.add_argument("--csv", type=Path, help="BO history CSV (use current best row)")
  p.add_argument("--metric-col", default="C_k0.25")
  p.add_argument("--out", type=Path, required=True, help="Output PNG path")
  p.add_argument(
    "--samples-csv",
    type=Path,
    default=None,
    help="Optional samples CSV (default: out with .csv suffix)",
  )
  p.add_argument("--no-samples-csv", action="store_true")
  p.add_argument("--chief-sat", type=int, default=2)
  p.add_argument("--n-u", type=int, default=DEFAULT_N_U)
  p.add_argument("--label", default=None, help="Figure label (default from path)")
  p.add_argument(
    "--interim",
    action="store_true",
    help="Mark figure/summary as interim (CSV mid-run best)",
  )
  args = p.parse_args()

  if args.best is not None:
    x_phys, meta = load_design_from_best_json(args.best)
    interim = bool(args.interim)
  else:
    # CSV mid-run best is always treated as interim unless a final JSON exists.
    x_phys, meta = load_design_from_csv_best(args.csv, metric_col=args.metric_col)
    interim = True

  label = args.label
  if label is None:
    stem = (args.best or args.csv).stem
    label = stem.replace("bayes_opt_roe_", "")

  out_csv = None
  if not args.no_samples_csv:
    out_csv = args.samples_csv
    if out_csv is None:
      out_csv = args.out.with_suffix(".csv")

  summary = run_one(
    x_phys,
    meta,
    chief_sat=args.chief_sat,
    n_u=args.n_u,
    out_png=args.out,
    out_csv=out_csv,
    label=label,
    interim=interim,
  )

  print(
    f"{summary['label']}: "
    f"δλ={summary['delta_lambda_km']:+.4f} km, "
    f"δe=({summary['delta_ex']:+.6f},{summary['delta_ey']:+.6f}), "
    f"δiy={summary['delta_iy_km']:+.4f} km"
  )
  print(
    f"  |Δr| min/mean/max = "
    f"{summary['d_min_km']:.4f} / {summary['d_mean_km']:.4f} / "
    f"{summary['d_max_km']:.4f} km"
    f"{'  [INTERIM]' if summary['interim'] else ''}"
  )
  print(f"  wrote {summary['out_png']}")
  if summary["out_csv"]:
    print(f"  wrote {summary['out_csv']}")
  if summary["d_min_km"] < 2.0:
    print(
      f"  WARNING: d_min={summary['d_min_km']:.3f} km is very small "
      "(<2 km) — formation may be too tight for ops."
    )


if __name__ == "__main__":
  main()
