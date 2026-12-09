#!/usr/bin/env python3
"""
Can the deputy resolve the chief's delay-Doppler ambiguity?

Each chief ambiguity pair (k, k') shares one chief delay and Doppler. The
deputy separates them only if its own delay or Doppler differs between the two
surface points by at least one DDM bin:

    D = max(|tau_d(k) - tau_d(k')| / delay_bin, |f_d(k) - f_d(k')| / doppler_bin) >= 1

For a sample of specular events of a refined design this script records the
fraction R of chief ambiguity pairs that are resolvable, plus candidate
geometric predictors, and reports how well each predictor separates
unresolvable events. It also plots the DDM of an unresolvable event with each
ambiguity pair marked resolvable / unresolvable.

Example::

    python ambiguity_resolvability.py \\
      --best ../formation_optimization/figures/refine_orekit_C20_80_gps_refine_nc155_cyg02_best.json \\
      --constellation GPS --chief-sat 2 --n-orbits 155 --n-events 1500
"""

from __future__ import annotations

import argparse
import csv
import os
import sys
import time
from pathlib import Path

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "4")

import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

from ddm_from_refined_design import (  # noqa: E402
    DEPUTY_DELAY_COLOR,
    DEPUTY_DOPPLER_COLOR,
    SIGNALS,
    _load_design,
    build_formation_events,
)
from delay_doppler_map import (  # noqa: E402
    A_GRS80,
    C_LIGHT,
    F_GRS80,
    _enu_basis,
    bistatic_delay_doppler,
    compute_delay_doppler_map,
    geodetic_to_ecef,
    plot_delay_doppler_map,
    refine_specular_point,
    union_extent_deg,
)
from specular_point import find_specular_point  # noqa: E402

# CYGNSS DDM bins
DELAY_BIN_CHIPS = 0.25
DOPPLER_BIN_HZ = 500.0


def _doppler_gradient_en(sp, enu, tx, tv, rx, rv, carrier_hz) -> np.ndarray:
    """Doppler gradient [Hz/m] in the (east, north) tangent plane at ``sp``."""
    h = 10.0
    pts = sp + h * np.array([enu[0], -enu[0], enu[1], -enu[1]])
    _, f = bistatic_delay_doppler(pts, tx, tv, rx, rv, carrier_hz)
    return np.array([f[0] - f[1], f[2] - f[3]]) / (2 * h)


def path_curvature_along(x_s, lat_rad, enu, e3, tx, rx) -> float:
    """
    Second derivative [1/m] of the bistatic path |x-tx| + |x-rx| along the GRS80
    surface in tangent direction ``e3`` at the specular point ``x_s``.
    """
    u_t = (x_s - tx) / np.linalg.norm(x_s - tx)
    u_r = (x_s - rx) / np.linalg.norm(x_s - rx)
    e2 = F_GRS80 * (2.0 - F_GRS80)
    w = 1.0 - e2 * np.sin(lat_rad) ** 2
    n_rad = A_GRS80 / np.sqrt(w)
    m_rad = A_GRS80 * (1.0 - e2) / w**1.5
    k_surf = (e3 @ enu[0]) ** 2 / n_rad + (e3 @ enu[1]) ** 2 / m_rad
    cos_i = -(enu[2] @ u_r)
    return float((1 - (u_t @ e3) ** 2) / np.linalg.norm(x_s - tx)
                 + (1 - (u_r @ e3) ** 2) / np.linalg.norm(x_s - rx) + 2.0 * cos_i * k_surf)


def kappa_from_geometry(sigma: float, h_e: float, chip_m: float) -> float:
    """kappa = sigma / sqrt(delta_tau * h_e), delta_tau = one delay bin [m]."""
    return float(sigma / np.sqrt(DELAY_BIN_CHIPS * chip_m * h_e))


def kappa_model_R(kappa, n_rings: int = 6) -> np.ndarray:
    """
    Resolvable fraction predicted from kappa alone, for rings at 2, 4, ... 2*n_rings
    delay bins and pairs spread uniformly in Doppler across each ring.
    """
    m = np.arange(1, n_rings + 1)
    k = np.atleast_1d(np.asarray(kappa, dtype=float))[:, None]
    frac = np.sqrt(np.clip(1.0 - 1.0 / (16.0 * m * k**2), 0.0, None))
    return (np.sqrt(m) * frac).sum(axis=1) / np.sqrt(m).sum()


def analyse_event(states, carrier_hz, chip_rate_hz, delay_step, doppler_step):
    """Return (metrics dict, chief map, deputy map-free pair arrays)."""
    tx, tv, rx, rv, dp, dv = states
    chip_m = C_LIGHT / chip_rate_hz
    ddm = compute_delay_doppler_map(tx, tv, rx, rv, carrier_hz=carrier_hz, chip_rate_hz=chip_rate_hz,
                                    delay_step_chips=delay_step, doppler_step_hz=doppler_step,
                                    n_grid=31, n_azimuth=1440)
    a = ddm.ambiguity
    labels = list(a.labels)
    pts = geodetic_to_ecef(np.deg2rad(a.lat_deg), np.deg2rad(a.lon_deg))
    path_d, f_d = bistatic_delay_doppler(pts, tx, tv, dp, dv, carrier_hz)
    idx = {lab: i for i, lab in enumerate(labels)}
    pairs = [(idx[k], idx[k + "'"]) for k in labels if not k.endswith("'") and k + "'" in idx]
    if not pairs:
        return None
    i, j = np.array(pairs).T
    d_tau = np.abs(path_d[i] - path_d[j]) / chip_m
    d_f = np.abs(f_d[i] - f_d[j])
    D = np.maximum(d_tau / DELAY_BIN_CHIPS, d_f / DOPPLER_BIN_HZ)
    ring = a.delay_chips[i]

    sp_c = ddm.specular.position_ecef_m
    sp_d = refine_specular_point(dp, tx, find_specular_point(dp, tx)).position_ecef_m
    enu = _enu_basis(ddm.specular.latitude_rad, ddm.specular.longitude_rad)
    g_c = _doppler_gradient_en(sp_c, enu, tx, tv, rx, rv, carrier_hz)
    g_d = _doppler_gradient_en(sp_c, enu, tx, tv, dp, dv, carrier_hz)
    g_hat = g_c / np.linalg.norm(g_c)
    e_hat = np.array([-g_hat[1], g_hat[0]])  # along chief iso-Doppler lines
    off = enu[:2] @ (sp_d - sp_c)
    base = enu @ (dp - rx)
    sep_dir = enu[:2] @ (pts[j] - pts[i]).T  # (2, n_pairs)
    sep_dir /= np.linalg.norm(sep_dir, axis=0, keepdims=True)
    rot = np.degrees(np.arccos(np.clip(abs(g_c @ g_d) / np.linalg.norm(g_c) / np.linalg.norm(g_d), -1, 1)))
    # Transmitter-to-receiver direction on the surface, compared with the Doppler-gradient axis.
    t_hat = enu[:2] @ (rx - tx)
    t_hat /= np.linalg.norm(t_hat)
    axis_misalign = np.degrees(np.arccos(np.clip(abs(t_hat @ g_hat), 0, 1)))
    # Angle of the deputy out of the plane through the chief, the specular point, and the iso-Doppler direction.
    g3 = g_hat[0] * enu[0] + g_hat[1] * enu[1]
    n_dop = np.cross(rx - sp_c, g3)
    n_dop /= np.linalg.norm(n_dop)
    rel = (dp - rx) / np.linalg.norm(dp - rx)
    phi_dop = np.degrees(abs(np.arcsin(np.clip(rel @ n_dop, -1, 1))))
    # Deputy delay / Doppler slope along the chief iso-Doppler direction at the chief SP.
    e3 = e_hat[0] * enu[0] + e_hat[1] * enu[1]
    h = 100.0
    p_e, f_e = bistatic_delay_doppler(np.array([sp_c + h * e3, sp_c - h * e3]), tx, tv, dp, dv, carrier_hz)
    dtau_ds = abs(p_e[0] - p_e[1]) / (2 * h) / chip_m * 1e3  # chip/km
    df_ds = abs(f_e[0] - f_e[1]) / (2 * h) * 1e3  # Hz/km
    # Closed form of dtau_ds. The chief path gradient vanishes at its SP, so the deputy delay gradient
    # there is the difference of the two receivers' unit look vectors to that SP; to first order this is
    # the baseline component normal to the chief line of sight, divided by the Rx-SP range.
    rho = np.linalg.norm(sp_c - rx)
    u_c = (sp_c - rx) / rho
    u_d = (sp_c - dp) / np.linalg.norm(sp_c - dp)
    sigma = abs((u_d - u_c) @ e3)
    slope_exact = sigma / chip_m * 1e3
    h_e = path_curvature_along(sp_c, ddm.specular.latitude_rad, enu, e3, tx, rx)
    b_perp = (dp - rx) - ((dp - rx) @ u_c) * u_c
    b_e = abs(b_perp @ e3)
    m = dict(
        n_pairs=len(pairs),
        R=float(np.mean(D >= 1.0)),
        R_inner=float(np.mean(D[ring <= 1.0 + 1e-9] >= 1.0)) if np.any(ring <= 1.0 + 1e-9) else np.nan,
        D_median=float(np.median(D)),
        baseline_km=float(np.linalg.norm(dp - rx) / 1e3),
        baseline_horiz_km=float(np.linalg.norm(base[:2]) / 1e3),
        baseline_up_km=float(base[2] / 1e3),
        sp_sep_km=float(np.linalg.norm(sp_d - sp_c) / 1e3),
        sp_off_along_grad_km=float(abs(off @ g_hat) / 1e3),
        sp_off_across_grad_km=float(abs(off @ e_hat) / 1e3),
        sp_off_angle_deg=float(np.degrees(np.arctan2(abs(off @ e_hat), abs(off @ g_hat)))),
        baseline_across_grad_km=float(abs(base[:2] @ e_hat) / 1e3),
        doppler_rotation_deg=float(rot),
        phi_doppler_plane_deg=float(phi_dop),
        scatter_vs_doppler_axis_deg=float(axis_misalign),
        dep_delay_slope_chip_per_km=float(dtau_ds),
        dep_doppler_slope_hz_per_km=float(df_ds),
        dep_bins_per_km=float(max(dtau_ds / DELAY_BIN_CHIPS, df_ds / DOPPLER_BIN_HZ)),
        baseline_isodoppler_km=float(b_e / 1e3),
        rx_sp_range_km=float(rho / 1e3),
        delay_slope_closed_form=float(slope_exact),
        sigma=float(sigma),
        h_e_per_km=float(h_e * 1e3),
        kappa=kappa_from_geometry(sigma, h_e, chip_m),
        chief_doppler_grad_hz_per_km=float(np.linalg.norm(g_c) * 1e3),
        tx_sp_range_km=float(np.linalg.norm(sp_c - tx) / 1e3),
        pair_dir_vs_isodoppler_deg=float(np.degrees(np.median(np.arccos(np.clip(np.abs(e_hat @ sep_dir), 0, 1))))),
        incidence_deg=float(np.degrees(ddm.specular.rx_incidence_rad)),
    )
    return m, ddm, (pts, i, j, D)


def _auc(score: np.ndarray, positive: np.ndarray) -> float:
    """P(score of a positive > score of a negative); ties count 1/2."""
    from scipy.stats import rankdata

    r = rankdata(score)
    n_p, n_n = positive.sum(), (~positive).sum()
    return float((r[positive].sum() - n_p * (n_p + 1) / 2) / (n_p * n_n))


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--best", type=Path, required=True)
    ap.add_argument("--constellation", default="GPS")
    ap.add_argument("--chief-sat", type=int, default=2)
    ap.add_argument("--n-orbits", type=float, default=155.0)
    ap.add_argument("--n-events", type=int, default=1500)
    ap.add_argument("--max-incidence-deg", type=float, default=60.0,
                    help="only score events with chief incidence ≤ this (CYGNSS-like default 60)")
    ap.add_argument("--unresolvable-R", type=float, default=0.75,
                    help="event counts as unresolvable when fewer than this fraction of pairs are resolvable")
    ap.add_argument("--delay-step-chips", type=float, default=0.5)
    ap.add_argument("--doppler-step-hz", type=float, default=500.0)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--tag", default="")
    args = ap.parse_args()

    name = args.constellation
    if name not in SIGNALS:
        sys.exit(f"No signal model for {name!r} in ddm_from_refined_design.SIGNALS (have {', '.join(SIGNALS)})")
    carrier_hz, chip_rate_hz, sig_label = SIGNALS[name]
    fe = build_formation_events(_load_design(args.best), name, args.chief_sat, args.n_orbits)
    rng = np.random.default_rng(args.seed)
    cand = np.flatnonzero(np.isfinite(fe.inc) & (fe.inc <= args.max_incidence_deg))
    order = rng.permutation(cand)

    rows, first_bad, n_no_pairs = [], None, 0
    t0 = time.perf_counter()
    for n, mi in enumerate(order[: args.n_events]):
        out = analyse_event(fe.ecef_states(mi), carrier_hz, chip_rate_hz,
                            args.delay_step_chips, args.doppler_step_hz)
        if out is None:
            n_no_pairs += 1
            continue
        m = out[0]
        m.update(event=int(mi), t_s=float(fe.times[fe.ep[mi]]), tx=fe.tx.satellite_names[fe.txi[mi]])
        rows.append(m)
        if first_bad is None and m["R"] < args.unresolvable_R:
            first_bad = m
            print(f"  first unresolvable event after checking {n + 1}: event {mi}, "
                  f"R={m['R']:.2f}, baseline {m['baseline_km']:.1f} km", flush=True)
        if (n + 1) % 250 == 0:
            print(f"  {n + 1} events ({time.perf_counter() - t0:.0f} s)", flush=True)

    keys = [k for k in rows[0] if k not in ("event", "tx")]
    tag = f"_{args.tag}" if args.tag else ""
    out_dir = HERE / "figures"
    out_dir.mkdir(exist_ok=True)
    csv_path = out_dir / f"ambiguity_resolvability_cyg{args.chief_sat:02d}_{name.lower()}{tag}.csv"
    with csv_path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    arr = {k: np.array([r[k] for r in rows], dtype=float) for k in keys}
    R = arr["R"]
    bad = R < args.unresolvable_R
    print(f"\n{len(rows)} events: {bad.sum()} unresolvable (R < {args.unresolvable_R:g}), "
          f"median R {np.median(R):.2f}")
    if n_no_pairs:
        # Weak chief Doppler gradient (e.g. LEO Tx term cancelling the Rx term): rings are not split into pairs.
        print(f"  {n_no_pairs} further events had no ambiguity pairs and are excluded")
    from scipy.stats import spearmanr

    print("\nPredictor                     Spearman(R)   AUC for unresolvable (low value => unresolvable)")
    preds = ["baseline_km", "baseline_horiz_km", "baseline_up_km", "baseline_across_grad_km",
             "sp_sep_km", "sp_off_along_grad_km", "sp_off_across_grad_km", "sp_off_angle_deg",
             "doppler_rotation_deg", "phi_doppler_plane_deg", "scatter_vs_doppler_axis_deg", "incidence_deg",
             "dep_delay_slope_chip_per_km", "dep_doppler_slope_hz_per_km", "dep_bins_per_km",
             "baseline_isodoppler_km", "delay_slope_closed_form", "kappa", "chief_doppler_grad_hz_per_km",
             "tx_sp_range_km"]
    ranking = []
    for p in preds:
        rho = spearmanr(arr[p], R).statistic
        auc = _auc(-arr[p], bad) if 0 < bad.sum() < bad.size else np.nan
        ranking.append((p, rho, auc))
        print(f"  {p:28s} {rho:+.3f}        {auc:.3f}")
    print(f"\nk-k' separation direction vs chief iso-Doppler direction: median "
          f"{np.median(arr['pair_dir_vs_isodoppler_deg']):.1f}°")

    best_p = max(ranking, key=lambda t: t[2] if np.isfinite(t[2]) else -1)[0]
    x = arr[best_p]
    thr = np.unique(x)
    youden = [(np.mean(x[bad] < t) - np.mean(x[~bad] < t), t) for t in thr]
    j_best, t_best = max(youden)
    print(f"Best single predictor: {best_p}; threshold {t_best:.4g} "
          f"(flags {np.mean(x[bad] < t_best):.0%} of unresolvable, {np.mean(x[~bad] < t_best):.0%} of resolvable)")
    kap = arr["kappa"]
    for t in (0.20, 0.233, 0.25, 0.30):
        print(f"  kappa < {t:.3f}: flags {np.sum(bad & (kap < t))}/{bad.sum()} unresolvable, "
              f"{np.sum(~bad & (kap < t))}/{(~bad).sum()} resolvable")

    fig, axs = plt.subplots(1, 2, figsize=(11, 4.5))
    for ax, p in zip(axs, ("kappa", "baseline_km")):
        ax.scatter(arr[p], R, s=6, c=np.where(bad, "tab:red", "tab:blue"), alpha=0.6)
        ax.set_xlabel(p)
        ax.set_ylabel("R = fraction of resolvable ambiguity pairs")
        ax.grid(alpha=0.3)
    axs[0].set_xscale("log")
    kk = np.geomspace(max(kap.min(), 1e-3), kap.max(), 400)
    axs[0].plot(kk, kappa_model_R(kk), "k-", lw=1.2, label="model R(κ)")
    axs[0].axvline(0.25, color="k", ls="--", lw=1, label="κ = 0.25")
    axs[0].legend()
    fig.suptitle(f"CYG{args.chief_sat:02d} + deputy / {name}: deputy resolvability of chief ambiguity pairs "
                 f"({DELAY_BIN_CHIPS:g} chip / {DOPPLER_BIN_HZ:g} Hz bins)")
    fig.tight_layout()
    sc_path = out_dir / f"ambiguity_resolvability_cyg{args.chief_sat:02d}_{name.lower()}{tag}.png"
    fig.savefig(sc_path, dpi=150)
    plt.close(fig)
    print(f"Saved {csv_path}\nSaved {sc_path}")

    examples = {"unresolvable": min(rows, key=lambda r: r["R"]),
                "resolvable": max(rows, key=lambda r: (r["R"], -r["baseline_km"]))}
    for lab, r in examples.items():
        st = fe.ecef_states(r["event"])
        _, ddm_c, (pts, i, j, D) = analyse_event(st, carrier_hz, chip_rate_hz,
                                                 args.delay_step_chips, args.doppler_step_hz)
        sig = dict(carrier_hz=carrier_hz, chip_rate_hz=chip_rate_hz,
                   delay_step_chips=args.delay_step_chips, doppler_step_hz=args.doppler_step_hz)
        ddm_d = compute_delay_doppler_map(st[0], st[1], st[4], st[5], **sig)
        ext = union_extent_deg(ddm_c, ddm_d)
        ddm_c = compute_delay_doppler_map(st[0], st[1], st[2], st[3], extent_deg=ext, **sig)
        ddm_d = compute_delay_doppler_map(st[0], st[1], st[4], st[5], extent_deg=ext, **sig)
        _, ax = plt.subplots(figsize=(8, 7.5))
        plot_delay_doppler_map(ddm_c, ax=ax, name="Chief", show_points=False)
        plot_delay_doppler_map(ddm_d, ax=ax, name="Deputy", show_points=False,
                               delay_color=DEPUTY_DELAY_COLOR, doppler_color=DEPUTY_DOPPLER_COLOR)
        a = ddm_c.ambiguity
        for ok, col, txt in ((D >= 1, "lime", "resolvable pair"), (D < 1, "k", "unresolvable pair")):
            sel = np.concatenate([i[ok], j[ok]])
            ax.plot(a.lon_deg[sel], a.lat_deg[sel], "o", mfc=col, mec="k", ms=5, zorder=7, label=txt)
        ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.12), ncol=2, fontsize=8)
        utc = r["t_s"]
        ax.set_title(f"{lab}: CYG{args.chief_sat:02d} + deputy / {r['tx']}, t = {utc / 86400:.3f} d\n"
                     f"baseline {r['baseline_km']:.1f} km, "
                     f"σ = {r['sigma']:.2e}, κ = {r['kappa']:.3f}\n"
                     f"R = {r['R']:.2f} ({r['n_pairs']} pairs), {sig_label}", fontweight="bold", fontsize=10)
        p = out_dir / f"ddm_cyg{args.chief_sat:02d}_{name.lower()}_{lab}{tag}.png"
        plt.savefig(p, dpi=150, bbox_inches="tight")
        plt.close()
        print(f"Saved {p}  (event {r['event']}, R={r['R']:.2f})")


if __name__ == "__main__":
    main()
