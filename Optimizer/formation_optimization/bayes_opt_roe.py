#!/usr/bin/env python3
"""
Bayesian optimization of free J2-invariant ROEs for SigDDGI compliance.

Design variables (δa = δi_x = 0):
    x = (δλ [km], δe_x [-], δe_y [-], δi_y [km])

Objective (maximized):
    C = fraction of viable speculars with σ ≥ σ(R),
    where R is the resolved-pair fraction requested with ``--r-cut`` and
    σ = |ê·(û_d − û_c)| / sqrt(δτ h_e). δτ is that constellation's delay bin.

Surrogate:
    Constant-mean GP, Matérn-5/2 kernel with ARD lengthscales,
    tiny fixed nugget (deterministic black box).

Constellations:
    Pass one or more names (e.g. ["MUOS"] or ["MUOS", "Galileo"]).
    Specular catalogs are built once per constellation and pooled when scoring;
    concurrent Tx/speculars are never averaged — each viable specular is one sample.

Examples::

    python bayes_opt_roe.py --constellations MUOS
    python bayes_opt_roe.py --constellations MUOS Galileo --n-init 24 --n-iter 60
"""

from __future__ import annotations

import argparse
import csv
import json
import multiprocessing as mp
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
import numpy as np
from scipy.optimize import minimize
from scipy.stats import norm

OPTIMIZER_DIR = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(OPTIMIZER_DIR))
sys.path.insert(0, str(Path(__file__).resolve().parent))

from j2_roe_core import MU_EARTH  # noqa: E402
from cygnss_chief import add_chief_arguments, chief_label, load_chief  # noqa: E402
from repeating_track import format_window, window_for_chief  # noqa: E402
from specular_catalog import (  # noqa: E402
    N_ORBITS,
    SAMPLE_DT_S,
    SpecularCatalog,
    _build_specular_catalog,
    _dyn_times,
    _run_angle_case_with_catalog,
)
from roe_design import _delta0  # noqa: E402
from roe_distance_bounds import (  # noqa: E402
  DEFAULT_DISTANCE_METHOD,
  DEFAULT_R_MAX_KM,
  DEFAULT_R_MIN_KM,
  DistanceConstraints,
  NoDistanceConstraints,
  draw_feasible_in_envelope,
  format_bounds_report,
  sample_feasible_init,
  sampling_envelope_phys,
)
from tx_constellation_propagator import TxConstellationPropagator  # noqa: E402
from signal_models import (  # noqa: E402
    MAX_INCIDENCE_DEG,
    OVERLAP_ALPHA,
    delay_bin_m,
    outer_ring_path_m,
    sigma_for_resolvable_fraction,
)

FIG_DIR = Path(__file__).resolve().parent / "figures"

# Per-start colors (bar chart, scatter, and solution markers share this palette).
START_PALETTE = [
    "cyan", "lime", "magenta", "orange", "deepskyblue", "yellow", "red", "purple",
]

# Legacy placeholder; scripts compute bounds from chief SMA at runtime.
BOUNDS_PHYS = np.array(
    [
        [0.0, 100.0],
        [0.0, 0.01],
        [0.0, 0.01],
        [0.0, 100.0],
    ],
    dtype=float,
)
DIM_NAMES = ("delta_lambda_km", "delta_ex", "delta_ey", "delta_iy_km")


# ---------------------------------------------------------------------------
# Geometry / evaluation
# ---------------------------------------------------------------------------


@dataclass
class EvalResult:
    x_phys: np.ndarray
    C_band: float
    n_viable: int
    C_kappa: float = float("nan")
    by_constellation: dict[str, dict[str, float]] = field(default_factory=dict)
    acq: str = ""
    ei: float = float("nan")


class MultiConstellationScorer:
    """
    Hold one specular catalog per transmitter constellation and score ROEs.

    Pooling rule: concatenate σ from every viable specular across all
    constellations (no same-epoch averaging). ``C_kappa`` is that compliance;
    the stored name is the one already written in result files.
    """

    def __init__(
        self,
        chief,
        constellation_names: list[str],
        *,
        n_orbits: float = N_ORBITS,
        sample_dt_s: float = SAMPLE_DT_S,
        sigma_min: float,
        max_incidence_deg: float = MAX_INCIDENCE_DEG,
        overlap_alpha: float | None = OVERLAP_ALPHA,
    ) -> None:
        self.chief = chief
        self.a = float(chief.a)
        self.period = 2.0 * np.pi * np.sqrt(self.a**3 / MU_EARTH)
        self.t_final = float(n_orbits) * self.period
        self.sample_dt_s = float(sample_dt_s)
        self.sigma_min = float(sigma_min)
        self.kappa_min = self.sigma_min
        self.max_incidence_rad = float(np.deg2rad(max_incidence_deg))
        self.overlap_alpha = None if overlap_alpha is None else float(overlap_alpha)
        self.names = [n.strip() for n in constellation_names]
        self.delay_bin_m: dict[str, float | None] = {
            n: delay_bin_m(n) for n in self.names
        }
        self.outer_ring_path_m: dict[str, float | None] = {
            n: (outer_ring_path_m(n) if self.overlap_alpha is not None else None)
            for n in self.names
        }
        self.catalogs: dict[str, SpecularCatalog] = {}
        self._tx: dict[str, TxConstellationPropagator] = {}
        # Shared time grid / DynTimes for all catalogs (ROE-independent).
        self._dyn_times: np.ndarray | None = None

        for name in self.names:
            print(f"Building specular catalog for {name}...", flush=True)
            tx = TxConstellationPropagator.from_socrates(name)
            self._tx[name] = tx
            cat = _build_specular_catalog(
                chief, tx, self.t_final, self.sample_dt_s, self.period,
                with_kappa=True,
                max_incidence_rad=self.max_incidence_rad,
            )
            ov = ""
            if self.overlap_alpha is not None:
                ov = (
                    f", overlap α={self.overlap_alpha:g}"
                    f" × {self.outer_ring_path_m[name]:.1f} m path"
                )
            print(f"  {name}: delay bin {self.delay_bin_m[name]:.3f} m, "
                  f"median h_e {np.median(cat.event_h_e) * 1e3:.2e} 1/km, "
                  f"σ≥{self.sigma_min:.4f}, inc≤{max_incidence_deg:g}°{ov}", flush=True)
            self.catalogs[name] = cat
            if self._dyn_times is None:
                self._dyn_times = _dyn_times(cat.times_s)
            print(
                f"  {name}: epochs={cat.times_s.size}, viable={cat.n_viable}, "
                f"los_rejects={cat.n_los_fail}",
                flush=True,
            )

    def evaluate(self, x_phys: np.ndarray) -> EvalResult:
        x = np.asarray(x_phys, dtype=float).reshape(4)
        delta = _delta0(
            self.a,
            dlambda_m=float(x[0]) * 1000.0,
            dex=float(x[1]),
            dey=float(x[2]),
            diy_m=float(x[3]) * 1000.0,
        )
        kappa_parts: list[np.ndarray] = []
        by_c: dict[str, dict[str, float]] = {}
        for name, cat in self.catalogs.items():
            run = _run_angle_case_with_catalog(
                self.chief,
                delta,
                cat,
                self.t_final,
                self.sample_dt_s,
                label=name,
                dof_value=float("nan"),
                dyn_times=self._dyn_times,
                delay_bin_m=self.delay_bin_m[name],
                outer_ring_path_m=self.outer_ring_path_m[name],
                overlap_alpha=self.overlap_alpha,
            )
            kap = run.kappa_all
            if kap is not None and kap.size:
                kappa_parts.append(kap)
            by_c[name] = self._stats(kap)

        kap_arr = np.concatenate(kappa_parts) if kappa_parts else None
        stats = self._stats(kap_arr)
        return EvalResult(
            x_phys=x.copy(),
            C_band=stats["C_band"],
            n_viable=int(stats["n_viable"]),
            C_kappa=stats["C_kappa"],
            by_constellation=by_c,
        )

    def _stats(self, sigma: np.ndarray | None) -> dict[str, float]:
        if sigma is not None and sigma.size:
            # NaN σ (failed overlap gate) counts as not resolved.
            c_sigma = float(np.mean(np.nan_to_num(sigma, nan=-1.0) >= self.sigma_min))
            n_viable = float(sigma.size)
        else:
            c_sigma = float("nan")
            n_viable = 0.0
        return {"C_band": c_sigma, "n_viable": n_viable, "C_kappa": c_sigma}


def _band(args: argparse.Namespace) -> str:
    """Objective tag used in file names and the C column key."""
    band = f"r{args.r_cut:g}"
    ov = getattr(args, "overlap_alpha", None)
    if ov is not None:
        band = f"{band}_o{float(ov):g}"
    return band


def _c_label(args: argparse.Namespace) -> str:
    """LaTeX label of the objective."""
    label = rf"$C = P(R(\sigma) \geq {args.r_cut:g}$"
    ov = getattr(args, "overlap_alpha", None)
    if ov is not None:
        label += rf",\;\alpha\le{float(ov):g}"
    return label + ")$"


# ---------------------------------------------------------------------------
# GP surrogate: constant mean + Matérn-5/2 ARD
# ---------------------------------------------------------------------------


def _to_unit(x_phys: np.ndarray, bounds: np.ndarray) -> np.ndarray:
    x = np.atleast_2d(np.asarray(x_phys, dtype=float))
    return (x - bounds[:, 0]) / (bounds[:, 1] - bounds[:, 0])


def _from_unit(x_unit: np.ndarray, bounds: np.ndarray) -> np.ndarray:
    u = np.atleast_2d(np.asarray(x_unit, dtype=float))
    return bounds[:, 0] + u * (bounds[:, 1] - bounds[:, 0])


def distinct_solution_indices(
    history: list[EvalResult],
    envelope_phys: np.ndarray,
    *,
    c_tol: float = 0.005,
    min_sep_unit: float = 0.12,
    max_solutions: int = 10,
) -> list[int]:
    """
    Diverse near-optimal designs: within ``c_tol`` of the best C, at least
    ``min_sep_unit`` apart in envelope-normalized coordinates (L2).
    """
    cs = np.array([h.C_band for h in history], dtype=float)
    finite = np.isfinite(cs)
    if not np.any(finite):
        return []
    c_star = float(np.max(cs[finite]))
    c_floor = c_star - float(c_tol)
    order = np.argsort(-cs)
    X_unit = _to_unit(np.vstack([h.x_phys for h in history]), envelope_phys)
    selected: list[int] = []
    for i in order:
        if not finite[i] or cs[i] < c_floor:
            continue
        u = X_unit[i]
        if any(np.linalg.norm(u - X_unit[j]) < min_sep_unit for j in selected):
            continue
        selected.append(int(i))
        if len(selected) >= max_solutions:
            break
    return selected


def per_start_best_indices(rows: list[dict], c_key: str) -> list[int]:
    """Global row index of the best evaluation from each independent start."""
    best: dict[int, tuple[float, int]] = {}
    for i, r in enumerate(rows):
        if "start_idx" not in r:
            continue
        si = int(r["start_idx"])
        c = float(r[c_key])
        if si not in best or c > best[si][0]:
            best[si] = (c, i)
    return [best[si][1] for si in sorted(best)]


def marked_solution_indices(
    history: list[EvalResult],
    rows: list[dict],
    envelope_phys: np.ndarray,
    *,
    c_key: str,
    start_seeds: list[int] | None,
    c_tol: float,
    min_sep_unit: float,
    max_solutions: int,
) -> list[int]:
    """
    Indices to mark on the λ–i_y plot.

    Multi-start: one marker per start (even if basins overlap).
    Single-start: all near-optimal points within ``c_tol`` of the best (no min_sep).
    """
    if start_seeds is not None and "start_idx" in rows[0]:
        return per_start_best_indices(rows, c_key)
    return distinct_solution_indices(
        history,
        envelope_phys,
        c_tol=c_tol,
        min_sep_unit=0.0,
        max_solutions=max_solutions,
    )


def _marker_label(rows: list[dict], idx: int, rank: int, start_seeds: list[int] | None) -> str:
    if start_seeds is not None and "start_idx" in rows[idx]:
        return str(rows[idx]["start_idx"])
    return str(rank)


_ANNOT_OFFSETS = (
    (4, 4), (4, -10), (-14, 4), (-14, -10),
    (10, 0), (-10, 0), (0, 10), (0, -10),
    (8, 8), (-8, -8), (8, -8), (-8, 8),
)


def matern52_ard(X1: np.ndarray, X2: np.ndarray, lengthscales: np.ndarray) -> np.ndarray:
    """Matérn-5/2 correlation with per-dimension lengthscales (on unit cube)."""
    ell = np.asarray(lengthscales, dtype=float).reshape(1, 1, -1)
    d = (X1[:, None, :] - X2[None, :, :]) / ell
    r = np.sqrt(np.sum(d * d, axis=-1) + 1e-24)
    sqrt5 = np.sqrt(5.0)
    return (1.0 + sqrt5 * r + 5.0 / 3.0 * r * r) * np.exp(-sqrt5 * r)


@dataclass
class FittedGP:
    X_unit: np.ndarray
    y: np.ndarray
    mean: float
    signal_var: float
    lengthscales: np.ndarray
    nugget: float
    alpha: np.ndarray  # K^{-1} (y - mean)
    L: np.ndarray  # chol(K)

    def predict(self, X_star_unit: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        Xs = np.atleast_2d(np.asarray(X_star_unit, dtype=float))
        Ks = self.signal_var * matern52_ard(Xs, self.X_unit, self.lengthscales)
        mu = self.mean + Ks @ self.alpha
        v = np.linalg.solve(self.L, Ks.T)
        var = self.signal_var * (
            1.0 + self.nugget / max(self.signal_var, 1e-30) - np.sum(v * v, axis=0)
        )
        var = np.maximum(var, 1e-12)
        return mu, var


def fit_gp(
    X_unit: np.ndarray,
    y: np.ndarray,
    *,
    nugget: float = 1e-6,
) -> FittedGP:
    """
    Fit constant-mean Matérn-5/2 ARD GP by maximizing log marginal likelihood.

    Hyperparameters (in log space): signal variance, 4 lengthscales.
    Mean is concentrated out analytically (GLS / ordinary kriging).
    """
    X = np.asarray(X_unit, dtype=float)
    y = np.asarray(y, dtype=float).ravel()
    n, d = X.shape
    assert d == 4

    # θ = [log σ_f², log ℓ0, ..., log ℓ3]
    # Lengthscales on unit cube: start near 0.3
    theta0 = np.array([np.log(max(np.var(y), 1e-6)), *[np.log(0.3)] * d], dtype=float)

    def unpack(theta: np.ndarray) -> tuple[float, np.ndarray]:
        # C ∈ [0, 1]; unbounded σ_f² lets 1ᵀK⁻¹1 underflow to zero.
        sf2 = float(np.exp(np.clip(theta[0], np.log(1e-8), np.log(1e2))))
        ell = np.exp(theta[1:])
        # Keep lengthscales in a sane band on the unit cube.
        ell = np.clip(ell, 1e-2, 2.0)
        return sf2, ell

    def nll(theta: np.ndarray) -> float:
        sf2, ell = unpack(theta)
        K = sf2 * matern52_ard(X, X, ell) + (nugget + 1e-10) * np.eye(n)
        try:
            L = np.linalg.cholesky(K)
        except np.linalg.LinAlgError:
            return 1e12
        # Ordinary kriging mean: μ = (1ᵀ K⁻¹ y) / (1ᵀ K⁻¹ 1)
        ones = np.ones(n)
        Ki_y = np.linalg.solve(L.T, np.linalg.solve(L, y))
        Ki_1 = np.linalg.solve(L.T, np.linalg.solve(L, ones))
        denom = float(ones @ Ki_1)
        if not np.isfinite(denom) or denom <= 0.0:
            return 1e12
        mu = float(ones @ Ki_y) / denom
        resid = y - mu
        alpha = np.linalg.solve(L.T, np.linalg.solve(L, resid))
        logdet = 2.0 * float(np.sum(np.log(np.diag(L))))
        val = 0.5 * (float(resid @ alpha) + logdet + n * np.log(2.0 * np.pi))
        return val if np.isfinite(val) else 1e12

    res = minimize(nll, theta0, method="L-BFGS-B")
    sf2, ell = unpack(res.x if res.success else theta0)
    K = sf2 * matern52_ard(X, X, ell) + (nugget + 1e-10) * np.eye(n)
    L = np.linalg.cholesky(K)
    ones = np.ones(n)
    Ki_y = np.linalg.solve(L.T, np.linalg.solve(L, y))
    Ki_1 = np.linalg.solve(L.T, np.linalg.solve(L, ones))
    mu = float(ones @ Ki_y) / float(ones @ Ki_1)
    alpha = np.linalg.solve(L.T, np.linalg.solve(L, y - mu))
    return FittedGP(
        X_unit=X,
        y=y,
        mean=mu,
        signal_var=sf2,
        lengthscales=ell,
        nugget=nugget,
        alpha=alpha,
        L=L,
    )


def expected_improvement(
    mu: np.ndarray,
    var: np.ndarray,
    y_best: float,
    *,
    xi: float = 0.01,
) -> np.ndarray:
    """EI for maximization."""
    sigma = np.sqrt(np.maximum(var, 1e-16))
    improve = mu - y_best - xi
    Z = improve / sigma
    ei = improve * norm.cdf(Z) + sigma * norm.pdf(Z)
    ei = np.where(sigma > 1e-12, ei, 0.0)
    return ei


def optimize_ei(
    gp: FittedGP,
    y_best: float,
    *,
    n_restarts: int = 32,
    xi: float = 0.01,
    rng: np.random.Generator,
) -> np.ndarray:
    """Multi-start maximization of EI on the unit hypercube → best x_unit."""

    def neg_ei(u: np.ndarray) -> float:
        mu, var = gp.predict(u.reshape(1, -1))
        return -float(expected_improvement(mu, var, y_best, xi=xi)[0])

    starts = rng.random((n_restarts, 4))
    # A few restarts near existing high-performing points (local refinement).
    if gp.X_unit.shape[0] > 0:
        idx = rng.choice(gp.X_unit.shape[0], size=min(2, gp.X_unit.shape[0]), replace=False)
        local = np.clip(gp.X_unit[idx] + 0.08 * rng.standard_normal((idx.size, 4)), 0.0, 1.0)
        starts = np.vstack([starts, local])

    best_u = starts[0].copy()
    best_val = neg_ei(best_u)
    bounds = [(0.0, 1.0)] * 4
    for s in starts:
        res = minimize(neg_ei, s, method="L-BFGS-B", bounds=bounds)
        if res.success and res.fun < best_val:
            best_val = float(res.fun)
            best_u = np.clip(res.x, 0.0, 1.0)
    return best_u


# ---------------------------------------------------------------------------
# BO loop
# ---------------------------------------------------------------------------

# Fork workers inherit these (Linux). Avoids re-pickling large catalogs per job.
_MS_WORKER: dict[str, Any] = {}


def _multi_start_worker_init(
    scorer: MultiConstellationScorer,
    envelope_phys: np.ndarray,
    constraints: DistanceConstraints,
    n_init: int,
    n_iter: int,
    xi: float,
    explore_frac: float,
    init_strategy: str,
    n_orbits: float,
    band: str,
) -> None:
    _MS_WORKER.clear()
    _MS_WORKER.update(
        scorer=scorer,
        envelope_phys=envelope_phys,
        constraints=constraints,
        n_init=n_init,
        n_iter=n_iter,
        xi=xi,
        explore_frac=explore_frac,
        init_strategy=init_strategy,
        n_orbits=n_orbits,
        band=band,
    )


def _multi_start_run_one(job: tuple[int, int]) -> tuple[int, int, list[EvalResult], list[dict]]:
    si, seed = job
    w = _MS_WORKER
    print(f"\n=== Start {si + 1} (seed={seed}, pid={os.getpid()}) ===\n", flush=True)
    hist = run_bayes_opt(
        w["scorer"],
        envelope_phys=w["envelope_phys"],
        constraints=w["constraints"],
        n_init=w["n_init"],
        n_iter=w["n_iter"],
        seed=seed,
        xi=w["xi"],
        explore_frac=w["explore_frac"],
        init_strategy=w["init_strategy"],
    )
    rows = _history_to_rows(
        hist,
        n_init=w["n_init"],
        n_orbits=w["n_orbits"],
        band=w["band"],
        start_seed=seed,
        start_idx=si,
    )
    return si, seed, hist, rows


def run_bayes_opt(
    scorer: MultiConstellationScorer,
    *,
    envelope_phys: np.ndarray,
    constraints: DistanceConstraints,
    n_init: int,
    n_iter: int,
    seed: int,
    xi: float = 0.0,
    explore_frac: float = 0.0,
    init_strategy: str = "qmc",
) -> list[EvalResult]:
    rng = np.random.default_rng(seed)

    # Multi-start initial designs explore the feasible set. The improvement
    # loop maximizes plain EI (ξ = 0) unless a positive explore fraction is set.
    if explore_frac <= 0.0 or n_iter <= 0:
        explore_iters: set[int] = set()
    else:
        n_sched = min(n_iter, max(1, int(round(explore_frac * n_iter))))
        explore_iters = set(int(i) for i in rng.choice(n_iter, size=n_sched, replace=False))

    print(
        f"Initial DOE: {n_init} feasible points via {init_strategy} "
        f"(feasibility={constraints.method}; "
        f"|Δr| in [{constraints.r_min_km or 0:g}, {constraints.r_max_km:g}] km)",
        flush=True,
    )
    t_init_sample0 = time.perf_counter()
    X0, _ = sample_feasible_init(
        n_init,
        envelope_phys,
        constraints,
        rng,
        strategy=init_strategy,
    )
    t_init_sample = time.perf_counter() - t_init_sample0
    init_stats = getattr(sample_feasible_init, "last_stats", None)
    if init_stats:
        print(
            f"  QMC init sampling: {init_stats['checked']} propagated checks, "
            f"{init_stats['attempts']} Halton draws, "
            f"{init_stats['pruned']} monotone-pruned "
            f"({t_init_sample:.1f} s)",
            flush=True,
        )
    else:
        print(f"  init sampling: {t_init_sample:.1f} s", flush=True)
    history: list[EvalResult] = []

    t_init_eval0 = time.perf_counter()
    for i in range(n_init):
        x = X0[i]
        t0 = time.perf_counter()
        ev = scorer.evaluate(x)
        ev.acq = "init"
        ev.ei = float("nan")
        history.append(ev)
        d_lo, d_hi = constraints.distance_range_km(x)
        print(
            f"  init {i+1}/{n_init}: C={ev.C_band:.4f}  "
            f"x=({x[0]:.1f},{x[1]:.4f},{x[2]:.4f},{x[3]:.1f})  "
            f"|Δr|=[{d_lo:.1f},{d_hi:.1f}] km  n={ev.n_viable}  ({time.perf_counter()-t0:.2f}s)",
            flush=True,
        )
    t_init_eval = time.perf_counter() - t_init_eval0

    n_explore = 0
    t_bo0 = time.perf_counter()
    for it in range(n_iter):
        X_unit = _to_unit(np.vstack([h.x_phys for h in history]), envelope_phys)
        y = np.array([h.C_band for h in history], dtype=float)
        # Replace any NaN (no viable) with 0 — treat as worst compliance.
        y = np.nan_to_num(y, nan=0.0)
        gp = fit_gp(X_unit, y)
        y_best = float(np.max(y))

        if it in explore_iters:
            x_next, u_next = draw_feasible_in_envelope(
                envelope_phys, constraints, rng, max_tries=5000
            )
            acq = "explore"
            n_explore += 1
        else:
            u_next = optimize_ei(gp, y_best, xi=xi, rng=rng)
            x_next = _from_unit(u_next, envelope_phys).ravel()
            acq = "ei"
            if not constraints.is_feasible(x_next):
                for _ in range(200):
                    u_try = np.clip(u_next + 0.05 * rng.standard_normal(4), 0.0, 1.0)
                    x_try = _from_unit(u_try, envelope_phys).ravel()
                    if constraints.is_feasible(x_try):
                        x_next, u_next = x_try, u_try
                        break
                else:
                    x_next, u_next = draw_feasible_in_envelope(
                        envelope_phys, constraints, rng, max_tries=5000
                    )
                    acq = "explore-fallback"
                    n_explore += 1

        # Skip near-duplicates: jitter and resample until feasible and distinct.
        dmin = np.min(np.linalg.norm(X_unit - u_next.reshape(1, -1), axis=1))
        if dmin < 1e-3:
            for _ in range(50):
                u_try = np.clip(u_next + 0.02 * rng.standard_normal(4), 0.0, 1.0)
                x_try = _from_unit(u_try, envelope_phys).ravel()
                if not constraints.is_feasible(x_try):
                    continue
                if np.min(np.linalg.norm(X_unit - u_try.reshape(1, -1), axis=1)) < 1e-3:
                    continue
                x_next, u_next = x_try, u_try
                break

        mu_next, var_next = gp.predict(np.asarray(u_next, dtype=float).reshape(1, -1))
        ei_next = float(expected_improvement(mu_next, var_next, y_best, xi=xi)[0])

        t0 = time.perf_counter()
        ev = scorer.evaluate(x_next)
        ev.acq = acq
        ev.ei = ei_next
        history.append(ev)
        d_lo, d_hi = constraints.distance_range_km(x_next)
        print(
            f"  BO {it+1}/{n_iter} [{acq}]: C={ev.C_band:.4f} EI={ei_next:.4f} "
            f"(best={max(h.C_band for h in history if np.isfinite(h.C_band)):.4f})  "
            f"ℓ={[f'{v:.2f}' for v in gp.lengthscales]}  "
            f"x=({x_next[0]:.1f},{x_next[1]:.4f},{x_next[2]:.4f},{x_next[3]:.1f})  "
            f"|Δr|=[{d_lo:.1f},{d_hi:.1f}] km  "
            f"({time.perf_counter()-t0:.2f}s)",
            flush=True,
        )
    t_bo = time.perf_counter() - t_bo0
    if explore_frac > 0.0:
        print(
            f"BO exploration injections: {n_explore}/{n_iter} "
            f"({len(explore_iters)} scheduled + fallbacks)",
            flush=True,
        )
    print(
        f"Timing: init sampling {t_init_sample:.1f} s, "
        f"init eval {t_init_eval:.1f} s, BO {t_bo:.1f} s, "
        f"total {t_init_sample + t_init_eval + t_bo:.1f} s",
        flush=True,
    )
    return history


def _slug(names: list[str]) -> str:
    return "_".join(n.lower() for n in names)


def _save_results(
    history: list[EvalResult],
    names: list[str],
    *,
    band: str,
) -> tuple[Path, Path, Path]:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    slug = _slug(names)
    csv_path = FIG_DIR / f"bayes_opt_roe_C{band}_{slug}.csv"
    json_path = FIG_DIR / f"bayes_opt_roe_C{band}_{slug}_best.json"
    fig_path = FIG_DIR / f"bayes_opt_roe_C{band}_{slug}.png"

    rows = []
    best_c = -np.inf
    best_row = None
    for i, h in enumerate(history):
        row = {
            "eval_idx": i,
            "phase": "init" if i < 0 else ("init" if False else ""),  # filled below
            **{DIM_NAMES[k]: float(h.x_phys[k]) for k in range(4)},
            f"C_{band}": h.C_band,
            "n_viable": h.n_viable,
            "C_kappa": h.C_kappa,
        }
        for cname, st in h.by_constellation.items():
            row[f"C_{band}_{cname}"] = st["C_band"]
            row[f"n_viable_{cname}"] = st["n_viable"]
        rows.append(row)
        if np.isfinite(h.C_band) and h.C_band > best_c:
            best_c = h.C_band
            best_row = row

    # Mark init vs BO using n_init inferred from consecutive improvement pattern:
    # caller passes through filename metadata instead — rewrite cleanly.
    with csv_path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)

    assert best_row is not None
    json_path.write_text(json.dumps(best_row, indent=2))

    cs = np.array([h.C_band for h in history], dtype=float)
    cs = np.nan_to_num(cs, nan=0.0)
    best_so_far = np.maximum.accumulate(cs)
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.5))
    axes[0].plot(cs, "o-", ms=3.5, lw=1.0, color="0.35", label="evaluated C")
    axes[0].plot(best_so_far, "-", lw=2.0, color="tab:red", label="best so far")
    axes[0].set_xlabel("Evaluation index")
    axes[0].set_ylabel(rf"$C_{{{band}}}$")
    axes[0].set_ylim(0.0, 1.0)
    axes[0].grid(True, alpha=0.3)
    axes[0].legend(loc="best", fontsize=8)
    axes[0].set_title("BO progress")

    X = np.vstack([h.x_phys for h in history])
    sc = axes[1].scatter(
        X[:, 0],
        X[:, 3],
        c=cs,
        cmap="hot",
        vmin=0.0,
        vmax=1.0,
        s=36,
        edgecolors="0.2",
        linewidths=0.3,
    )
    ib = int(np.argmax(cs))
    axes[1].scatter(
        [X[ib, 0]],
        [X[ib, 3]],
        s=120,
        facecolors="none",
        edgecolors="cyan",
        linewidths=2.0,
        label="best",
    )
    fig.colorbar(sc, ax=axes[1], pad=0.02, label=rf"$C_{{{band}}}$")
    axes[1].set_xlabel(r"$\delta\lambda$ [km]")
    axes[1].set_ylabel(r"$\delta i_y$ [km]")
    axes[1].set_title("Evaluated designs (color = C)")
    axes[1].legend(loc="best", fontsize=8)
    axes[1].grid(True, alpha=0.3)

    fig.suptitle(
        f"Bayesian opt. of ROE compliance ({', '.join(names)})\n"
        rf"maximize $C = P(R(\sigma) \geq R_{{\mathrm{{cut}}}})$; "
        f"Matern-5/2 ARD; {N_ORBITS:.0f} orbits @ {SAMPLE_DT_S:.0f} s",
        fontsize=11,
    )
    fig.tight_layout(rect=(0, 0, 1, 0.90))
    fig.savefig(fig_path, dpi=160)
    plt.close(fig)
    return csv_path, json_path, fig_path


def _history_to_rows(
    history: list[EvalResult],
    *,
    n_init: int,
    n_orbits: float,
    band: str,
    start_seed: int | None = None,
    start_idx: int | None = None,
) -> list[dict]:
    rows: list[dict] = []
    for i, h in enumerate(history):
        row: dict = {
            "eval_idx": i,
            "phase": "init" if i < n_init else "bo",
            "n_chief_orbits": n_orbits,
            **{DIM_NAMES[k]: float(h.x_phys[k]) for k in range(4)},
            f"C_{band}": h.C_band,
            "n_viable": h.n_viable,
            "C_kappa": h.C_kappa,
            "acq": h.acq,
            "ei": h.ei,
        }
        if start_seed is not None:
            row["start_seed"] = int(start_seed)
        if start_idx is not None:
            row["start_idx"] = int(start_idx)
        for cname, st in h.by_constellation.items():
            row[f"C_{band}_{cname}"] = st["C_band"]
            row[f"C_kappa_{cname}"] = st["C_kappa"]
            row[f"n_viable_{cname}"] = st["n_viable"]
        rows.append(row)
    return rows


def _report_and_save(
    history: list[EvalResult],
    rows: list[dict],
    *,
    constraints: DistanceConstraints,
    envelope_phys: np.ndarray,
    args: argparse.Namespace,
    names: list[str],
    n_orbits: float,
    n_init: int,
    csv_path: Path,
    json_path: Path,
    solutions_path: Path,
    fig_path: Path,
    start_seeds: list[int] | None = None,
) -> None:
    band = _band(args)
    best_i = int(np.nanargmax([h.C_band for h in history]))
    with csv_path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)
    json_path.write_text(json.dumps(rows[best_i], indent=2))
    print(f"Saved: {csv_path}", flush=True)
    print(f"Saved: {json_path}", flush=True)

    sol_idx = marked_solution_indices(
        history,
        rows,
        envelope_phys,
        c_key=f"C_{band}",
        start_seeds=start_seeds,
        c_tol=args.solution_c_tol,
        min_sep_unit=args.solution_min_sep,
        max_solutions=args.max_solutions,
    )
    solution_rows = []
    for rank, idx in enumerate(sol_idx, start=1):
        entry = dict(rows[idx])
        entry["solution_rank"] = rank
        solution_rows.append(entry)
    solutions_path.write_text(json.dumps(solution_rows, indent=2))
    n_label = "start" if start_seeds is not None else "distinct"
    print(f"Saved: {solutions_path} ({len(solution_rows)} {n_label} solutions)", flush=True)

    cs = np.array([h.C_band for h in history], dtype=float)
    cs = np.nan_to_num(cs, nan=0.0)
    X = np.vstack([h.x_phys for h in history])
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.5))

    if start_seeds is None:
        best_so_far = np.maximum.accumulate(cs)
        axes[0].axvline(n_init - 0.5, color="0.6", ls="--", lw=1.0, label="end of DOE")
        axes[0].plot(cs, "o-", ms=3.5, lw=1.0, color="0.35", label="evaluated C")
        axes[0].plot(best_so_far, "-", lw=2.0, color="tab:red", label="best so far")
        axes[0].set_xlabel("Evaluation index")
        axes[0].set_title("BO progress")
    else:
        per_start_best = [
            float(np.max(cs[np.array([int(r.get("start_idx", -1)) == si for r in rows])]))
            for si in range(len(start_seeds))
        ]
        bar_colors = [START_PALETTE[i % len(START_PALETTE)] for i in range(len(start_seeds))]
        axes[0].bar(range(len(start_seeds)), per_start_best, color=bar_colors)
        axes[0].set_xticks(range(len(start_seeds)))
        axes[0].set_xticklabels([str(i) for i in range(len(start_seeds))])
        axes[0].set_xlabel("Start index")
        axes[0].set_title("Best C per start")
    axes[0].set_ylabel("C")
    axes[0].set_ylim(0.0, 1.0)
    axes[0].grid(True, alpha=0.3)
    if start_seeds is None:
        axes[0].legend(loc="best", fontsize=8)

    if start_seeds is not None and "start_idx" in rows[0]:
        start_idx = np.array([int(r["start_idx"]) for r in rows], dtype=int)
        n_starts = len(start_seeds)
        start_cmap = ListedColormap(START_PALETTE[: max(n_starts, 1)])
        sc = axes[1].scatter(
            X[:, 0], X[:, 3], c=start_idx, cmap=start_cmap,
            vmin=-0.5, vmax=max(n_starts - 0.5, 0.5),
            s=36, edgecolors="0.2", linewidths=0.3,
        )
        cbar = fig.colorbar(sc, ax=axes[1], pad=0.02)
        cbar.set_label("start index")
    else:
        sc = axes[1].scatter(
            X[:, 0], X[:, 3], c=cs, cmap="hot", vmin=0.0, vmax=1.0,
            s=36, edgecolors="0.2", linewidths=0.3,
        )
        fig.colorbar(sc, ax=axes[1], pad=0.02, label="C")

    for rank, idx in enumerate(sol_idx, start=1):
        si = int(rows[idx]["start_idx"]) if start_seeds is not None and "start_idx" in rows[idx] else rank - 1
        color = START_PALETTE[si % len(START_PALETTE)]
        label = _marker_label(rows, idx, rank, start_seeds)
        axes[1].scatter(
            [X[idx, 0]], [X[idx, 3]],
            s=140, facecolors="none", edgecolors=color, linewidths=2.0,
            label=f"start {label}" if start_seeds is not None else f"sol {label}",
        )
        ox, oy = _ANNOT_OFFSETS[(rank - 1) % len(_ANNOT_OFFSETS)]
        axes[1].annotate(
            label, (X[idx, 0], X[idx, 3]),
            xytext=(ox, oy), textcoords="offset points",
            fontsize=8, color=color, fontweight="bold",
        )
    axes[1].set_xlabel(r"$\delta\lambda$ [km]")
    axes[1].set_ylabel(r"$\delta i_y$ [km]")
    axes[1].set_title("Evaluated designs in $\\delta\\lambda$–$\\delta i_y$")
    if len(sol_idx) > 5:
        axes[1].legend(loc="best", fontsize=7, ncol=2)
    else:
        axes[1].legend(loc="best", fontsize=8)
    axes[1].grid(True, alpha=0.3)
    title = (
        f"Bayesian opt. of ROE compliance ({', '.join(names)})\n"
        f"maximize {_c_label(args)}; "
        f"Matern-5/2 ARD; {n_orbits:.0f} orbits @ {SAMPLE_DT_S:.0f} s"
    )
    if start_seeds is not None:
        title += f"; {len(start_seeds)} starts × ({n_init} init + {args.n_iter} BO)"
    fig.suptitle(title, fontsize=11)
    fig.tight_layout(rect=(0, 0, 1, 0.90))
    fig.savefig(fig_path, dpi=160)
    plt.close(fig)
    print(f"Saved: {fig_path}", flush=True)

    if start_seeds is not None:
        print(f"Per-start solutions ({len(sol_idx)} starts):", flush=True)
    else:
        print(
            f"Near-optimal solutions (C >= best - {args.solution_c_tol:g}, "
            f"no min_sep filter):",
            flush=True,
        )
    for rank, idx in enumerate(sol_idx, start=1):
        h = history[idx]
        d_lo, d_hi = constraints.distance_range_km(h.x_phys)
        seed_note = ""
        if idx < len(rows) and "start_seed" in rows[idx]:
            seed_note = f" seed={rows[idx]['start_seed']}"
        label = _marker_label(rows, idx, rank, start_seeds)
        print(
            f"  [{label}]: C={h.C_band:.4f} ("
            f"eval {idx}{seed_note})  "
            f"δλ={h.x_phys[0]:.2f} km, δe_x={h.x_phys[1]:.5f}, "
            f"δe_y={h.x_phys[2]:.5f}, δi_y={h.x_phys[3]:.2f} km  "
            f"|Δr|=[{d_lo:.1f},{d_hi:.1f}] km",
            flush=True,
        )


def _rows_to_history(rows: list[dict], c_key: str) -> list[EvalResult]:
    history: list[EvalResult] = []
    for r in rows:
        x = np.array(
            [
                float(r["delta_lambda_km"]),
                float(r["delta_ex"]),
                float(r["delta_ey"]),
                float(r["delta_iy_km"]),
            ],
            dtype=float,
        )
        history.append(
            EvalResult(
                x_phys=x,
                C_band=float(r[c_key]),
                n_viable=int(float(r["n_viable"])),
                C_kappa=float(r.get("C_kappa", r.get(c_key, "nan"))),
            )
        )
    return history


def replot_from_csv(args: argparse.Namespace) -> None:
    csv_path = Path(args.replot_csv)
    rows = list(csv.DictReader(csv_path.open()))
    if not rows:
        raise SystemExit(f"No rows in {csv_path}")

    band = _band(args)
    c_key = f"C_{band}"
    names = list(args.constellations)
    slug = _slug(names)
    tag = f"_{args.tag}" if args.tag else ""
    stem = csv_path.stem
    if stem.startswith("bayes_opt_roe_"):
        out_stem = stem
    else:
        out_stem = f"bayes_opt_roe_C{band}_{slug}{tag}"

    json_path = csv_path.with_name(f"{out_stem}_best.json")
    solutions_path = csv_path.with_name(f"{out_stem}_solutions.json")
    fig_path = csv_path.with_name(f"{out_stem}.png")

    history = _rows_to_history(rows, c_key)
    n_init = int(sum(1 for r in rows if r.get("phase") == "init" and int(r.get("start_idx", 0)) == 0))
    if n_init == 0:
        n_init = args.n_init

    start_seeds: list[int] | None = None
    if "start_seed" in rows[0]:
        seen: dict[int, int] = {}
        for r in rows:
            si = int(r["start_idx"])
            if si not in seen:
                seen[si] = int(r["start_seed"])
        start_seeds = [seen[si] for si in sorted(seen)]

    chief = load_chief(args)
    constraints = DistanceConstraints(
        a_m=float(chief.a),
        r_max_km=float(args.r_max_km),
        r_min_km=args.r_min_km if args.r_min_km is not None else DEFAULT_R_MIN_KM,
        method=DEFAULT_DISTANCE_METHOD,
        chief=chief,
    )
    envelope_phys = sampling_envelope_phys(
        float(chief.a),
        r_max_km=constraints.r_max_km,
        chief=chief,
        method=DEFAULT_DISTANCE_METHOD,
        signed=not args.positive_envelope,
    )
    n_orbits = float(rows[0].get("n_chief_orbits", args.n_orbits or N_ORBITS))

    _report_and_save(
        history,
        rows,
        constraints=constraints,
        envelope_phys=envelope_phys,
        args=args,
        names=names,
        n_orbits=n_orbits,
        n_init=n_init,
        csv_path=csv_path,
        json_path=json_path,
        solutions_path=solutions_path,
        fig_path=fig_path,
        start_seeds=start_seeds,
    )


def _parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--constellations",
        nargs="+",
        default=["MUOS"],
        help="One or more transmitter constellation names (pooled when scoring)",
    )
    p.add_argument(
        "--n-orbits",
        type=float,
        default=None,
        help="Chief-orbit window length (default: repeating space track of the "
        "requested fleets)",
    )
    p.add_argument("--n-init", type=int, default=20, help="Initial feasible design size")
    p.add_argument("--n-iter", type=int, default=40, help="BO iterations after the initial design")
    p.add_argument(
        "--init-strategy",
        choices=("qmc", "spacefill", "iid"),
        default="qmc",
        help="Initial feasible sampling: Halton QMC+rejection (default), spacefill pool, or iid",
    )
    p.add_argument(
        "--replot-csv",
        type=Path,
        default=None,
        help="Regenerate figure/solutions JSON from an existing results CSV (no BO).",
    )
    p.add_argument(
        "--tag",
        default="",
        help="Suffix for output files, e.g. '40init120bo' -> ..._40init120bo.csv",
    )
    p.add_argument(
        "--solution-c-tol",
        type=float,
        default=0.005,
        help="Report distinct solutions with C >= best - this tolerance.",
    )
    p.add_argument(
        "--solution-min-sep",
        type=float,
        default=0.12,
        help="Min L2 separation in envelope-normalized coords between reported solutions.",
    )
    p.add_argument(
        "--max-solutions",
        type=int,
        default=10,
        help="Maximum number of distinct near-optimal solutions to report.",
    )
    p.add_argument(
        "--positive-envelope",
        action="store_true",
        help="Diagnostic: restrict sampling envelope to the positive orthant [0, max]. "
        "Default is the signed envelope [-max, +max] on each free ROE.",
    )
    p.add_argument("--seed", type=int, default=7)
    p.add_argument(
        "--chief-sat",
        type=int,
        default=2,
        help="CYGNSS satellite number used as the chief (mean elements from its L1 file)",
    )
    add_chief_arguments(p)
    p.add_argument(
        "--multi-start-seeds",
        nargs="+",
        type=int,
        default=None,
        help="Independent BO runs per seed; results merged for distinct solutions.",
    )
    p.add_argument(
        "--multi-start-workers",
        type=int,
        default=0,
        help="Parallel workers for multi-start (0 = min(n_seeds, CPU count)). "
        "Use 1 to force sequential.",
    )
    p.add_argument(
        "--r-cut",
        type=float,
        default=0.873,
        help="Specular point counts when R(σ) is at least this resolved-pair fraction",
    )
    p.add_argument(
        "--max-incidence-deg",
        type=float,
        default=MAX_INCIDENCE_DEG,
        help="Drop catalog speculars with Tx or Rx incidence above this (default 60)",
    )
    p.add_argument(
        "--overlap-alpha",
        type=float,
        default=None,
        help="If set, require estimated SP separation ≤ α × the glistening-zone "
             "radius (excess path = three GPS L1 C/A chips, same for every fleet; "
             "1 = inside the zone, 2 ≈ two zones touch). Default: off.",
    )
    p.add_argument(
        "--xi",
        type=float,
        default=0.0,
        help="EI margin. 0 rewards any predicted gain over the incumbent; "
        "larger values favor uncertain regions",
    )
    p.add_argument(
        "--explore-frac",
        type=float,
        default=0.0,
        help="Fraction of improvement steps drawn uniformly instead of maximizing EI. "
        "Default 0: the multi-start initial design does the exploration",
    )
    p.add_argument(
        "--r-max-km",
        type=float,
        default=DEFAULT_R_MAX_KM,
        help="Maximum |Δr| over one relative cycle [km] (also sets the sampling "
             "envelope when --no-distance-constraint is used)",
    )
    p.add_argument(
        "--r-min-km",
        type=float,
        default=None,
        help="Optional minimum |Δr| over one relative cycle [km]",
    )
    p.add_argument(
        "--no-distance-constraint",
        action="store_true",
        help="Disable min/max |Δr| feasibility. Sampling still uses the separable "
             "envelope from --r-max-km; every point inside that box is accepted.",
    )
    args = p.parse_args(argv)
    args.sigma_min = sigma_for_resolvable_fraction(args.r_cut)
    return args


def main(argv: list[str] | None = None) -> None:
    args = _parse_args(argv)
    if args.replot_csv is not None:
        replot_from_csv(args)
        return

    names = list(args.constellations)
    if abs(SAMPLE_DT_S - 300.0) > 1e-9:
        print(f"Warning: SAMPLE_DT_S={SAMPLE_DT_S} (expected 300 for 5 min campaign)")

    chief = load_chief(args)
    a = float(chief.a)
    period = 2.0 * np.pi * np.sqrt(a**3 / MU_EARTH)
    if args.n_orbits is None:
        window = window_for_chief(chief, names)
        n_orbits = float(window.n_chief)
        print(format_window(window), flush=True)
    else:
        n_orbits = float(args.n_orbits)
    print(
        f"Chief: {chief_label(args, chief)}\n"
        f"Constellations: {names}\n"
        + f"Score: R ≥ {args.r_cut:g}  (σ ≥ {args.sigma_min:.4f})"
        + (f", overlap α={args.overlap_alpha:g}" if args.overlap_alpha is not None else "")
        + f", inc≤{args.max_incidence_deg:g}°\n"
        + f"Window: {n_orbits:.0f} chief orbits @ {SAMPLE_DT_S:.0f} s "
        f"(T≈{n_orbits * period / 86400:.4f} day)\n"
        f"Budget: n_init={args.n_init}, n_iter={args.n_iter}",
        flush=True,
    )
    envelope_r_max = float(args.r_max_km)
    envelope_phys = sampling_envelope_phys(
        a,
        r_max_km=envelope_r_max,
        chief=chief,
        method=DEFAULT_DISTANCE_METHOD,
        signed=not args.positive_envelope,
    )
    if args.no_distance_constraint:
        constraints = NoDistanceConstraints(
            a_m=a,
            method=DEFAULT_DISTANCE_METHOD,
            chief=chief,
        )
        print(
            f"Distance constraint: OFF (every point in the --r-max-km={envelope_r_max:g} km "
            "separable envelope is accepted; α/κ gates still apply in C)",
            flush=True,
        )
    else:
        r_min = args.r_min_km if args.r_min_km is not None else DEFAULT_R_MIN_KM
        constraints = DistanceConstraints(
            a_m=a,
            r_max_km=envelope_r_max,
            r_min_km=r_min,
            method=DEFAULT_DISTANCE_METHOD,
            chief=chief,
        )
        print(
            format_bounds_report(
                a,
                r_max_km=constraints.r_max_km,
                r_min_km=constraints.r_min_km,
                chief=chief,
                method=DEFAULT_DISTANCE_METHOD,
            ),
            flush=True,
        )
    print(
        ("Positive-orthant" if args.positive_envelope else "Signed")
        + " sampling envelope"
        + (" (unconstrained inside box)" if args.no_distance_constraint
           else " (not jointly feasible)")
        + ": "
        f"δλ∈[{envelope_phys[0,0]:.2f},{envelope_phys[0,1]:.2f}] km, "
        f"δe_x∈[{envelope_phys[1,0]:.5f},{envelope_phys[1,1]:.5f}], "
        f"δe_y∈[{envelope_phys[2,0]:.5f},{envelope_phys[2,1]:.5f}], "
        f"δi_y∈[{envelope_phys[3,0]:.2f},{envelope_phys[3,1]:.2f}] km",
        flush=True,
    )
    scorer = MultiConstellationScorer(
        chief,
        names,
        n_orbits=n_orbits,
        sigma_min=args.sigma_min,
        max_incidence_deg=args.max_incidence_deg,
        overlap_alpha=args.overlap_alpha,
    )

    FIG_DIR.mkdir(parents=True, exist_ok=True)
    slug = _slug(names)
    band = _band(args)
    tag = f"_{args.tag}" if args.tag else ""
    csv_path = FIG_DIR / f"bayes_opt_roe_C{band}_{slug}{tag}.csv"
    json_path = FIG_DIR / f"bayes_opt_roe_C{band}_{slug}{tag}_best.json"
    solutions_path = FIG_DIR / f"bayes_opt_roe_C{band}_{slug}{tag}_solutions.json"
    fig_path = FIG_DIR / f"bayes_opt_roe_C{band}_{slug}{tag}.png"

    if args.multi_start_seeds:
        seeds = list(args.multi_start_seeds)
        n_workers = int(args.multi_start_workers)
        if n_workers <= 0:
            n_workers = min(len(seeds), max(1, os.cpu_count() or 1))
        n_workers = max(1, min(n_workers, len(seeds)))
        print(
            f"Multi-start: {len(seeds)} runs × "
            f"({args.n_init} init + {args.n_iter} BO) = "
            f"{len(seeds) * (args.n_init + args.n_iter)} evals; seeds={seeds}; "
            f"workers={n_workers}",
            flush=True,
        )
        merged_history: list[EvalResult] = []
        merged_rows: list[dict] = []
        results_by_si: dict[int, tuple[list[EvalResult], list[dict]]] = {}

        if n_workers == 1:
            for si, seed in enumerate(seeds):
                print(f"\n=== Start {si + 1}/{len(seeds)} (seed={seed}) ===\n", flush=True)
                hist = run_bayes_opt(
                    scorer,
                    envelope_phys=envelope_phys,
                    constraints=constraints,
                    n_init=args.n_init,
                    n_iter=args.n_iter,
                    seed=seed,
                    xi=args.xi,
                    explore_frac=args.explore_frac,
                    init_strategy=args.init_strategy,
                )
                rows = _history_to_rows(
                    hist,
                    n_init=args.n_init,
                    n_orbits=n_orbits,
                    band=band,
                    start_seed=seed,
                    start_idx=si,
                )
                results_by_si[si] = (hist, rows)
        else:
            # spawn: parent may have initialized JPype/Orekit via imports; fork
            # would deadlock workers. Spawn re-imports cleanly and pickles state.
            ctx = mp.get_context("spawn")
            initargs = (
                scorer,
                envelope_phys,
                constraints,
                args.n_init,
                args.n_iter,
                args.xi,
                args.explore_frac,
                args.init_strategy,
                n_orbits,
                band,
            )
            with ProcessPoolExecutor(
                max_workers=n_workers,
                mp_context=ctx,
                initializer=_multi_start_worker_init,
                initargs=initargs,
            ) as pool:
                futs = {
                    pool.submit(_multi_start_run_one, (si, seed)): si
                    for si, seed in enumerate(seeds)
                }
                for fut in as_completed(futs):
                    si, seed, hist, rows = fut.result()
                    results_by_si[si] = (hist, rows)
                    print(
                        f"  multi-start seed={seed} (start {si + 1}/{len(seeds)}) finished",
                        flush=True,
                    )

        for si in range(len(seeds)):
            hist, rows = results_by_si[si]
            merged_history.extend(hist)
            merged_rows.extend(rows)

        _report_and_save(
            merged_history,
            merged_rows,
            constraints=constraints,
            envelope_phys=envelope_phys,
            args=args,
            names=names,
            n_orbits=n_orbits,
            n_init=args.n_init,
            csv_path=csv_path,
            json_path=json_path,
            solutions_path=solutions_path,
            fig_path=fig_path,
            start_seeds=seeds,
        )
        return

    history = run_bayes_opt(
        scorer,
        envelope_phys=envelope_phys,
        constraints=constraints,
        n_init=args.n_init,
        n_iter=args.n_iter,
        seed=args.seed,
        xi=args.xi,
        explore_frac=args.explore_frac,
        init_strategy=args.init_strategy,
    )
    rows = _history_to_rows(
        history, n_init=args.n_init, n_orbits=n_orbits, band=band
    )
    _report_and_save(
        history,
        rows,
        constraints=constraints,
        envelope_phys=envelope_phys,
        args=args,
        names=names,
        n_orbits=n_orbits,
        n_init=args.n_init,
        csv_path=csv_path,
        json_path=json_path,
        solutions_path=solutions_path,
        fig_path=fig_path,
    )


if __name__ == "__main__":
    main()
