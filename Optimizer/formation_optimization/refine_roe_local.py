#!/usr/bin/env python3
"""
Local Orekit refinement of a multi-start BO seed (standalone).

This is intentionally separate from ``bayes_opt_roe.py``. Run the multi-start
screen first, pick a solution (by rank or start index), then refine it here.

What it does
------------
1. Load a seed ROE from a ``*_solutions.json`` (or ``*_best.json``).
2. Build a local box of width ``local_frac`` × global signed envelope,
   centered on the seed (clipped to the global envelope). Default ``0.1``.
3. Check the local-box corner farthest from the origin (envelope-normalized).
   If that corner is jointly feasible under the cheap ``propagated_rtn``
   distance check, skip distance checks for the rest of the refine pass.
4. Force the first DOE point to be the seed; fill the remaining init with QMC
   (rejection only if the corner check failed).
5. Score compliance C with Orekit Cowell propagation:
   - mean-line chief/deputy → Kozai-forward osculating Cartesian ICs
   - chief propagated once → specular catalog rebuilt from Orekit chief ECEF
   - each candidate: ROE → deputy IC → Orekit deputy prop → C on that catalog.
     A specular point counts when R(σ) is at least ``--r-cut``.
6. Run a short exploit-lean BO loop (Matérn-5/2 ARD GP + EI).

Recommended BO budget (defaults)
--------------------------------
Screening uses several starts whose initial designs explore the feasible set,
then maximizes expected improvement with ξ = 0. Refinement is a small box
around a known good seed, with expensive Orekit evals, and the same
exploitation-focused acquisition.

Default here: ``n_init=8`` (1 seed + 7 QMC), ``n_iter=24``, ``explore_frac=0``,
``xi=0``.
Override via CLI if you want more polish or a cheaper dry run.

Examples::

    python refine_roe_local.py \\
      --solutions figures/bayes_opt_roe_Cr0.873_o1_muos_screen_solutions.json \\
      --solution-rank 1 --constellations MUOS --r-cut 0.873

    python refine_roe_local.py \\
      --solutions figures/bayes_opt_roe_Cr0.873_o1_muos_screen_solutions.json \\
      --start-idx 4 --constellations MUOS --r-cut 0.873 \\
      --n-init 8 --n-iter 24 --explore-frac 0.15
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
import time
from dataclasses import dataclass, field
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

OPTIMIZER_DIR = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(OPTIMIZER_DIR))
sys.path.insert(0, str(Path(__file__).resolve().parent))

from j2_roe_core import (  # noqa: E402
    MU_EARTH,
    classical_mean_to_eci_osculating,
    reconstruct_deputy_from_relative,
)
from cygnss_chief import (  # noqa: E402
    EPOCH_UTC,
    _true_relative_rtn,
    add_chief_arguments,
    chief_label,
    load_chief,
)
from repeating_track import format_window, window_for_chief  # noqa: E402
from specular_catalog import (  # noqa: E402
    SAMPLE_DT_S,
    SpecularCatalog,
    _dyn_times,
    attach_kappa_geometry,
    catalog_from_chief_ecef,
    kappa_for_catalog,
)
from specular_point import EARTH_ROT_RATE  # noqa: E402
from signal_models import (  # noqa: E402
    MAX_INCIDENCE_DEG,
    delay_bin_m,
    outer_ring_path_m,
    sigma_for_resolvable_fraction,
)
from roe_design import _delta0  # noqa: E402
from specular_point import eci_to_ecef_batch  # noqa: E402
from roe_distance_bounds import (  # noqa: E402
    DEFAULT_DISTANCE_METHOD,
    DEFAULT_R_MAX_KM,
    DEFAULT_R_MIN_KM,
    DistanceConstraints,
    sampling_envelope_phys,
)
from tx_constellation_propagator import TxConstellationPropagator  # noqa: E402
from propagator_orekit.propagate import (  # noqa: E402
    OrekitPropagationConfig,
    orekit_propagate_rv_history,
)

# Reuse the GP / EI machinery; keep this script's driver independent.
from bayes_opt_roe import (  # noqa: E402
    EvalResult,
    _band,
    _from_unit,
    _to_unit,
    fit_gp,
    optimize_ei,
)

FIG_DIR = Path(__file__).resolve().parent / "figures"
DIM_NAMES = ("delta_lambda_km", "delta_ex", "delta_ey", "delta_iy_km")

# Exploit-lean defaults for a small local box + expensive Orekit evals.
DEFAULT_N_INIT = 8
DEFAULT_N_ITER = 24
DEFAULT_EXPLORE_FRAC = 0.0
DEFAULT_LOCAL_FRAC = 0.1


# ---------------------------------------------------------------------------
# Seed / local box helpers
# ---------------------------------------------------------------------------


def _load_seed(
    path: Path,
    *,
    solution_rank: int | None,
    start_idx: int | None,
) -> dict:
    data = json.loads(path.read_text())
    if isinstance(data, dict):
        rows = [data]
    else:
        rows = list(data)
    if not rows:
        raise SystemExit(f"No solutions in {path}")

    if start_idx is not None:
        matches = [r for r in rows if int(r.get("start_idx", -1)) == int(start_idx)]
        if not matches:
            raise SystemExit(f"No solution with start_idx={start_idx} in {path}")
        return matches[0]
    if solution_rank is not None:
        matches = [
            r for r in rows if int(r.get("solution_rank", -1)) == int(solution_rank)
        ]
        if matches:
            return matches[0]
        # solutions.json ranks are 1-based and ordered; also allow positional.
        if 1 <= solution_rank <= len(rows):
            return rows[solution_rank - 1]
        raise SystemExit(f"No solution with solution_rank={solution_rank} in {path}")
    return rows[0]


def _seed_x_phys(row: dict) -> np.ndarray:
    return np.array(
        [
            float(row["delta_lambda_km"]),
            float(row["delta_ex"]),
            float(row["delta_ey"]),
            float(row["delta_iy_km"]),
        ],
        dtype=float,
    )


def local_envelope_phys(
    x0: np.ndarray,
    global_envelope: np.ndarray,
    *,
    local_frac: float = DEFAULT_LOCAL_FRAC,
) -> np.ndarray:
    """Axis-aligned box centered on ``x0`` with width ``local_frac`` of global span."""
    x0 = np.asarray(x0, dtype=float).reshape(4)
    half = 0.5 * local_frac * (global_envelope[:, 1] - global_envelope[:, 0])
    lo = np.maximum(x0 - half, global_envelope[:, 0])
    hi = np.minimum(x0 + half, global_envelope[:, 1])
    # Ensure non-empty after clipping.
    hi = np.maximum(hi, lo + 1e-12)
    return np.column_stack([lo, hi])


def farthest_corner_from_origin(envelope_phys: np.ndarray) -> np.ndarray:
    """
    Corner of the local box farthest from the ROE origin in envelope-normalized L2.

    Using the *global* envelope span for normalization keeps δλ [km] and δe
    comparable when picking which corner is "farthest from the chief."
    """
    lo = envelope_phys[:, 0]
    hi = envelope_phys[:, 1]
    # Normalize with this box's own span (local); distance to global origin in
    # unit coords of the local box still prefers large |ROE| corners.
    span = np.where(hi - lo > 0.0, hi - lo, 1.0)
    best = None
    best_d = -1.0
    for bits in range(16):
        corner = np.array(
            [lo[k] if (bits >> k) & 1 == 0 else hi[k] for k in range(4)],
            dtype=float,
        )
        # Distance from chief (ROE = 0) in units of local half-widths.
        d = float(np.linalg.norm(corner / (0.5 * span)))
        if d > best_d:
            best_d = d
            best = corner
    assert best is not None
    return best


# ---------------------------------------------------------------------------
# Orekit compliance scorer
# ---------------------------------------------------------------------------


def _build_orekit_specular_catalog(
    r_chief_eci_m: np.ndarray,
    times_s: np.ndarray,
    period: float,
    tx: TxConstellationPropagator,
    *,
    max_incidence_rad: float | None = None,
) -> SpecularCatalog:
    """Build LOS-gated specular catalog from Orekit chief ECI history."""
    dyn_times = _dyn_times(times_s)
    r_chief = eci_to_ecef_batch(r_chief_eci_m, dyn_times)
    return catalog_from_chief_ecef(
        r_chief,
        times_s,
        period,
        tx,
        dyn_times=dyn_times,
        progress_label="Orekit specular catalog",
        max_incidence_rad=max_incidence_rad,
    )


@dataclass
class OrekitRefineScorer:
    """Orekit chief (cached) + Orekit deputy per ROE → compliance C."""

    chief: object
    names: list[str]
    times_s: np.ndarray
    period: float
    t_final: float
    sample_dt_s: float
    orekit_cfg: OrekitPropagationConfig
    r_chief_eci_m: np.ndarray
    v_chief_eci_mps: np.ndarray
    sigma_min: float
    overlap_alpha: float | None = None
    max_incidence_rad: float | None = None
    delay_bins_m: dict[str, float] = field(default_factory=dict)
    outer_rings_m: dict[str, float | None] = field(default_factory=dict)
    catalogs: dict[str, SpecularCatalog] = field(default_factory=dict)

    @classmethod
    def build(
        cls,
        chief,
        constellation_names: list[str],
        *,
        n_orbits: float,
        sample_dt_s: float,
        sigma_min: float,
        orekit_cfg: OrekitPropagationConfig | None = None,
        overlap_alpha: float | None = None,
        max_incidence_deg: float = MAX_INCIDENCE_DEG,
    ) -> "OrekitRefineScorer":
        cfg = orekit_cfg or OrekitPropagationConfig(enable_third_body=True)
        max_inc = float(np.deg2rad(max_incidence_deg))
        a = float(chief.a)
        period = 2.0 * np.pi * np.sqrt(a**3 / MU_EARTH)
        t_final = float(n_orbits) * period
        times_s = np.arange(0.0, t_final + 0.5 * sample_dt_s, sample_dt_s)

        print("Propagating Orekit chief (once)...", flush=True)
        print(
            "  Orekit ICs: mean-line classical → Kozai-forward osculating → ECI "
            "(matches inverse Kozai used for CYG02 mean-line extraction)",
            flush=True,
        )
        t0 = time.perf_counter()
        r_c0, v_c0 = classical_mean_to_eci_osculating(chief)
        ok_c = orekit_propagate_rv_history(
            r_c0, v_c0, EPOCH_UTC, times_s, config=cfg, include_osculating=False
        )
        print(f"  chief Orekit prop: {time.perf_counter() - t0:.1f} s", flush=True)

        scorer = cls(
            chief=chief,
            names=[n.strip() for n in constellation_names],
            times_s=times_s,
            period=period,
            t_final=t_final,
            sample_dt_s=float(sample_dt_s),
            orekit_cfg=cfg,
            r_chief_eci_m=np.asarray(ok_c["pos_eci_m"], dtype=float),
            v_chief_eci_mps=np.asarray(ok_c["vel_eci_mps"], dtype=float),
            sigma_min=float(sigma_min),
            overlap_alpha=None if overlap_alpha is None else float(overlap_alpha),
            max_incidence_rad=max_inc,
        )
        dyn_times = _dyn_times(times_s)
        omega = np.array([0.0, 0.0, EARTH_ROT_RATE])
        r_c_ecef = eci_to_ecef_batch(scorer.r_chief_eci_m, dyn_times)
        v_c_ecef = eci_to_ecef_batch(scorer.v_chief_eci_mps, dyn_times) - np.cross(
            omega, r_c_ecef
        )
        for name in scorer.names:
            print(f"Building Orekit specular catalog for {name}...", flush=True)
            tx = TxConstellationPropagator.from_socrates(name)
            cat = _build_orekit_specular_catalog(
                scorer.r_chief_eci_m,
                times_s,
                period,
                tx,
                max_incidence_rad=max_inc,
            )
            attach_kappa_geometry(cat, v_c_ecef, tx, dyn_times)
            scorer.delay_bins_m[name] = delay_bin_m(name)
            scorer.outer_rings_m[name] = (
                outer_ring_path_m(name) if scorer.overlap_alpha is not None else None
            )
            ov = ""
            if scorer.overlap_alpha is not None:
                ov = (
                    f", overlap α={scorer.overlap_alpha:g}"
                    f" × {scorer.outer_rings_m[name]:.1f} m path"
                )
            print(
                f"  {name}: delay bin {scorer.delay_bins_m[name]:.3f} m, "
                f"σ≥{scorer.sigma_min:.4f}{ov}",
                flush=True,
            )
            scorer.catalogs[name] = cat
            print(
                f"  {name}: epochs={cat.times_s.size}, viable={cat.n_viable}, "
                f"los_rejects={cat.n_los_fail}",
                flush=True,
            )
        return scorer

    def evaluate(self, x_phys: np.ndarray) -> EvalResult:
        ev, _, _ = self.evaluate_detailed(x_phys)
        return ev

    def evaluate_detailed(
        self, x_phys: np.ndarray
    ) -> tuple[EvalResult, np.ndarray, np.ndarray]:
        """Return (EvalResult, σ samples, deputy ECI positions [m])."""
        x = np.asarray(x_phys, dtype=float).reshape(4)
        delta = _delta0(
            float(self.chief.a),
            dlambda_m=float(x[0]) * 1000.0,
            dex=float(x[1]),
            dey=float(x[2]),
            diy_m=float(x[3]) * 1000.0,
        )
        dep0 = reconstruct_deputy_from_relative(self.chief, delta)
        r_d0, v_d0 = classical_mean_to_eci_osculating(dep0)
        t0 = time.perf_counter()
        try:
            ok_d = orekit_propagate_rv_history(
                r_d0,
                v_d0,
                EPOCH_UTC,
                self.times_s,
                config=self.orekit_cfg,
                include_osculating=False,
            )
        except Exception as exc:
            # Some nearby deputies make the Cowell step collapse (the requested
            # step falls through the floor and keeps shrinking). That design is
            # not a score; record it as C=0 and keep the search going.
            print(
                f"  deputy propagation failed ({type(exc).__name__}: {exc}); "
                f"|r|={np.linalg.norm(r_d0)/1e3:.1f} km "
                f"|v|={np.linalg.norm(v_d0)/1e3:.3f} km/s; scoring C=0",
                flush=True,
            )
            self.last_kappa = np.zeros(0, dtype=float)
            return (
                EvalResult(
                    x_phys=x.copy(),
                    C_band=0.0,
                    n_viable=0,
                    C_kappa=0.0,
                ),
                np.zeros(0, dtype=float),
                np.zeros((0, 3), dtype=float),
            )
        prop_s = time.perf_counter() - t0
        r_d_eci = np.asarray(ok_d["pos_eci_m"], dtype=float)
        dyn_times = _dyn_times(self.times_s)
        r_d_ecef = eci_to_ecef_batch(r_d_eci, dyn_times)

        kap_parts: list[np.ndarray] = []
        by_c: dict[str, dict[str, float]] = {}
        for name, cat in self.catalogs.items():
            kap = kappa_for_catalog(
                cat,
                r_d_ecef,
                self.delay_bins_m[name],
                outer_ring_path_m=self.outer_rings_m[name],
                overlap_alpha=self.overlap_alpha,
            )
            c_sigma = (
                float(np.mean(np.nan_to_num(kap, nan=-1.0) >= self.sigma_min))
                if kap.size
                else float("nan")
            )
            by_c[name] = {
                "C_band": c_sigma,
                "n_viable": float(kap.size),
                "C_kappa": c_sigma,
            }
            kap_parts.append(kap)

        kap_all = np.concatenate(kap_parts) if kap_parts else np.zeros(0, dtype=float)
        c_kappa = (
            float(np.mean(np.nan_to_num(kap_all, nan=-1.0) >= self.sigma_min))
            if kap_all.size
            else float("nan")
        )
        self.last_kappa = kap_all
        _ = prop_s
        return (
            EvalResult(
                x_phys=x.copy(),
                C_band=c_kappa,
                n_viable=int(kap_all.size),
                C_kappa=c_kappa,
                by_constellation=by_c,
            ),
            kap_all,
            r_d_eci,
        )

    def distance_span_km(self, r_dep_eci_m: np.ndarray) -> tuple[float, float]:
        """Min and max |Δr| [km] of an Orekit deputy on the scoring time grid."""
        rtn = self.relative_rtn_km(r_dep_eci_m)
        dist = np.linalg.norm(rtn, axis=1)
        return float(np.min(dist)), float(np.max(dist))

    def relative_rtn_km(self, r_dep_eci_m: np.ndarray) -> np.ndarray:
        """Orekit chief/deputy Cartesian → Hill RTN [km] on the scoring time grid."""
        return (
            _true_relative_rtn(
                self.r_chief_eci_m, self.v_chief_eci_mps, r_dep_eci_m
            )
            / 1000.0
        )

    def relative_rtn_dense_km(
        self,
        x_phys: np.ndarray,
        *,
        plot_dt_s: float = 30.0,
    ) -> tuple[np.ndarray, np.ndarray]:
        """
        Fine-timestep Orekit RTN for visualization only.

        Specular / compliance scoring continues to use ``self.times_s``
        (typically 300 s). This helper re-propagates chief+deputy on a denser
        grid so trajectory plots look continuous.
        """
        dt = float(plot_dt_s)
        if dt <= 0.0:
            raise ValueError("plot_dt_s must be positive")
        times = np.arange(0.0, float(self.t_final) + 0.5 * dt, dt)
        x = np.asarray(x_phys, dtype=float).reshape(4)
        delta = _delta0(
            float(self.chief.a),
            dlambda_m=float(x[0]) * 1000.0,
            dex=float(x[1]),
            dey=float(x[2]),
            diy_m=float(x[3]) * 1000.0,
        )
        dep0 = reconstruct_deputy_from_relative(self.chief, delta)
        r_c0, v_c0 = classical_mean_to_eci_osculating(self.chief)
        r_d0, v_d0 = classical_mean_to_eci_osculating(dep0)
        print(
            f"  dense RTN plot prop: dt={dt:g} s, n={times.size} samples...",
            flush=True,
        )
        t0 = time.perf_counter()
        ok_c = orekit_propagate_rv_history(
            r_c0,
            v_c0,
            EPOCH_UTC,
            times,
            config=self.orekit_cfg,
            include_osculating=False,
        )
        ok_d = orekit_propagate_rv_history(
            r_d0,
            v_d0,
            EPOCH_UTC,
            times,
            config=self.orekit_cfg,
            include_osculating=False,
        )
        print(f"  dense RTN plot prop done ({time.perf_counter() - t0:.1f} s)", flush=True)
        rtn = (
            _true_relative_rtn(
                np.asarray(ok_c["pos_eci_m"], dtype=float),
                np.asarray(ok_c["vel_eci_mps"], dtype=float),
                np.asarray(ok_d["pos_eci_m"], dtype=float),
            )
            / 1000.0
        )
        return times, rtn


# ---------------------------------------------------------------------------
# Init + BO
# ---------------------------------------------------------------------------


def _qmc_in_box(
    n: int,
    envelope_phys: np.ndarray,
    rng: np.random.Generator,
    *,
    constraints: DistanceConstraints | None,
    max_attempts: int = 100_000,
) -> np.ndarray:
    """Halton samples in the local box; optional feasibility rejection."""
    from scipy.stats import qmc

    engine = qmc.Halton(d=4, scramble=True, seed=int(rng.integers(0, 2**31 - 1)))
    X: list[np.ndarray] = []
    attempts = 0
    checked = 0
    while len(X) < n and attempts < max_attempts:
        u = engine.random(1)[0]
        attempts += 1
        x = envelope_phys[:, 0] + u * (envelope_phys[:, 1] - envelope_phys[:, 0])
        if constraints is not None:
            checked += 1
            if not constraints.is_feasible(x):
                continue
        X.append(x)
    if len(X) < n:
        raise RuntimeError(
            f"Only {len(X)}/{n} local QMC samples after {attempts} attempts "
            f"({checked} feasibility checks)."
        )
    print(
        f"  local QMC: {len(X)} points, {attempts} Halton draws"
        + (f", {checked} feasibility checks" if constraints is not None else ", no distance checks"),
        flush=True,
    )
    return np.vstack(X)


def build_init_design(
    x_seed: np.ndarray,
    local_envelope: np.ndarray,
    *,
    n_init: int,
    rng: np.random.Generator,
    constraints: DistanceConstraints | None,
) -> np.ndarray:
    """First point = seed; remaining = QMC in the local box."""
    if n_init < 1:
        raise ValueError("n_init must be >= 1")
    X = [np.asarray(x_seed, dtype=float).reshape(4)]
    if n_init == 1:
        return np.vstack(X)
    rest = _qmc_in_box(
        n_init - 1,
        local_envelope,
        rng,
        constraints=constraints,
    )
    # Drop accidental near-duplicates of the seed.
    keep = []
    for row in rest:
        if np.linalg.norm(row - X[0]) < 1e-9:
            continue
        keep.append(row)
    while len(keep) < n_init - 1:
        extra = _qmc_in_box(1, local_envelope, rng, constraints=constraints)
        if np.linalg.norm(extra[0] - X[0]) >= 1e-9:
            keep.append(extra[0])
    return np.vstack([X[0], *keep[: n_init - 1]])


def run_local_refine(
    scorer: OrekitRefineScorer,
    *,
    x_seed: np.ndarray,
    local_envelope: np.ndarray,
    constraints: DistanceConstraints | None,
    n_init: int,
    n_iter: int,
    seed: int,
    xi: float,
    explore_frac: float,
) -> list[EvalResult]:
    rng = np.random.default_rng(seed)
    n_explore = max(0, int(round(explore_frac * n_iter)))
    explore_iters = (
        set(rng.choice(n_iter, size=n_explore, replace=False)) if n_explore else set()
    )

    print(
        f"Local DOE: 1 seed + {n_init - 1} QMC "
        f"(feasibility={'skipped' if constraints is None else constraints.method})",
        flush=True,
    )
    X0 = build_init_design(
        x_seed,
        local_envelope,
        n_init=n_init,
        rng=rng,
        constraints=constraints,
    )

    history: list[EvalResult] = []
    for i, x in enumerate(X0):
        t0 = time.perf_counter()
        ev = scorer.evaluate(x)
        dt = time.perf_counter() - t0
        history.append(ev)
        tag = "seed" if i == 0 else f"init {i}/{n_init - 1}"
        print(
            f"  {tag}: C={ev.C_band:.4f}  "
            f"x=({x[0]:.2f},{x[1]:.5f},{x[2]:.5f},{x[3]:.2f})  "
            f"n={ev.n_viable}  ({dt:.1f}s)",
            flush=True,
        )

    for it in range(n_iter):
        X_hist = np.vstack([h.x_phys for h in history])
        y = np.array([h.C_band for h in history], dtype=float)
        y = np.nan_to_num(y, nan=0.0)
        X_unit = _to_unit(X_hist, local_envelope)
        gp = fit_gp(X_unit, y)
        y_best = float(np.max(y))

        if it in explore_iters:
            acq = "explore"
            # Random feasible (or free) draw in the local box.
            for _ in range(200):
                u = rng.random(4)
                x_try = _from_unit(u, local_envelope).ravel()
                if constraints is None or constraints.is_feasible(x_try):
                    x_next = x_try
                    break
            else:
                x_next = X_hist[int(np.argmax(y))].copy()
        else:
            acq = "ei"
            u_next = optimize_ei(gp, y_best, xi=xi, rng=rng)
            x_next = _from_unit(u_next, local_envelope).ravel()
            if constraints is not None and not constraints.is_feasible(x_next):
                # Project toward the seed (known-feasible) until feasible.
                for s in np.linspace(0.9, 0.0, 10):
                    x_try = x_seed + s * (x_next - x_seed)
                    if constraints.is_feasible(x_try):
                        x_next = x_try
                        break
                else:
                    x_next = x_seed.copy()

        t0 = time.perf_counter()
        ev = scorer.evaluate(x_next)
        dt = time.perf_counter() - t0
        history.append(ev)
        best = max(h.C_band for h in history if np.isfinite(h.C_band))
        print(
            f"  BO {it + 1}/{n_iter} [{acq}]: C={ev.C_band:.4f} (best={best:.4f})  "
            f"ℓ={[f'{v:.2f}' for v in gp.lengthscales]}  "
            f"x=({x_next[0]:.2f},{x_next[1]:.5f},{x_next[2]:.5f},{x_next[3]:.2f})  "
            f"({dt:.1f}s)",
            flush=True,
        )

    if n_explore:
        print(
            f"BO exploration injections: {n_explore}/{n_iter}",
            flush=True,
        )
    return history


# ---------------------------------------------------------------------------
# I/O
# ---------------------------------------------------------------------------


def _slug(names: list[str]) -> str:
    return "_".join(n.lower() for n in names)


def _plot_relative_dynamics_3d(
    times_s: np.ndarray,
    rtn_km: np.ndarray,
    *,
    title: str,
) -> plt.Figure:
    fig = plt.figure(figsize=(11.5, 8.5))
    gs = fig.add_gridspec(2, 2, height_ratios=[2.4, 1.0], hspace=0.32, wspace=0.28)
    ax3d = fig.add_subplot(gs[0, :], projection="3d")
    ax_rt = fig.add_subplot(gs[1, 0])
    ax_rn = fig.add_subplot(gs[1, 1])

    r, t, n = rtn_km[:, 0], rtn_km[:, 1], rtn_km[:, 2]
    days = times_s / 86400.0
    ax3d.plot(n, t, r, color="tab:green", lw=1.2, label="Orekit relative")
    ax3d.scatter([n[0]], [t[0]], [r[0]], color="tab:green", marker="o", s=28)
    ax3d.scatter([n[-1]], [t[-1]], [r[-1]], color="tab:red", marker="x", s=40)
    # Equal-ish box around N/T with R free
    nt_span = max(float(np.ptp(n)), float(np.ptp(t)), 1.0)
    r_span = max(float(np.ptp(r)), 1.0)
    n_mid = 0.5 * (float(n.min()) + float(n.max()))
    t_mid = 0.5 * (float(t.min()) + float(t.max()))
    pad = 0.1
    half = 0.5 * nt_span * (1.0 + 2.0 * pad)
    ax3d.set_xlim(n_mid - half, n_mid + half)
    ax3d.set_ylim(t_mid - half, t_mid + half)
    ax3d.set_zlim(float(r.min()) - pad * r_span, float(r.max()) + pad * r_span)
    ax3d.set_xlabel("N [km]")
    ax3d.set_ylabel("T [km]")
    ax3d.set_zlabel("R [km]")
    ax3d.view_init(elev=28, azim=-60)
    ax3d.set_title("Relative trajectory in chief RTN")
    ax3d.legend(loc="upper left", fontsize=8)

    ax_rt.plot(t, r, color="tab:green", lw=1.1)
    ax_rt.set_xlabel("T [km]")
    ax_rt.set_ylabel("R [km]")
    ax_rt.set_title("R–T")
    ax_rt.grid(True, alpha=0.3)
    ax_rt.set_aspect("equal", adjustable="datalim")

    ax_rn.plot(days, np.linalg.norm(rtn_km, axis=1), color="tab:green", lw=1.1)
    ax_rn.set_xlabel("Time since epoch [days]")
    ax_rn.set_ylabel("|Δr| [km]")
    ax_rn.set_title("Separation magnitude")
    ax_rn.grid(True, alpha=0.3)

    fig.suptitle(title, fontsize=11)
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    return fig


def _save_refine(
    history: list[EvalResult],
    *,
    scorer: OrekitRefineScorer,
    args: argparse.Namespace,
    names: list[str],
    x_seed: np.ndarray,
    seed_row: dict,
    local_envelope: np.ndarray,
    corner_feasible: bool,
    n_init: int,
) -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    band = _band(args)
    slug = _slug(names)
    tag = f"_{args.tag}" if args.tag else ""
    stem = f"refine_orekit_C{band}_{slug}{tag}"
    csv_path = FIG_DIR / f"{stem}.csv"
    best_path = FIG_DIR / f"{stem}_best.json"
    meta_path = FIG_DIR / f"{stem}_meta.json"
    fig_path = FIG_DIR / f"{stem}.png"
    rtn_path = FIG_DIR / f"{stem}_relative_rtn.png"

    rows = []
    for i, h in enumerate(history):
        row = {
            "eval_idx": i,
            "phase": "seed" if i == 0 else ("init" if i < n_init else "bo"),
            **{DIM_NAMES[k]: float(h.x_phys[k]) for k in range(4)},
            f"C_{band}": h.C_band,
            "C_kappa": h.C_kappa,
            "n_viable": h.n_viable,
        }
        for cname, st in h.by_constellation.items():
            row[f"C_{band}_{cname}"] = st["C_band"]
            row[f"n_viable_{cname}"] = st["n_viable"]
        rows.append(row)

    with csv_path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    best_i = int(np.nanargmax([h.C_band for h in history]))
    best_path.write_text(json.dumps(rows[best_i], indent=2))
    meta = {
        "seed_source": str(args.solutions),
        "seed_row": {k: seed_row[k] for k in seed_row if k in (
            "solution_rank", "start_idx", "start_seed",
            "delta_lambda_km", "delta_ex", "delta_ey", "delta_iy_km",
            f"C_{band}",
        ) or k.startswith("C_")},
        "x_seed": x_seed.tolist(),
        "local_envelope": local_envelope.tolist(),
        "local_frac": args.local_frac,
        "corner_feasible_skip_checks": corner_feasible,
        "n_init": n_init,
        "n_iter": args.n_iter,
        "explore_frac": args.explore_frac,
        "r_cut": args.r_cut,
        "sigma_min": args.sigma_min,
        "overlap_alpha": getattr(args, "overlap_alpha", None),
        "constellations": names,
        "dynamics": "orekit_cowell",
        "orekit_ics": "kozai_forward_mean_to_osculating",
        "chief_sat": (
            None
            if args.chief_elements is not None or args.chief_tle is not None
            else int(args.chief_sat)
        ),
        "chief_a_m": float(scorer.chief.a),
        "chief_e": float(scorer.chief.e),
        "chief_i_rad": float(scorer.chief.i),
        "chief_raan_rad": float(scorer.chief.Omega),
        "chief_argp_rad": float(scorer.chief.omega),
        "chief_M_rad": float(scorer.chief.M),
        "epoch_utc": EPOCH_UTC.isoformat(),
        "n_orbits": float(scorer.t_final / scorer.period),
        "baselines": [],
    }
    fixed_roes: list[np.ndarray] = [
        np.array([float(dl), 0.0, 0.0, 0.0]) for dl in args.baseline_dlambda_km
    ]
    fixed_roes.extend(
        np.asarray(roe, dtype=float).reshape(4) for roe in getattr(args, "baseline_roe", [])
    )
    for x_base in fixed_roes:
        t0 = time.perf_counter()
        ev, _, r_d = scorer.evaluate_detailed(x_base)
        d_min, d_max = scorer.distance_span_km(r_d)
        print(
            f"Baseline δλ={x_base[0]:+.3f} km, δe=({x_base[1]:+.6f},{x_base[2]:+.6f}), "
            f"δi_y={x_base[3]:+.3f} km: C={ev.C_band:.4f}  "
            f"|Δr|=[{d_min:.3f},{d_max:.3f}] km  "
            f"({time.perf_counter() - t0:.1f}s)",
            flush=True,
        )
        meta["baselines"].append(
            {
                "delta_lambda_km": float(x_base[0]),
                "delta_ex": float(x_base[1]),
                "delta_ey": float(x_base[2]),
                "delta_iy_km": float(x_base[3]),
                f"C_{band}": ev.C_band,
                "C_kappa": ev.C_kappa,
                "n_viable": ev.n_viable,
                "d_min_km": d_min,
                "d_max_km": d_max,
                **{f"C_{band}_{k}": v["C_band"] for k, v in ev.by_constellation.items()},
            }
        )
    print("Re-evaluating best design for the report...", flush=True)
    best_ev, _, r_best = scorer.evaluate_detailed(history[best_i].x_phys)
    d_min, d_max = scorer.distance_span_km(r_best)
    meta["best_C"] = best_ev.C_band
    meta["best_C_kappa"] = best_ev.C_kappa
    meta["best_d_min_km"] = d_min
    meta["best_d_max_km"] = d_max
    meta["best_x"] = history[best_i].x_phys.tolist()
    meta_path.write_text(json.dumps(meta, indent=2))

    cs = np.nan_to_num(np.array([h.C_band for h in history], dtype=float), nan=0.0)
    X = np.vstack([h.x_phys for h in history])
    best_so_far = np.maximum.accumulate(cs)
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.5))
    axes[0].axvline(n_init - 0.5, color="0.6", ls="--", lw=1.0, label="end of DOE")
    axes[0].plot(cs, "o-", ms=3.5, lw=1.0, color="0.35", label="evaluated C")
    axes[0].plot(best_so_far, "-", lw=2.0, color="tab:red", label="best so far")
    axes[0].scatter([0], [cs[0]], s=80, c="cyan", zorder=5, label="seed")
    axes[0].set_xlabel("Evaluation index")
    c_tex = rf"$C(R\geq {args.r_cut:g})$"
    axes[0].set_ylabel(c_tex)
    axes[0].set_ylim(0.0, 1.0)
    axes[0].grid(True, alpha=0.3)
    axes[0].legend(loc="best", fontsize=8)
    axes[0].set_title("Local Orekit refine progress")

    sc = axes[1].scatter(
        X[:, 0], X[:, 3], c=cs, cmap="hot", vmin=0.0, vmax=1.0,
        s=40, edgecolors="0.2", linewidths=0.3,
    )
    axes[1].scatter(
        [x_seed[0]], [x_seed[3]], s=140, facecolors="none",
        edgecolors="cyan", linewidths=2.0, label="seed",
    )
    axes[1].scatter(
        [X[best_i, 0]], [X[best_i, 3]], s=140, facecolors="none",
        edgecolors="lime", linewidths=2.0, label="best",
    )
    axes[1].plot(
        [
            local_envelope[0, 0], local_envelope[0, 1],
            local_envelope[0, 1], local_envelope[0, 0], local_envelope[0, 0],
        ],
        [
            local_envelope[3, 0], local_envelope[3, 0],
            local_envelope[3, 1], local_envelope[3, 1], local_envelope[3, 0],
        ],
        "c--", lw=1.0, alpha=0.8, label="local box (λ–i_y)",
    )
    fig.colorbar(sc, ax=axes[1], pad=0.02, label=c_tex)
    axes[1].set_xlabel(r"$\delta\lambda$ [km]")
    axes[1].set_ylabel(r"$\delta i_y$ [km]")
    axes[1].set_title("Local refine evaluations")
    axes[1].legend(loc="best", fontsize=8)
    axes[1].grid(True, alpha=0.3)

    obj = rf"$C=P(R(\sigma)\geq{args.r_cut:g})$"
    if args.overlap_alpha is not None:
        obj = rf"$C=P(R(\sigma)\geq{args.r_cut:g},\,\alpha={args.overlap_alpha:g})$"
    fig.suptitle(
        f"Orekit local refine ({', '.join(names)})  {obj}; "
        f"box={args.local_frac:g}×envelope; "
        f"{n_init} init + {args.n_iter} BO; explore={args.explore_frac:g}",
        fontsize=11,
    )
    fig.tight_layout(rect=(0, 0, 1, 0.92))
    fig.savefig(fig_path, dpi=160)
    plt.close(fig)

    plot_dt = float(getattr(args, "plot_dt_s", 30.0))
    times_plot, rtn_km = scorer.relative_rtn_dense_km(
        history[best_i].x_phys, plot_dt_s=plot_dt
    )
    rtn_fig = _plot_relative_dynamics_3d(
        times_plot,
        rtn_km,
        title=(
            f"Orekit relative dynamics — best refine design ({', '.join(names)})\n"
            f"|Δr| ∈ [{np.min(np.linalg.norm(rtn_km, axis=1)):.1f}, "
            f"{np.max(np.linalg.norm(rtn_km, axis=1)):.1f}] km; "
            f"plot dt={plot_dt:g} s (scoring dt={scorer.sample_dt_s:g} s)"
        ),
    )
    rtn_fig.savefig(rtn_path, dpi=160)
    plt.close(rtn_fig)

    print(f"Saved: {csv_path}", flush=True)
    print(f"Saved: {best_path}", flush=True)
    print(f"Saved: {meta_path}", flush=True)
    print(f"Saved: {fig_path}", flush=True)
    print(f"Saved: {rtn_path}", flush=True)
    print(
        f"Best C={history[best_i].C_band:.4f} at "
        f"δλ={history[best_i].x_phys[0]:.2f}, δe_x={history[best_i].x_phys[1]:.5f}, "
        f"δe_y={history[best_i].x_phys[2]:.5f}, δi_y={history[best_i].x_phys[3]:.2f}",
        flush=True,
    )


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------


def _parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    p.add_argument(
        "--solutions",
        type=Path,
        required=True,
        help="Multi-start *_solutions.json or *_best.json path",
    )
    p.add_argument(
        "--solution-rank",
        type=int,
        default=None,
        help="1-based solution_rank from solutions.json (default: first / rank 1)",
    )
    p.add_argument(
        "--start-idx",
        type=int,
        default=None,
        help="Select by multi-start start_idx instead of solution_rank",
    )
    p.add_argument("--constellations", nargs="+", default=["MUOS"])
    p.add_argument(
        "--r-cut",
        type=float,
        default=0.873,
        help="Specular point counts when R(σ) is at least this resolved-pair fraction",
    )
    p.add_argument(
        "--overlap-alpha",
        type=float,
        default=None,
        help="Footprint overlap gate "
             "(deputy SP within α × the GPS three-chip glistening-zone radius)",
    )
    p.add_argument("--max-incidence-deg", type=float, default=MAX_INCIDENCE_DEG)
    p.add_argument(
        "--n-orbits",
        type=float,
        default=None,
        help="Chief-orbit window (default: repeating space track of the fleets)",
    )
    p.add_argument(
        "--local-frac",
        type=float,
        default=DEFAULT_LOCAL_FRAC,
        help="Local box half-width as a fraction of the global signed envelope span",
    )
    p.add_argument("--n-init", type=int, default=DEFAULT_N_INIT)
    p.add_argument("--n-iter", type=int, default=DEFAULT_N_ITER)
    p.add_argument("--explore-frac", type=float, default=DEFAULT_EXPLORE_FRAC)
    p.add_argument("--xi", type=float, default=0.0)
    p.add_argument("--seed", type=int, default=7)
    p.add_argument("--r-max-km", type=float, default=DEFAULT_R_MAX_KM)
    p.add_argument("--r-min-km", type=float, default=None)
    p.add_argument(
        "--force-distance-checks",
        action="store_true",
        help="Always use distance rejection, even if the farthest corner is feasible",
    )
    p.add_argument(
        "--plot-dt-s",
        type=float,
        default=10.0,
        help="Fine timestep [s] for relative-dynamics plots only (default 10). "
        "Specular scoring still uses SAMPLE_DT_S.",
    )
    p.add_argument("--tag", default="", help="Output filename suffix")
    p.add_argument(
        "--chief-sat",
        type=int,
        default=2,
        help="CYGNSS satellite number used as the chief (mean elements from its L1 file)",
    )
    add_chief_arguments(p)
    p.add_argument(
        "--baseline-dlambda-km",
        type=float,
        nargs="*",
        default=[],
        help="Also score pure along-track baselines (δλ only, other ROEs zero) with the "
        "same Orekit scorer; results are written to the meta JSON.",
    )
    p.add_argument(
        "--baseline-roe",
        type=float,
        nargs=4,
        action="append",
        default=[],
        metavar=("DLAMBDA_KM", "DEX", "DEY", "DIY_KM"),
        help="Also score this fixed ROE on the same Orekit specular catalog. "
        "Repeat for more than one. Yueh adjacent spacing is 0 0 0 0.1 "
        "(100 m cross-track amplitude).",
    )
    args = p.parse_args(argv)
    args.sigma_min = sigma_for_resolvable_fraction(args.r_cut)
    return args


def main(argv: list[str] | None = None) -> None:
    args = _parse_args(argv)
    names = list(args.constellations)

    seed_row = _load_seed(
        args.solutions,
        solution_rank=args.solution_rank if args.start_idx is None else None,
        start_idx=args.start_idx,
    )
    x_seed = _seed_x_phys(seed_row)
    print(
        f"Seed from {args.solutions}:\n"
        f"  start_idx={seed_row.get('start_idx')}  "
        f"rank={seed_row.get('solution_rank')}  "
        f"δλ={x_seed[0]:.3f} δe_x={x_seed[1]:.6f} "
        f"δe_y={x_seed[2]:.6f} δi_y={x_seed[3]:.3f}",
        flush=True,
    )

    chief = load_chief(args)
    print(f"Chief: {chief_label(args, chief)}", flush=True)
    if args.n_orbits is None:
        window = window_for_chief(chief, names)
        n_orbits = float(window.n_chief)
        print(format_window(window), flush=True)
    else:
        n_orbits = float(args.n_orbits)
    a = float(chief.a)
    r_min = args.r_min_km if args.r_min_km is not None else DEFAULT_R_MIN_KM
    dist = DistanceConstraints(
        a_m=a,
        r_max_km=float(args.r_max_km),
        r_min_km=r_min,
        method=DEFAULT_DISTANCE_METHOD,
        chief=chief,
    )
    global_env = sampling_envelope_phys(
        a,
        r_max_km=dist.r_max_km,
        chief=chief,
        method=DEFAULT_DISTANCE_METHOD,
        signed=True,
    )
    local_env = local_envelope_phys(x_seed, global_env, local_frac=args.local_frac)
    print("Local envelope (clipped to global):", flush=True)
    for k, name in enumerate(DIM_NAMES):
        print(
            f"  {name}: [{local_env[k, 0]:.6g}, {local_env[k, 1]:.6g}]  "
            f"(seed={x_seed[k]:.6g})",
            flush=True,
        )

    corner = farthest_corner_from_origin(local_env)
    corner_ok = dist.is_feasible(corner)
    d_lo, d_hi = dist.distance_range_km(corner)
    print(
        f"Farthest local corner from origin: "
        f"({corner[0]:.2f},{corner[1]:.5f},{corner[2]:.5f},{corner[3]:.2f})  "
        f"|Δr|=[{d_lo:.1f},{d_hi:.1f}] km  feasible={corner_ok}",
        flush=True,
    )
    skip_checks = corner_ok and not args.force_distance_checks
    if skip_checks:
        print(
            "Corner feasible → skipping distance checks for QMC/BO proposals "
            "(local box treated as fully feasible).",
            flush=True,
        )
        constraints: DistanceConstraints | None = None
    else:
        print(
            "Corner infeasible (or --force-distance-checks) → "
            "retaining propagated_rtn rejection sampling.",
            flush=True,
        )
        constraints = dist

    scorer = OrekitRefineScorer.build(
        chief,
        names,
        n_orbits=n_orbits,
        sample_dt_s=SAMPLE_DT_S,
        sigma_min=args.sigma_min,
        overlap_alpha=args.overlap_alpha,
        max_incidence_deg=args.max_incidence_deg,
    )

    history = run_local_refine(
        scorer,
        x_seed=x_seed,
        local_envelope=local_env,
        constraints=constraints,
        n_init=args.n_init,
        n_iter=args.n_iter,
        seed=args.seed,
        xi=args.xi,
        explore_frac=args.explore_frac,
    )
    _save_refine(
        history,
        scorer=scorer,
        args=args,
        names=names,
        x_seed=x_seed,
        seed_row=seed_row,
        local_envelope=local_env,
        corner_feasible=skip_checks,
        n_init=args.n_init,
    )


if __name__ == "__main__":
    main()
