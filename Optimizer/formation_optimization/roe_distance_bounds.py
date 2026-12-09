"""
ROE design bounds from chief–deputy separation over one relative cycle.

**Joint constraint (what matters):** for a ROE 4-vector
``(δλ, δe_x, δe_y, δi_y)``, the *combined* formation must satisfy
``d_min ≤ min_u |Δr(u)| ≤ max_u |Δr(u)| ≤ d_max`` over one cycle.

Per-DOF maxima (each other ROE held at zero) define a **signed sampling
envelope** ``[-max,+max]^4`` for QMC / rejection draws only. They are *not*
independent axis limits: the hyperrectangle is mostly jointly infeasible
because elements add in the full relative dynamics.

Use ``DistanceConstraints.is_feasible`` for the joint limit.
``sample_feasible_init`` builds the BO initial design.  strategy="qmc" uses a
Halton quasi-random sequence + rejection (uniform on the feasible set), with
orthant-aware monotone pruning of known-infeasible witnesses.
strategy="spacefill" uses a large random pool + farthest-point subsample.
BO iterations use expected improvement — not uniform sampling.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import TYPE_CHECKING, Literal

import numpy as np

if TYPE_CHECKING:
  from j2_roe_core import ClassicalElements

DistanceMethod = Literal["linear", "propagated_rtn", "propagated_eci"]
DEFAULT_R_MAX_KM = 50.0  # overlap gate keeps useful designs well inside 100 km
DEFAULT_R_MIN_KM: float | None = None  # optional minimum |Δr| over cycle [km]
DEFAULT_N_U = 720
DEFAULT_DISTANCE_METHOD: DistanceMethod = "propagated_rtn"
DIM_NAMES_PHYS = ("delta_lambda_km", "delta_ex", "delta_ey", "delta_iy_km")


@dataclass(frozen=True)
class RoeBounds:
  """Single-DOF extrema (others zero). Sampling envelope only — not a joint feasible box."""

  r_max_km: float
  a_m: float
  dlambda_max_m: float
  dex_max: float
  dey_max: float
  diy_max_m: float

  @property
  def dlambda_max_km(self) -> float:
    return self.dlambda_max_m / 1000.0

  @property
  def diy_max_km(self) -> float:
    return self.diy_max_m / 1000.0

  @property
  def bounds_phys(self) -> np.ndarray:
    """Signed sampling envelope [lower, upper] per DOF (not jointly feasible)."""
    return np.array(
      [
        [-self.dlambda_max_km, self.dlambda_max_km],
        [-self.dex_max, self.dex_max],
        [-self.dey_max, self.dey_max],
        [-self.diy_max_km, self.diy_max_km],
      ],
      dtype=float,
    )


@dataclass(frozen=True)
class DistanceConstraints:
  """Joint min/max |Δr| over one relative cycle for a full ROE 4-vector."""

  a_m: float
  r_max_km: float = DEFAULT_R_MAX_KM
  r_min_km: float | None = DEFAULT_R_MIN_KM
  method: DistanceMethod = DEFAULT_DISTANCE_METHOD
  chief: ClassicalElements | None = None
  n_u: int = DEFAULT_N_U

  def roe_kwargs(self, x_phys: np.ndarray) -> dict[str, float]:
    x = np.asarray(x_phys, dtype=float).reshape(4)
    return dict(
      dlambda_m=float(x[0]) * 1000.0,
      dex=float(x[1]),
      dey=float(x[2]),
      diy_m=float(x[3]) * 1000.0,
    )

  def distance_range_km(self, x_phys: np.ndarray) -> tuple[float, float]:
    kw = self.roe_kwargs(x_phys)
    if self.method == "linear":
      dist = rtn_km_over_cycle(self.a_m, n_u=self.n_u, **kw)
      return float(np.min(dist)), float(np.max(dist))
    if self.chief is None:
      raise ValueError(f"chief is required when method={self.method!r}")
    if self.method == "propagated_eci":
      return _distance_range_km_propagated_eci(self.chief, kw, n_u=self.n_u)
    return _distance_range_km_propagated_rtn(self.chief, kw, n_u=self.n_u)

  def is_feasible(self, x_phys: np.ndarray) -> bool:
    d_min, d_max = self.distance_range_km(x_phys)
    if d_max > self.r_max_km + 1e-9:
      return False
    if self.r_min_km is not None and d_min < float(self.r_min_km) - 1e-9:
      return False
    return True


@dataclass(frozen=True)
class NoDistanceConstraints:
  """
  Always-feasible stand-in for ``DistanceConstraints``.

  Keeps the same attribute surface so BO / sampling code paths stay unchanged.
  ``distance_range_km`` still evaluates |Δr| for logging only.
  """

  a_m: float
  r_max_km: float = float("inf")
  r_min_km: float | None = None
  method: DistanceMethod = DEFAULT_DISTANCE_METHOD
  chief: ClassicalElements | None = None
  n_u: int = DEFAULT_N_U

  def roe_kwargs(self, x_phys: np.ndarray) -> dict[str, float]:
    x = np.asarray(x_phys, dtype=float).reshape(4)
    return dict(
      dlambda_m=float(x[0]) * 1000.0,
      dex=float(x[1]),
      dey=float(x[2]),
      diy_m=float(x[3]) * 1000.0,
    )

  def distance_range_km(self, x_phys: np.ndarray) -> tuple[float, float]:
    # Skip |Δr| evaluation during BO — constraint is off; logging shows NaN.
    return float("nan"), float("nan")

  def is_feasible(self, x_phys: np.ndarray) -> bool:
    return True


def sampling_envelope_phys(
  a_m: float,
  *,
  r_max_km: float = DEFAULT_R_MAX_KM,
  n_u: int = DEFAULT_N_U,
  method: DistanceMethod = DEFAULT_DISTANCE_METHOD,
  chief: ClassicalElements | None = None,
  signed: bool = True,
) -> np.ndarray:
  """
  Per-DOF maxima (others zero) — outer box for rejection/QMC sampling only.

  Default is the signed envelope ``[-max,+max]`` on each free ROE. Pass
  ``signed=False`` only for diagnostic positive-orthant plots.
  """
  b = separable_roe_bounds(
    a_m, r_max_km=r_max_km, n_u=n_u, method=method, chief=chief
  )
  if signed:
    return b.bounds_phys
  return np.array(
    [
      [0.0, b.dlambda_max_km],
      [0.0, b.dex_max],
      [0.0, b.dey_max],
      [0.0, b.diy_max_km],
    ],
    dtype=float,
  )


def project_to_feasible(
  x_phys: np.ndarray,
  constraints: DistanceConstraints,
  *,
  tol: float = 1e-4,
) -> np.ndarray:
  """
  Scale x from the origin onto the joint feasibility boundary (largest s in [0,1]).

  Assumes s=0 is feasible. Returns s*x with s chosen so max_u|Δr| ≤ r_max (and
  min_u|Δr| ≥ r_min when set).
  """
  x = np.asarray(x_phys, dtype=float).reshape(4)
  if np.all(np.abs(x) < 1e-15):
    return x.copy()
  if constraints.is_feasible(x):
    return x.copy()
  lo, hi = 0.0, 1.0
  if not constraints.is_feasible(hi * x):
    # Even unit scale in envelope direction is infeasible — shrink to boundary.
    while hi - lo > tol:
      mid = 0.5 * (lo + hi)
      if constraints.is_feasible(mid * x):
        lo = mid
      else:
        hi = mid
    return lo * x
  while hi - lo > tol:
    mid = 0.5 * (lo + hi)
    if constraints.is_feasible(mid * x):
      lo = mid
    else:
      hi = mid
  return lo * x


def _envelope_unit_to_phys(
  u: np.ndarray,
  envelope_phys: np.ndarray,
) -> np.ndarray:
  u = np.asarray(u, dtype=float).reshape(4)
  return envelope_phys[:, 0] + u * (envelope_phys[:, 1] - envelope_phys[:, 0])


def draw_feasible_in_envelope(
  envelope_phys: np.ndarray,
  constraints: DistanceConstraints,
  rng: np.random.Generator,
  *,
  max_tries: int = 2000,
) -> tuple[np.ndarray, np.ndarray]:
  """Uniform rejection sample in envelope ∩ feasible set (no boundary projection)."""
  for _ in range(int(max_tries)):
    u = rng.random(4)
    x = _envelope_unit_to_phys(u, envelope_phys)
    if constraints.is_feasible(x):
      return x, u
  raise RuntimeError(
    f"No feasible sample in envelope after {max_tries} tries; "
    "envelope may be too large or constraints too tight."
  )


def draw_feasible_verified(
  envelope_phys: np.ndarray,
  screen_constraints: DistanceConstraints,
  verify_constraints: DistanceConstraints,
  rng: np.random.Generator,
  *,
  max_tries: int = 5000,
) -> tuple[np.ndarray, np.ndarray]:
  """Fast screen (e.g. linear) then verify (e.g. propagated) before returning."""
  for _ in range(int(max_tries)):
    u = rng.random(4)
    x = _envelope_unit_to_phys(u, envelope_phys)
    if not screen_constraints.is_feasible(x):
      continue
    if verify_constraints.is_feasible(x):
      return x, u
  raise RuntimeError(
    f"No verified feasible sample after {max_tries} tries "
    f"(screen={screen_constraints.method}, verify={verify_constraints.method})."
  )


def _dominated_by_infeasible_witness(
  x: np.ndarray,
  witnesses: list[np.ndarray],
) -> bool:
  """
  Orthant-aware monotone prune.

  If ``w`` is jointly infeasible, any ``x`` in the same orthant (no opposite
  signs) with ``|x_i| >= |w_i|`` for all ``i`` is farther from the ROE origin
  along every axis and is treated as infeasible without a new distance check.
  Example: ``w = (-λ, +e_x, +e_y, +i_y)`` infeasible ⇒ any more-negative
  ``δλ`` and/or larger ``|δe|``, ``|δi_y|`` in that orthant is skipped.
  """
  x = np.asarray(x, dtype=float).reshape(4)
  for w in witnesses:
    w = np.asarray(w, dtype=float).reshape(4)
    if np.any(x * w < -1e-15):
      continue
    if np.all(np.abs(x) >= np.abs(w) - 1e-12):
      return True
  return False


def _qmc_halton_engine(seed: int):
  from scipy.stats import qmc

  return qmc.Halton(d=4, scramble=True, seed=int(seed))


def _feasible_qmc_rejection(
  n: int,
  envelope_phys: np.ndarray,
  constraints: DistanceConstraints,
  rng: np.random.Generator,
  *,
  verify_constraints: DistanceConstraints | None = None,
  max_attempts: int = 300000,
  use_monotone_prune: bool = True,
  draw_batch: int = 256,
) -> tuple[np.ndarray, np.ndarray, dict[str, int]]:
  """
  Halton QMC in the sampling envelope + rejection until ``n`` feasible points.

  When ``use_monotone_prune`` is on, candidates that magnitude-dominate a prior
  infeasible witness in the same orthant are skipped without a propagated check.
  Draws Halton points in batches (``draw_batch``) instead of one-at-a-time.
  """
  verify = verify_constraints

  engine = _qmc_halton_engine(int(rng.integers(0, 2**31 - 1)))
  X_list: list[np.ndarray] = []
  U_list: list[np.ndarray] = []
  witnesses: list[np.ndarray] = []
  attempts = 0
  pruned = 0
  checked = 0
  batch = max(1, int(draw_batch))

  while len(X_list) < n and attempts < max_attempts:
    need = n - len(X_list)
    # Over-draw: feasible fraction is often << 1 inside the signed box.
    n_draw = min(batch, max_attempts - attempts, max(need * 8, need))
    U_batch = engine.random(n_draw)
    attempts += int(n_draw)
    for u in U_batch:
      if len(X_list) >= n:
        break
      x = _envelope_unit_to_phys(u, envelope_phys)
      if use_monotone_prune and witnesses and _dominated_by_infeasible_witness(x, witnesses):
        pruned += 1
        continue
      checked += 1
      if not constraints.is_feasible(x):
        if use_monotone_prune:
          witnesses.append(np.asarray(x, dtype=float).copy())
        continue
      if verify is not None and not verify.is_feasible(x):
        if use_monotone_prune:
          witnesses.append(np.asarray(x, dtype=float).copy())
        continue
      X_list.append(x)
      U_list.append(u)

  if len(X_list) < n:
    raise RuntimeError(
      f"Only {len(X_list)}/{n} QMC feasible samples after {attempts} attempts "
      f"({checked} propagated checks, {pruned} pruned)."
    )
  stats = {
    "attempts": attempts,
    "checked": checked,
    "pruned": pruned,
    "witnesses": len(witnesses),
  }
  return np.vstack(X_list), np.vstack(U_list), stats


def _collect_feasible_pool(
  envelope_phys: np.ndarray,
  constraints: DistanceConstraints,
  rng: np.random.Generator,
  *,
  pool_target: int,
  max_attempts: int,
  verify_constraints: DistanceConstraints | None = None,
) -> tuple[np.ndarray, np.ndarray]:
  """Uniform rejection in envelope; optional stricter verify pass (e.g. propagated)."""
  verify = verify_constraints
  pool_u: list[np.ndarray] = []
  pool_x: list[np.ndarray] = []
  attempts = 0
  while len(pool_x) < pool_target and attempts < max_attempts:
    u = rng.random(4)
    attempts += 1
    x = _envelope_unit_to_phys(u, envelope_phys)
    if not constraints.is_feasible(x):
      continue
    if verify is not None and not verify.is_feasible(x):
      continue
    pool_u.append(u)
    pool_x.append(x)
  if len(pool_x) < pool_target:
    raise RuntimeError(
      f"Only {len(pool_x)} feasible samples after {attempts} attempts "
      f"(target {pool_target}). Try a tighter envelope or more max_attempts."
    )
  return np.vstack(pool_x), np.vstack(pool_u)


def _normalize_to_unit(
  X_phys: np.ndarray,
  envelope_phys: np.ndarray,
) -> np.ndarray:
  lo = envelope_phys[:, 0]
  span = envelope_phys[:, 1] - envelope_phys[:, 0]
  span = np.where(span > 0.0, span, 1.0)
  return (X_phys - lo) / span


def _farthest_point_indices(
  X_unit: np.ndarray,
  n: int,
  rng: np.random.Generator,
) -> np.ndarray:
  """Greedy farthest-point subsample for space-filling coverage of a point cloud."""
  m = int(X_unit.shape[0])
  if m < n:
    raise ValueError(f"pool size {m} < n={n}")
  start = int(rng.integers(0, m))
  selected = [start]
  dmin = np.full(m, np.inf)
  for _ in range(n - 1):
    last = X_unit[selected[-1]]
    dmin = np.minimum(dmin, np.linalg.norm(X_unit - last, axis=1))
    dmin[np.asarray(selected, dtype=int)] = -1.0
    pick = int(np.argmax(dmin))
    selected.append(pick)
  return np.asarray(selected, dtype=int)


def sample_feasible_init(
  n: int,
  envelope_phys: np.ndarray,
  constraints: DistanceConstraints,
  rng: np.random.Generator,
  *,
  verify_constraints: DistanceConstraints | None = None,
  strategy: Literal["spacefill", "iid", "qmc"] = "qmc",
  pool_factor: int = 30,
  max_attempts: int = 300000,
  use_monotone_prune: bool = True,
) -> tuple[np.ndarray, np.ndarray]:
  """
  Initial design on the jointly feasible set for BO.

  strategy="qmc" (default)
      Halton quasi-Monte Carlo in the envelope + rejection until ``n`` feasible
      points (uniform on the feasible set). Orthant-aware monotone pruning skips
      candidates that magnitude-dominate a prior infeasible witness in the same
      orthant.

  strategy="iid"
      ``n`` independent uniform rejection draws (exactly uniform on the feasible
      set, but points may cluster).

  strategy="spacefill"
      Build a uniform rejection pool, then subsample ``n`` points via
      farthest-point selection in envelope-normalized coordinates.
  """
  if strategy == "qmc":
    X, U, stats = _feasible_qmc_rejection(
      n,
      envelope_phys,
      constraints,
      rng,
      verify_constraints=verify_constraints,
      max_attempts=max_attempts,
      use_monotone_prune=use_monotone_prune,
    )
    sample_feasible_init.last_stats = stats  # type: ignore[attr-defined]
    return X, U

  if strategy == "iid":
    X_list: list[np.ndarray] = []
    U_list: list[np.ndarray] = []
    attempts = 0
    while len(X_list) < n and attempts < max_attempts:
      u = rng.random(4)
      attempts += 1
      x = _envelope_unit_to_phys(u, envelope_phys)
      if not constraints.is_feasible(x):
        continue
      if verify_constraints is not None and not verify_constraints.is_feasible(x):
        continue
      X_list.append(x)
      U_list.append(u)
    if len(X_list) < n:
      raise RuntimeError(
        f"Only {len(X_list)}/{n} i.i.d. feasible samples after {attempts} attempts."
      )
    return np.vstack(X_list), np.vstack(U_list)

  if strategy != "spacefill":
    raise ValueError(
      f"strategy must be 'qmc', 'spacefill', or 'iid', got {strategy!r}"
    )

  pool_target = max(int(n * pool_factor), 10 * n)
  X_pool, U_pool = _collect_feasible_pool(
    envelope_phys,
    constraints,
    rng,
    pool_target=pool_target,
    max_attempts=max_attempts,
    verify_constraints=verify_constraints,
  )
  X_norm = _normalize_to_unit(X_pool, envelope_phys)
  idx = _farthest_point_indices(X_norm, n, rng)
  return X_pool[idx], U_pool[idx]


def sample_feasible_lhs(
  n: int,
  envelope_phys: np.ndarray,
  constraints: DistanceConstraints,
  rng: np.random.Generator,
  **kwargs,
) -> tuple[np.ndarray, np.ndarray]:
  """Deprecated alias — use ``sample_feasible_init(..., strategy='spacefill')``."""
  return sample_feasible_init(
    n, envelope_phys, constraints, rng, strategy="spacefill", **kwargs
  )


@dataclass(frozen=True)
class LambdaIyExtents:
  """Independent axis maxima for δλ and δi_y at fixed eccentricity."""

  dlambda_max_m: float
  diy_max_m: float
  r_max_km: float
  a_m: float
  dex: float
  dey: float

  @property
  def dlambda_max_km(self) -> float:
    return self.dlambda_max_m / 1000.0

  @property
  def diy_max_km(self) -> float:
    return self.diy_max_m / 1000.0


@dataclass(frozen=True)
class LambdaIyBox:
  """Corner-feasible axis-aligned δλ–δi_y rectangle at fixed eccentricity."""

  dlambda_max_m: float
  diy_max_m: float
  r_max_km: float
  a_m: float
  dex: float
  dey: float

  @property
  def dlambda_max_km(self) -> float:
    return self.dlambda_max_m / 1000.0

  @property
  def diy_max_km(self) -> float:
    return self.diy_max_m / 1000.0


def _delta0_physical(
  a_m: float,
  *,
  dlambda_m: float = 0.0,
  dex: float = 0.0,
  dey: float = 0.0,
  diy_m: float = 0.0,
) -> np.ndarray:
  return np.array(
    [0.0, dlambda_m / a_m, dex, dey, 0.0, diy_m / a_m],
    dtype=float,
  )


def rtn_km_over_cycle(
  a_m: float,
  *,
  dlambda_m: float = 0.0,
  dex: float = 0.0,
  dey: float = 0.0,
  diy_m: float = 0.0,
  n_u: int = DEFAULT_N_U,
) -> np.ndarray:
  """|Δr|(u) [km] for one cycle using the linear ROE→RTN map."""
  dl = dlambda_m / a_m
  diy = diy_m / a_m
  u = np.linspace(0.0, 2.0 * np.pi, int(n_u), endpoint=False)
  rr = a_m * (-dex * np.cos(u) - dey * np.sin(u))
  rt = a_m * (dl + 2.0 * dex * np.sin(u) - 2.0 * dey * np.cos(u))
  rn = a_m * (-diy * np.cos(u))
  return np.sqrt(rr * rr + rt * rt + rn * rn) / 1000.0


def max_relative_distance_km_linear(
  a_m: float,
  *,
  dlambda_m: float = 0.0,
  dex: float = 0.0,
  dey: float = 0.0,
  diy_m: float = 0.0,
  n_u: int = DEFAULT_N_U,
) -> float:
  return float(np.max(rtn_km_over_cycle(
    a_m, dlambda_m=dlambda_m, dex=dex, dey=dey, diy_m=diy_m, n_u=n_u
  )))


def _roe_to_rtn_km(chief_cls, delta_hist: np.ndarray) -> np.ndarray:
  """First-order ROE→RTN [km] with time-varying chief elements and ROE states."""
  from j2_roe_core import true_anomaly_from_mean

  n = delta_hist.shape[0]
  a = np.array([c.a for c in chief_cls], dtype=float)
  e = np.array([c.e for c in chief_cls], dtype=float)
  M = np.array([c.M for c in chief_cls], dtype=float)
  omega = np.array([c.omega for c in chief_cls], dtype=float)
  # Kepler solve per sample (e may vary slowly); vectorize within constant-e blocks
  # via per-row calls would reintroduce Python — use a loop only for true anomaly
  # when e changes, else one vectorized call if e is constant.
  if float(np.max(e) - np.min(e)) < 1e-15:
    nu = true_anomaly_from_mean(M, float(e[0]))
  else:
    nu = np.empty(n, dtype=float)
    for k in range(n):
      nu[k] = float(true_anomaly_from_mean(np.array([M[k]], dtype=float), float(e[k]))[0])
  u = np.unwrap(omega + nu)
  du = u - u[0]
  da = delta_hist[:, 0]
  dl = delta_hist[:, 1]
  dex = delta_hist[:, 2]
  dey = delta_hist[:, 3]
  dix = delta_hist[:, 4]
  diy = delta_hist[:, 5]
  rr = a * (da - dex * np.cos(u) - dey * np.sin(u))
  rt = a * (-1.5 * da * du + dl + 2.0 * dex * np.sin(u) - 2.0 * dey * np.cos(u))
  rn = a * (dix * np.sin(u) - diy * np.cos(u))
  return np.column_stack((rr, rt, rn)) / 1000.0


def _propagate_one_period(
  chief: ClassicalElements,
  roe_kw: dict[str, float],
  *,
  n_u: int,
):
  from j2_roe_core import MU_EARTH
  from roe_propagation import propagate_from_chief_and_relative

  a_m = float(chief.a)
  delta0 = _delta0_physical(a_m, **roe_kw)
  period = 2.0 * np.pi * np.sqrt(a_m**3 / MU_EARTH)
  n_u = max(60, int(n_u))
  return propagate_from_chief_and_relative(chief, delta0, period, period / n_u)


def propagated_rtn_trajectory(
  chief: ClassicalElements,
  *,
  dlambda_m: float = 0.0,
  dex: float = 0.0,
  dey: float = 0.0,
  diy_m: float = 0.0,
  n_u: int = DEFAULT_N_U,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
  """
  J2 ROE propagation over one chief period → Hill RTN Δr [km].

  Returns
  -------
  times_s : (n,) elapsed seconds from epoch
  rtn_km : (n, 3) radial / along-track / cross-track [km]
  u_rad : (n,) unwrapped argument of latitude ω+ν used in the RTN map
  """
  from j2_roe_core import true_anomaly_from_mean
  from roe_propagation import roe_classical_element_histories
  from cygnss_chief import _classical_list_from_roe_hist

  roe_kw = dict(dlambda_m=dlambda_m, dex=dex, dey=dey, diy_m=diy_m)
  times, states, chief0, _ = _propagate_one_period(chief, roe_kw, n_u=n_u)
  chief_hist, _ = roe_classical_element_histories(chief0, times, states)
  chief_cls = _classical_list_from_roe_hist(chief_hist)
  rtn = _roe_to_rtn_km(chief_cls, states)
  M = np.array([c.M for c in chief_cls], dtype=float)
  omega = np.array([c.omega for c in chief_cls], dtype=float)
  e = np.array([c.e for c in chief_cls], dtype=float)
  if float(np.max(e) - np.min(e)) < 1e-15:
    nu = true_anomaly_from_mean(M, float(e[0]))
  else:
    nu = np.empty(M.size, dtype=float)
    for k in range(M.size):
      nu[k] = float(true_anomaly_from_mean(np.array([M[k]], dtype=float), float(e[k]))[0])
  u_rad = np.unwrap(omega + nu)
  return times, rtn, u_rad


def _distance_range_km_propagated_rtn(
  chief: ClassicalElements,
  roe_kw: dict[str, float],
  *,
  n_u: int,
) -> tuple[float, float]:
  """J2 ROE propagation over one period, then linear RTN |Δr| at each sample."""
  _, rtn, _ = propagated_rtn_trajectory(chief, n_u=n_u, **roe_kw)
  dist = np.linalg.norm(rtn, axis=1)
  return float(np.min(dist)), float(np.max(dist))


def _distance_range_km_propagated_eci(
  chief: ClassicalElements,
  roe_kw: dict[str, float],
  *,
  n_u: int,
) -> tuple[float, float]:
  """J2 ROE propagation over one period, full ECI |r_d - r_c| at each sample."""
  from j2_roe_core import classical_elements_to_eci, reconstruct_deputy_from_relative
  from roe_propagation import roe_classical_element_histories
  from cygnss_chief import _classical_list_from_roe_hist

  times, states, chief0, _ = _propagate_one_period(chief, roe_kw, n_u=n_u)
  chief_hist, _ = roe_classical_element_histories(chief0, times, states)
  chief_cls = _classical_list_from_roe_hist(chief_hist)
  samples: list[float] = []
  for k in range(times.size):
    dep = reconstruct_deputy_from_relative(chief_cls[k], states[k])
    r_c, _ = classical_elements_to_eci(chief_cls[k])
    r_d, _ = classical_elements_to_eci(dep)
    samples.append(float(np.linalg.norm(r_d - r_c)) / 1000.0)
  return float(np.min(samples)), float(np.max(samples))


def max_relative_distance_km_propagated_eci(
  chief: ClassicalElements,
  *,
  dlambda_m: float = 0.0,
  dex: float = 0.0,
  dey: float = 0.0,
  diy_m: float = 0.0,
  n_u: int = DEFAULT_N_U,
) -> float:
  """Max |Δr| [km] over one chief period via J2 propagation + ECI reconstruction."""
  d_lo, d_hi = _distance_range_km_propagated_eci(
    chief,
    dict(dlambda_m=dlambda_m, dex=dex, dey=dey, diy_m=diy_m),
    n_u=n_u,
  )
  return d_hi


def max_relative_distance_km_propagated_rtn(
  chief: ClassicalElements,
  *,
  dlambda_m: float = 0.0,
  dex: float = 0.0,
  dey: float = 0.0,
  diy_m: float = 0.0,
  n_u: int = DEFAULT_N_U,
) -> float:
  """Max |Δr| [km] over one chief period via J2 propagation + linear RTN map."""
  _, d_hi = _distance_range_km_propagated_rtn(
    chief,
    dict(dlambda_m=dlambda_m, dex=dex, dey=dey, diy_m=diy_m),
    n_u=n_u,
  )
  return d_hi


def _distance_evaluator(
  *,
  method: DistanceMethod,
  chief: ClassicalElements | None,
  a_m: float,
  n_u: int,
):
  if method == "linear":
    return lambda **kw: max_relative_distance_km_linear(a_m, n_u=n_u, **kw)
  if chief is None:
    raise ValueError(f"chief is required when method={method!r}")
  if method == "propagated_eci":
    return lambda **kw: max_relative_distance_km_propagated_eci(chief, n_u=n_u, **kw)
  return lambda **kw: max_relative_distance_km_propagated_rtn(chief, n_u=n_u, **kw)


def max_relative_distance_km(
  a_m: float,
  *,
  dlambda_m: float = 0.0,
  dex: float = 0.0,
  dey: float = 0.0,
  diy_m: float = 0.0,
  n_u: int = DEFAULT_N_U,
  method: DistanceMethod = DEFAULT_DISTANCE_METHOD,
  chief: ClassicalElements | None = None,
) -> float:
  dist = _distance_evaluator(method=method, chief=chief, a_m=a_m, n_u=n_u)
  return dist(dlambda_m=dlambda_m, dex=dex, dey=dey, diy_m=diy_m)


def is_within_distance_bound(
  a_m: float,
  *,
  dlambda_m: float = 0.0,
  dex: float = 0.0,
  dey: float = 0.0,
  diy_m: float = 0.0,
  r_max_km: float = DEFAULT_R_MAX_KM,
  r_min_km: float | None = DEFAULT_R_MIN_KM,
  n_u: int = DEFAULT_N_U,
  method: DistanceMethod = DEFAULT_DISTANCE_METHOD,
  chief: ClassicalElements | None = None,
) -> bool:
  x = np.array(
    [dlambda_m / 1000.0, dex, dey, diy_m / 1000.0], dtype=float
  )
  return DistanceConstraints(
    a_m=a_m,
    r_max_km=r_max_km,
    r_min_km=r_min_km,
    method=method,
    chief=chief,
    n_u=n_u,
  ).is_feasible(x)


def _bisect_max(
  f,
  hi: float,
  *,
  r_max_km: float,
  tol: float,
) -> float:
  """Largest x in [0, hi] with f(x) <= r_max_km (monotone increasing assumed)."""
  if hi <= 0.0:
    return 0.0
  if f(hi) <= r_max_km:
    return float(hi)
  lo = 0.0
  while hi - lo > tol:
    mid = 0.5 * (lo + hi)
    if f(mid) <= r_max_km:
      lo = mid
    else:
      hi = mid
  return float(lo)


def max_dlambda_m(
  a_m: float,
  *,
  dex: float = 0.0,
  dey: float = 0.0,
  diy_m: float = 0.0,
  r_max_km: float = DEFAULT_R_MAX_KM,
  n_u: int = DEFAULT_N_U,
  method: DistanceMethod = DEFAULT_DISTANCE_METHOD,
  chief: ClassicalElements | None = None,
) -> float:
  dist = _distance_evaluator(method=method, chief=chief, a_m=a_m, n_u=n_u)
  hi = r_max_km * 1000.0 + abs(diy_m) + a_m * (abs(dex) + 2.0 * abs(dey)) + 1.0
  return _bisect_max(
    lambda lam: dist(dlambda_m=lam, dex=dex, dey=dey, diy_m=diy_m),
    hi,
    r_max_km=r_max_km,
    tol=1.0,
  )


def max_diy_m(
  a_m: float,
  *,
  dlambda_m: float = 0.0,
  dex: float = 0.0,
  dey: float = 0.0,
  r_max_km: float = DEFAULT_R_MAX_KM,
  n_u: int = DEFAULT_N_U,
  method: DistanceMethod = DEFAULT_DISTANCE_METHOD,
  chief: ClassicalElements | None = None,
) -> float:
  dist = _distance_evaluator(method=method, chief=chief, a_m=a_m, n_u=n_u)
  hi = r_max_km * 1000.0 + abs(dlambda_m) + a_m * (abs(dex) + 2.0 * abs(dey)) + 1.0
  return _bisect_max(
    lambda iy: dist(dlambda_m=dlambda_m, dex=dex, dey=dey, diy_m=iy),
    hi,
    r_max_km=r_max_km,
    tol=1.0,
  )


def max_ecc_component(
  a_m: float,
  *,
  which: str,
  dlambda_m: float = 0.0,
  dey: float = 0.0,
  diy_m: float = 0.0,
  r_max_km: float = DEFAULT_R_MAX_KM,
  n_u: int = DEFAULT_N_U,
  method: DistanceMethod = DEFAULT_DISTANCE_METHOD,
  chief: ClassicalElements | None = None,
) -> float:
  """Max |δe_x| or |δe_y| with the other eccentricity component held at zero."""
  dist = _distance_evaluator(method=method, chief=chief, a_m=a_m, n_u=n_u)
  hi = max(0.01, 2.0 * r_max_km * 1000.0 / a_m)
  if which == "x":
    return _bisect_max(
      lambda ex: dist(dlambda_m=dlambda_m, dex=ex, dey=dey, diy_m=diy_m),
      hi,
      r_max_km=r_max_km,
      tol=1e-6,
    )
  if which == "y":
    return _bisect_max(
      lambda ey: dist(dlambda_m=dlambda_m, dex=0.0, dey=ey, diy_m=diy_m),
      hi,
      r_max_km=r_max_km,
      tol=1e-6,
    )
  raise ValueError(f"which must be 'x' or 'y', got {which!r}")


def separable_roe_bounds(
  a_m: float,
  *,
  r_max_km: float = DEFAULT_R_MAX_KM,
  n_u: int = DEFAULT_N_U,
  method: DistanceMethod = DEFAULT_DISTANCE_METHOD,
  chief: ClassicalElements | None = None,
) -> RoeBounds:
  """Per-DOF maxima with all other free ROEs at zero (sampling envelope only)."""
  kw = dict(r_max_km=r_max_km, n_u=n_u, method=method, chief=chief)
  return RoeBounds(
    r_max_km=r_max_km,
    a_m=a_m,
    dlambda_max_m=max_dlambda_m(a_m, **kw),
    dex_max=max_ecc_component(a_m, which="x", **kw),
    dey_max=max_ecc_component(a_m, which="y", **kw),
    diy_max_m=max_diy_m(a_m, **kw),
  )


def lambda_iy_extents(
  a_m: float,
  *,
  dex: float = 0.0,
  dey: float = 0.0,
  r_max_km: float = DEFAULT_R_MAX_KM,
  n_u: int = DEFAULT_N_U,
  method: DistanceMethod = DEFAULT_DISTANCE_METHOD,
  chief: ClassicalElements | None = None,
) -> LambdaIyExtents:
  """Independent axis maxima: δλ at δi_y=0 and δi_y at δλ=0."""
  kw = dict(
    dex=dex, dey=dey, r_max_km=r_max_km, n_u=n_u, method=method, chief=chief
  )
  return LambdaIyExtents(
    dlambda_max_m=max_dlambda_m(a_m, diy_m=0.0, **kw),
    diy_max_m=max_diy_m(a_m, dlambda_m=0.0, **kw),
    r_max_km=r_max_km,
    a_m=a_m,
    dex=dex,
    dey=dey,
  )


def lambda_iy_box_max(
  a_m: float,
  *,
  dex: float = 0.0,
  dey: float = 0.0,
  r_max_km: float = DEFAULT_R_MAX_KM,
  n_u: int = DEFAULT_N_U,
  method: DistanceMethod = DEFAULT_DISTANCE_METHOD,
  chief: ClassicalElements | None = None,
) -> LambdaIyBox:
  """
  Largest corner-feasible axis-aligned box: max δλ at δi_y=0, then max δi_y there.
  """
  kw = dict(
    dex=dex, dey=dey, r_max_km=r_max_km, n_u=n_u, method=method, chief=chief
  )
  lam_m = max_dlambda_m(a_m, diy_m=0.0, **kw)
  iy_m = max_diy_m(a_m, dlambda_m=lam_m, **kw)
  return LambdaIyBox(
    dlambda_max_m=lam_m,
    diy_max_m=iy_m,
    r_max_km=r_max_km,
    a_m=a_m,
    dex=dex,
    dey=dey,
  )


def linspace_lambda_iy_m(
  a_m: float,
  *,
  dex: float = 0.0,
  dey: float = 0.0,
  n_steps: int = 61,
  r_max_km: float = DEFAULT_R_MAX_KM,
  n_u: int = DEFAULT_N_U,
  method: DistanceMethod = DEFAULT_DISTANCE_METHOD,
  chief: ClassicalElements | None = None,
  signed: bool = True,
) -> tuple[np.ndarray, np.ndarray]:
  """Grid axes spanning independent per-axis distance limits (signed by default)."""
  ext = lambda_iy_extents(
    a_m, dex=dex, dey=dey, r_max_km=r_max_km, n_u=n_u, method=method, chief=chief
  )
  n = int(n_steps)
  if signed:
    dlambda = np.linspace(-ext.dlambda_max_m, ext.dlambda_max_m, n)
    diy = np.linspace(-ext.diy_max_m, ext.diy_max_m, n)
  else:
    dlambda = np.linspace(0.0, ext.dlambda_max_m, n)
    diy = np.linspace(0.0, ext.diy_max_m, n)
  return dlambda, diy


def linspace_oat_values_m(
  a_m: float,
  *,
  n_steps: int = 61,
  r_max_km: float = DEFAULT_R_MAX_KM,
  n_u: int = DEFAULT_N_U,
  method: DistanceMethod = DEFAULT_DISTANCE_METHOD,
  chief: ClassicalElements | None = None,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
  b = separable_roe_bounds(
    a_m, r_max_km=r_max_km, n_u=n_u, method=method, chief=chief
  )
  n = int(n_steps)
  return (
    np.linspace(0.0, b.dlambda_max_m, n),
    np.linspace(0.0, b.dex_max, n),
    np.linspace(0.0, b.dey_max, n),
    np.linspace(0.0, b.diy_max_m, n),
  )


def format_bounds_report(
  a_m: float,
  *,
  r_max_km: float = DEFAULT_R_MAX_KM,
  r_min_km: float | None = DEFAULT_R_MIN_KM,
  method: DistanceMethod = DEFAULT_DISTANCE_METHOD,
  chief: ClassicalElements | None = None,
) -> str:
  b = separable_roe_bounds(a_m, r_max_km=r_max_km, method=method, chief=chief)
  constraints = DistanceConstraints(
    a_m=a_m, r_max_km=r_max_km, r_min_km=r_min_km, method=method, chief=chief
  )
  lines = [
    f"Chief SMA a = {a_m/1000:.3f} km; joint |Δr| over cycle: "
    f"{r_min_km if r_min_km is not None else 0:.1f}–{r_max_km:.1f} km ({method})",
    "  (Per-DOF maxima below are a sampling envelope, not independent axis limits.)",
    f"  δλ envelope  = {b.dlambda_max_km:.3f} km  (others zero)",
    f"  δe_x envelope = {b.dex_max:.6f}",
    f"  δe_y envelope = {b.dey_max:.6f}",
    f"  δi_y envelope = {b.diy_max_km:.3f} km  (others zero)",
  ]
  for label, dex, dey in (
    ("baseline e", 0.001, 0.0),
    ("MUOS BO e", 0.0, 0.00044861343265004475),
    ("Galileo BO e", 0.0007713606251975403, 0.002),
  ):
    ext = lambda_iy_extents(
      a_m, dex=dex, dey=dey, r_max_km=r_max_km, method=method, chief=chief
    )
    box = lambda_iy_box_max(
      a_m, dex=dex, dey=dey, r_max_km=r_max_km, method=method, chief=chief
    )
    lines.append(
      f"  λ–i_y axes ({label}): δλ ∈ [0, {ext.dlambda_max_km:.2f}] km, "
      f"δi_y ∈ [0, {ext.diy_max_km:.2f}] km"
    )
    lines.append(
      f"  λ–i_y corner box ({label}): δλ ∈ [0, {box.dlambda_max_km:.2f}] km, "
      f"δi_y ∈ [0, {box.diy_max_km:.2f}] km"
    )
  return "\n".join(lines)


if __name__ == "__main__":
  import sys
  from pathlib import Path

  sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
  from cygnss_chief import _load_cyg02_mean_chief

  chief = _load_cyg02_mean_chief()
  a = float(chief.a)
  print("=== linear ===")
  print(format_bounds_report(a, method="linear"))
  print()
  print("=== propagated_rtn ===")
  print(format_bounds_report(a, method="propagated_rtn", chief=chief))
  print()
  print("=== propagated_eci ===")
  print(format_bounds_report(a, method="propagated_eci", chief=chief))
