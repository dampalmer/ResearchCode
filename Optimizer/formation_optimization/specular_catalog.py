"""
Specular-point catalog and SigDDGI scoring.

Specular points depend only on chief–transmitter geometry, so they are solved
once per chief trajectory (GRS80 line-of-sight gate, then batched MPL specular
solve) and stored as packed event tables. Each candidate deputy is then scored
by σ on those events.

The scoring window is the repeating space track from ``repeating_track.py``
(integer chief orbits that also close an integer number of transmitter
orbits). ``N_ORBITS`` below is only the CYG02/MUOS example of that window.
Samples are every 5 minutes. Pass ``--n-orbits`` to override the calculation.
"""

from __future__ import annotations

import sys
import time
from dataclasses import dataclass
from pathlib import Path

import numpy as np

OPTIMIZER_DIR = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(OPTIMIZER_DIR))
sys.path.insert(0, str(Path(__file__).resolve().parent))

from cygnss_chief import EPOCH_UTC  # noqa: E402
from j2_roe_core import classical_elements_to_eci_batch  # noqa: E402
from roe_design import _delta0  # noqa: E402
from roe_propagation import (  # noqa: E402
    propagate_from_chief_and_relative,
    roe_classical_element_histories,
    roe_deputy_classical_history,
)
from specular_point import (  # noqa: E402
    A_GRS80,
    EARTH_ROT_RATE,
    F_GRS80,
    MAX_INCIDENCE_RAD,
    _surface_normal_batch,
    assess_specular_viability_batch,
    assess_specular_viability_lean,
    eci_to_ecef_batch,
    has_grs80_line_of_sight_batch,
)
from tx_constellation_propagator import (  # noqa: E402
    TxConstellationPropagator,
    dyn_time_from_utc,
)
from tx_orbit_j2 import _propagate_j2_from_arrays  # noqa: E402

# CYG02 / MUOS example of repeating_track.repeat_window (31 chief = 2 MUOS).
# Do not use this as the window for an arbitrary chief or fleet.
N_ORBITS = 31.0
SAMPLE_DT_S = 300.0  # 5 minutes


@dataclass
class AngleRun:
    label: str
    delta: np.ndarray
    t_orbits: np.ndarray
    n_viable: int
    dof_value: float = np.nan  # swept coordinate in plot units
    kappa_all: np.ndarray | None = None  # pooled σ samples


@dataclass(frozen=True)
class ViableSpecularEvent:
    epoch_idx: int
    tx_idx: int
    r_tx_ecef_m: np.ndarray
    r_specular_ecef_m: np.ndarray


@dataclass
class SpecularCatalog:
    times_s: np.ndarray
    t_orbits: np.ndarray
    r_chief_ecef_m: np.ndarray  # (N, 3)
    events: list[ViableSpecularEvent]
    n_los_fail: int
    n_solver_fail: int
    n_viable: int
    # Packed event tables for vectorized σ scoring (M viable events).
    event_epoch_idx: np.ndarray | None = None  # (M,) int
    event_tx_idx: np.ndarray | None = None  # (M,) int
    event_r_tx_ecef_m: np.ndarray | None = None  # (M, 3)
    event_r_specular_ecef_m: np.ndarray | None = None  # (M, 3)
    # Deputy-independent kappa geometry (see ``attach_kappa_geometry``).
    event_e_hat: np.ndarray | None = None  # (M, 3) chief iso-Doppler direction
    event_u_c: np.ndarray | None = None  # (M, 3) unit vector chief -> specular point
    event_h_e: np.ndarray | None = None  # (M,) chief path curvature along e_hat [1/m]

    def ensure_packed(self) -> None:
        """Fill packed arrays from ``events`` if missing (backward compatible)."""
        if self.event_epoch_idx is not None:
            return
        m = len(self.events)
        epoch = np.empty(m, dtype=np.int32)
        tx = np.empty(m, dtype=np.int32)
        r_tx = np.empty((m, 3), dtype=float)
        r_sp = np.empty((m, 3), dtype=float)
        for i, ev in enumerate(self.events):
            epoch[i] = ev.epoch_idx
            tx[i] = ev.tx_idx
            r_tx[i] = ev.r_tx_ecef_m
            r_sp[i] = ev.r_specular_ecef_m
        self.event_epoch_idx = epoch
        self.event_tx_idx = tx
        self.event_r_tx_ecef_m = r_tx
        self.event_r_specular_ecef_m = r_sp


def catalog_from_chief_ecef(
    r_chief_ecef_m: np.ndarray,
    times_s: np.ndarray,
    period: float,
    tx: TxConstellationPropagator,
    *,
    dyn_times: np.ndarray | None = None,
    progress_label: str = "specular catalog",
    keep_events: bool = False,
    tx_chunk_epochs: int = 64,
    batch_specular_min: int = 12,
    max_incidence_rad: float | None = None,
) -> SpecularCatalog:
    """
    LOS-gated specular catalog from a chief ECEF history.

    Per epoch: batch Tx ECI→ECEF, batch LOS gate, then batched lean specular
    solve on LOS-pass candidates. Packed event tables are filled for
    vectorized |φ| scoring. ``ViableSpecularEvent`` objects are optional
    (``keep_events=False`` by default) to avoid Python object churn.
    """
    times_s = np.asarray(times_s, dtype=float)
    r_chief = np.asarray(r_chief_ecef_m, dtype=float)
    if r_chief.shape != (times_s.size, 3):
        raise ValueError(
            f"r_chief_ecef_m shape {r_chief.shape} != ({times_s.size}, 3)"
        )
    if dyn_times is None:
        dyn_times = _dyn_times(times_s)
    else:
        dyn_times = np.asarray(dyn_times, dtype=float)
        if dyn_times.size != times_s.size:
            raise ValueError("dyn_times length must match times_s")

    events: list[ViableSpecularEvent] = []
    epoch_chunks: list[np.ndarray] = []
    tx_chunks: list[np.ndarray] = []
    r_tx_chunks: list[np.ndarray] = []
    r_sp_chunks: list[np.ndarray] = []
    n_los_fail = 0
    n_solver_fail = 0
    n_viable = 0
    # Per-Tx specular warm-start across epochs (same tx_idx).
    last_sp: dict[int, np.ndarray] = {}

    t0 = time.perf_counter()
    n_epochs = int(times_s.size)
    chunk = max(1, int(tx_chunk_epochs))
    use_series = tx.n_satellites >= 64
    for k0 in range(0, n_epochs, chunk if use_series else n_epochs):
        k1 = min(n_epochs, k0 + (chunk if use_series else n_epochs))
        r_tx_eci_chunk = (
            tx.positions_eci_series(dyn_times[k0:k1]) if use_series else None
        )
        for k_local, k in enumerate(range(k0, k1)):
            r_c = r_chief[k]
            if use_series:
                assert r_tx_eci_chunk is not None
                r_tx = eci_to_ecef_batch(r_tx_eci_chunk[k_local], float(dyn_times[k]))
            else:
                r_tx = eci_to_ecef_batch(
                    tx.positions_eci(float(dyn_times[k])), float(dyn_times[k])
                )
            los_ok = has_grs80_line_of_sight_batch(r_c, r_tx)
            n_los_fail += int(np.count_nonzero(~los_ok))
            cand = np.flatnonzero(los_ok)
            if cand.size == 0:
                continue
            if cand.size >= int(batch_specular_min):
                init = np.full((cand.size, 3), np.nan, dtype=float)
                for i_c, j in enumerate(cand):
                    prev = last_sp.get(int(j))
                    if prev is not None:
                        init[i_c] = prev
                viable, r_sp = assess_specular_viability_batch(
                    r_c, r_tx[cand], skip_los_check=True, init_ecef_m=init,
                    max_incidence_rad=max_incidence_rad if max_incidence_rad is not None else MAX_INCIDENCE_RAD,
                )
                n_solver_fail += int(np.count_nonzero(~viable))
                if not np.any(viable):
                    continue
                v_local = np.flatnonzero(viable)
                js = cand[v_local].astype(np.int32, copy=False)
                r_t = r_tx[js]
                r_s = r_sp[v_local]
            else:
                js_list: list[int] = []
                r_t_list: list[np.ndarray] = []
                r_s_list: list[np.ndarray] = []
                for j in cand:
                    jj = int(j)
                    ok, pos = assess_specular_viability_lean(
                        r_c, r_tx[j], init_ecef_m=last_sp.get(jj),
                        max_incidence_rad=max_incidence_rad if max_incidence_rad is not None else MAX_INCIDENCE_RAD,
                    )
                    if not ok or pos is None:
                        n_solver_fail += 1
                        continue
                    js_list.append(jj)
                    r_t_list.append(r_tx[j])
                    r_s_list.append(pos)
                if not js_list:
                    continue
                js = np.asarray(js_list, dtype=np.int32)
                r_t = np.vstack(r_t_list)
                r_s = np.vstack(r_s_list)
            n_hit = int(js.size)
            n_viable += n_hit
            for i in range(n_hit):
                last_sp[int(js[i])] = np.asarray(r_s[i], dtype=float).copy()
            epoch_chunks.append(np.full(n_hit, k, dtype=np.int32))
            tx_chunks.append(js)
            r_tx_chunks.append(np.asarray(r_t, dtype=float))
            r_sp_chunks.append(np.asarray(r_s, dtype=float))
            if keep_events:
                for i in range(n_hit):
                    events.append(
                        ViableSpecularEvent(
                            epoch_idx=k,
                            tx_idx=int(js[i]),
                            r_tx_ecef_m=r_t[i].copy(),
                            r_specular_ecef_m=r_s[i].copy(),
                        )
                    )
        elapsed = time.perf_counter() - t0
        print(
            f"  {progress_label}: epoch {k1}/{n_epochs}  "
            f"viable={n_viable}  los_fail={n_los_fail}  "
            f"other_fail={n_solver_fail}  ({elapsed:.1f} s)",
            flush=True,
        )

    if epoch_chunks:
        ep = np.concatenate(epoch_chunks)
        tx_i = np.concatenate(tx_chunks)
        r_tx_a = np.vstack(r_tx_chunks)
        r_sp_a = np.vstack(r_sp_chunks)
    else:
        ep = np.zeros(0, dtype=np.int32)
        tx_i = np.zeros(0, dtype=np.int32)
        r_tx_a = np.zeros((0, 3), dtype=float)
        r_sp_a = np.zeros((0, 3), dtype=float)
    return SpecularCatalog(
        times_s=times_s,
        t_orbits=times_s / period,
        r_chief_ecef_m=r_chief,
        events=events,
        n_los_fail=n_los_fail,
        n_solver_fail=n_solver_fail,
        n_viable=n_viable,
        event_epoch_idx=ep,
        event_tx_idx=tx_i,
        event_r_tx_ecef_m=r_tx_a,
        event_r_specular_ecef_m=r_sp_a,
    )


def attach_kappa_geometry(
    catalog: SpecularCatalog,
    v_chief_ecef_mps: np.ndarray,
    tx: TxConstellationPropagator,
    dyn_times: np.ndarray,
) -> None:
    """
    Fill the deputy-independent parts of kappa for every catalog event:
    chief iso-Doppler direction e_hat = n x g_hat at the specular point, the chief
    look vector u_c, and the curvature h_e of the chief bistatic path along e_hat
    on GRS80.

    ``v_chief_ecef_mps`` is the chief's ECEF-relative velocity on the catalog grid.
    """
    catalog.ensure_packed()
    ep = catalog.event_epoch_idx
    m = int(ep.size)
    if m == 0:
        catalog.event_e_hat = np.zeros((0, 3))
        catalog.event_u_c = np.zeros((0, 3))
        catalog.event_h_e = np.zeros(0)
        return
    t_ev = np.asarray(dyn_times, dtype=float)[ep]

    # Tx states at each event's own epoch: shift element epochs so one scalar call works.
    packed = {k: v[catalog.event_tx_idx] for k, v in tx._packed.items()}
    packed["epoch"] = packed["epoch"] - t_ev
    r_t_eci, v_t_eci = _propagate_j2_from_arrays(packed, 0.0)
    r_t = eci_to_ecef_batch(r_t_eci, t_ev)
    omega = np.array([0.0, 0.0, EARTH_ROT_RATE])
    v_t = eci_to_ecef_batch(v_t_eci, t_ev) - np.cross(omega, r_t)

    x_s = catalog.event_r_specular_ecef_m
    r_c = catalog.r_chief_ecef_m[ep]
    v_c = np.asarray(v_chief_ecef_mps, dtype=float)[ep]
    d_t = x_s - r_t
    d_c = x_s - r_c
    rho_t = np.linalg.norm(d_t, axis=1, keepdims=True)
    rho_c = np.linalg.norm(d_c, axis=1, keepdims=True)
    u_t = d_t / rho_t
    u_c = d_c / rho_c

    def _perp(u: np.ndarray, v: np.ndarray) -> np.ndarray:
        return v - np.einsum("ij,ij->i", u, v)[:, None] * u

    n_hat = _surface_normal_batch(x_s)
    g = _perp(u_t, v_t) / rho_t + _perp(u_c, v_c) / rho_c
    g = _perp(n_hat, g)
    e_hat = np.cross(n_hat, g)
    e_hat /= np.linalg.norm(e_hat, axis=1, keepdims=True)

    # Normal curvature of GRS80 along e_hat (Euler), from the geodetic normal.
    e2 = F_GRS80 * (2.0 - F_GRS80)
    sin_lat = n_hat[:, 2]
    w = 1.0 - e2 * sin_lat**2
    n_rad = A_GRS80 / np.sqrt(w)
    m_rad = A_GRS80 * (1.0 - e2) / w**1.5
    lon = np.arctan2(n_hat[:, 1], n_hat[:, 0])
    east = np.column_stack((-np.sin(lon), np.cos(lon), np.zeros(m)))
    north = np.cross(n_hat, east)
    k_n = np.einsum("ij,ij->i", e_hat, east) ** 2 / n_rad + np.einsum("ij,ij->i", e_hat, north) ** 2 / m_rad
    cos_i = -np.einsum("ij,ij->i", n_hat, u_c)
    h_e = (
        (1.0 - np.einsum("ij,ij->i", u_t, e_hat) ** 2) / rho_t[:, 0]
        + (1.0 - np.einsum("ij,ij->i", u_c, e_hat) ** 2) / rho_c[:, 0]
        + 2.0 * k_n * cos_i
    )
    catalog.event_e_hat = e_hat
    catalog.event_u_c = u_c
    catalog.event_h_e = h_e


def kappa_for_catalog(
    catalog: SpecularCatalog,
    r_deputy_ecef_m: np.ndarray,
    delay_bin_m: float,
    *,
    outer_ring_path_m: float | None = None,
    overlap_alpha: float | None = None,
) -> np.ndarray:
    """
    σ = |e_hat · (u_d − u_c)| / sqrt(delay_bin · h_e) for every catalog event.

    ``r_deputy_ecef_m`` is ``(n_epoch, 3)`` on the catalog time grid.

    If ``overlap_alpha`` is set, events whose estimated chief–deputy specular
    separation exceeds ``overlap_alpha * r_outer`` are returned as NaN, where
    ``r_outer = sqrt(2 * outer_ring_path_m / h_e)`` and ``outer_ring_path_m``
    is the glistening-zone excess path (the GPS L1 C/A three-chip path, not
    three chips of the signal being scored). Separation uses a one-step
    Newton estimate from the chief SP (no deputy specular solve).
    """
    if catalog.event_e_hat is None:
        raise ValueError("catalog has no kappa geometry; call attach_kappa_geometry first")
    ep = catalog.event_epoch_idx
    x_s = catalog.event_r_specular_ecef_m
    d = x_s - np.asarray(r_deputy_ecef_m, dtype=float)[ep]
    u_d = d / np.linalg.norm(d, axis=1, keepdims=True)
    du = u_d - catalog.event_u_c
    sigma = np.abs(np.einsum("ij,ij->i", catalog.event_e_hat, du))
    kappa = sigma / np.sqrt(float(delay_bin_m) * catalog.event_h_e)
    if overlap_alpha is None:
        return kappa
    if outer_ring_path_m is None:
        raise ValueError("outer_ring_path_m is required when overlap_alpha is set")
    # Newton step for deputy SP from chief SP: Δ ≈ -H^{-1} P_T(u_d - u_c).
    n_hat = _surface_normal_batch(x_s)
    g = du - np.einsum("ij,ij->i", n_hat, du)[:, None] * n_hat
    g_mag = np.linalg.norm(g, axis=1)
    eg = np.zeros_like(g)
    movable = g_mag > 1e-15
    eg[movable] = g[movable] / g_mag[movable, None]
    e2 = F_GRS80 * (2.0 - F_GRS80)
    sin_lat = n_hat[:, 2]
    w = 1.0 - e2 * sin_lat**2
    n_rad = A_GRS80 / np.sqrt(w)
    m_rad = A_GRS80 * (1.0 - e2) / w**1.5
    lon = np.arctan2(n_hat[:, 1], n_hat[:, 0])
    east = np.column_stack((-np.sin(lon), np.cos(lon), np.zeros(lon.size)))
    north = np.cross(n_hat, east)
    k_n = (
        np.einsum("ij,ij->i", eg, east) ** 2 / n_rad
        + np.einsum("ij,ij->i", eg, north) ** 2 / m_rad
    )
    d_t = x_s - catalog.event_r_tx_ecef_m
    u_t = d_t / np.linalg.norm(d_t, axis=1, keepdims=True)
    rho_t = np.linalg.norm(d_t, axis=1)
    rho_c = np.linalg.norm(x_s - catalog.r_chief_ecef_m[ep], axis=1)
    u_c = catalog.event_u_c
    cos_i = -np.einsum("ij,ij->i", n_hat, u_c)
    h_g = (
        (1.0 - np.einsum("ij,ij->i", u_t, eg) ** 2) / rho_t
        + (1.0 - np.einsum("ij,ij->i", u_c, eg) ** 2) / rho_c
        + 2.0 * k_n * cos_i
    )
    sep = np.full(kappa.shape, np.inf)
    sep[movable] = g_mag[movable] / h_g[movable]
    r_outer = np.sqrt(2.0 * float(outer_ring_path_m) / catalog.event_h_e)
    kappa = kappa.copy()
    kappa[~(sep <= float(overlap_alpha) * r_outer)] = np.nan
    return kappa


def _build_specular_catalog(
    chief,
    tx: TxConstellationPropagator,
    t_final: float,
    dt: float,
    period: float,
    *,
    with_kappa: bool = False,
    max_incidence_rad: float | None = None,
) -> SpecularCatalog:
    """Propagate chief once and collect viable speculars (LOS-gated, vectorized)."""
    # Dummy relative state: only chief ECEF is needed for specular search.
    delta0 = _delta0(float(chief.a))
    times, states, chief0, _ = propagate_from_chief_and_relative(
        chief, delta0, t_final, dt
    )
    chief_hist, _ = roe_classical_element_histories(chief0, times, states)
    dyn_times = _dyn_times(times)
    r_c_eci, v_c_eci = classical_elements_to_eci_batch(
        chief_hist["sma_m"],
        chief_hist["ecc"],
        chief_hist["inc_rad"],
        chief_hist["raan_rad"],
        chief_hist["argp_rad"],
        chief_hist["M_rad"],
    )
    r_chief = eci_to_ecef_batch(r_c_eci, dyn_times)
    cat = catalog_from_chief_ecef(
        r_chief,
        times,
        period,
        tx,
        dyn_times=dyn_times,
        progress_label="specular catalog",
        max_incidence_rad=max_incidence_rad,
    )
    if with_kappa:
        omega = np.array([0.0, 0.0, EARTH_ROT_RATE])
        v_chief = eci_to_ecef_batch(v_c_eci, dyn_times) - np.cross(omega, r_chief)
        attach_kappa_geometry(cat, v_chief, tx, dyn_times)
    return cat


def _dyn_times(t_rel_s: np.ndarray) -> np.ndarray:
    t0 = dyn_time_from_utc(
        EPOCH_UTC.year,
        EPOCH_UTC.month,
        EPOCH_UTC.day,
        EPOCH_UTC.hour,
        EPOCH_UTC.minute,
        EPOCH_UTC.second + EPOCH_UTC.microsecond * 1e-6,
    )
    return t0 + np.asarray(t_rel_s, dtype=float)


def _run_angle_case_with_catalog(
    chief,
    delta0: np.ndarray,
    catalog: SpecularCatalog,
    t_final: float,
    dt: float,
    label: str,
    dof_value: float,
    *,
    dyn_times: np.ndarray | None = None,
    delay_bin_m: float | None = None,
    outer_ring_path_m: float | None = None,
    overlap_alpha: float | None = None,
) -> AngleRun:
    """
    Score one deputy on a catalog. σ is NaN when ``overlap_alpha`` is set and
    the estimated specular separation exceeds the outer-ring radius scaled by
    that factor.
    """
    times, states, chief0, _ = propagate_from_chief_and_relative(
        chief, delta0, t_final, dt
    )
    # Deputy classical history only — chief ECEF already lives on the catalog.
    dep_hist = roe_deputy_classical_history(chief0, times, states)
    if dyn_times is None:
        dyn_times = _dyn_times(times)
    else:
        dyn_times = np.asarray(dyn_times, dtype=float)
        if dyn_times.size != times.size:
            raise ValueError("dyn_times length must match propagation grid")

    r_d_eci, _ = classical_elements_to_eci_batch(
        dep_hist["sma_m"],
        dep_hist["ecc"],
        dep_hist["inc_rad"],
        dep_hist["raan_rad"],
        dep_hist["argp_rad"],
        dep_hist["M_rad"],
    )
    r_d_ecef = eci_to_ecef_batch(r_d_eci, dyn_times)

    catalog.ensure_packed()
    assert catalog.event_epoch_idx is not None
    assert catalog.event_r_tx_ecef_m is not None
    assert catalog.event_r_specular_ecef_m is not None

    kappa_all = None
    if delay_bin_m is not None:
        kappa_all = kappa_for_catalog(
            catalog, r_d_ecef, delay_bin_m,
            outer_ring_path_m=outer_ring_path_m,
            overlap_alpha=overlap_alpha,
        )
        # One sample per viable event. A failed overlap gate stays NaN and
        # counts as not resolved. Without the gate, drop non-finite samples.
        if overlap_alpha is None:
            kappa_all = kappa_all[np.isfinite(kappa_all)]

    n_viable = 0 if kappa_all is None else int(kappa_all.size)
    return AngleRun(
        label=label,
        delta=np.asarray(delta0, dtype=float).copy(),
        t_orbits=catalog.t_orbits,
        n_viable=n_viable,
        dof_value=float(dof_value),
        kappa_all=kappa_all,
    )
