#!/usr/bin/env python3
"""
Repeating space-track window for a chief and one or more transmitter fleets.

The scoring window is the shortest integer number of chief orbits on which
every requested fleet has also completed an integer number of orbits:

    N_c * T_c  ≈  N_t * T_t

T_c is the chief Keplerian period. T_t is the median orbital period of that
fleet (individual transmitters differ by minutes; the median is the fleet
clock). The match must close to within REL_TOL. One fleet is scored on its
own repeat. Several fleets share the shortest window that closes all of them,
so a pooled compliance still sees each fleet through a whole number of orbits.

For CYG02 this is 31 chief orbits for GPS (4 orbits) and for MUOS (2 orbits),
73 for Galileo alone (8 orbits), and 155 when Galileo is pooled with GPS or MUOS.
"""

from __future__ import annotations

import argparse
import sys
from dataclasses import dataclass
from pathlib import Path

import numpy as np

OPTIMIZER_DIR = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(OPTIMIZER_DIR))
sys.path.insert(0, str(Path(__file__).resolve().parent))

from j2_roe_core import MU_EARTH  # noqa: E402
from tx_constellation_propagator import TxConstellationPropagator  # noqa: E402

# |N_c T_c - N_t T_t| / (N_t T_t). 0.2% recovers the CYG02 windows used by hand:
# GPS 31, MUOS 31, Galileo 73, MUOS/GPS+Galileo 155.
REL_TOL = 2.0e-3
MAX_CHIEF_ORBITS = 2000


@dataclass(frozen=True)
class FleetClosure:
    name: str
    period_s: float
    n_tx: int
    closure: float


@dataclass(frozen=True)
class RepeatWindow:
    n_chief: int
    chief_period_s: float
    fleets: tuple[FleetClosure, ...]

    @property
    def duration_s(self) -> float:
        return self.n_chief * self.chief_period_s


def chief_period_s(a_m: float) -> float:
    """Keplerian period [s] from semimajor axis. Matches the scoring window."""
    a = float(a_m)
    return float(2.0 * np.pi * np.sqrt(a**3 / MU_EARTH))


def fleet_period_s(constellation: str) -> float:
    """Median orbital period [s] of a transmitter fleet."""
    tx = TxConstellationPropagator.from_socrates(constellation)
    motion = np.array([sat.elements.mean_motion for sat in tx.satellites], dtype=float)
    if np.any(motion <= 0.0):
        raise ValueError(f"{constellation} has a non-positive mean motion")
    return float(2.0 * np.pi / np.median(motion))


def _closure(n_chief: int, t_chief: float, t_tx: float) -> tuple[int, float] | None:
    n_tx = int(round(n_chief * t_chief / t_tx))
    if n_tx < 1:
        return None
    err = abs(n_chief * t_chief - n_tx * t_tx) / (n_tx * t_tx)
    return n_tx, float(err)


def repeat_window(
    a_m: float,
    constellations: list[str],
    *,
    rel_tol: float = REL_TOL,
    max_chief_orbits: int = MAX_CHIEF_ORBITS,
) -> RepeatWindow:
    """
    Shortest chief-orbit count that closes every fleet to ``rel_tol``.

    Raises if no count through ``max_chief_orbits`` meets the tolerance.
    The error names the closest candidate so the cap can be raised.
    """
    names = [n.strip() for n in constellations]
    if not names:
        raise ValueError("at least one constellation is required")
    t_chief = chief_period_s(a_m)
    periods = {name: fleet_period_s(name) for name in names}

    best: tuple[float, int, list[FleetClosure]] | None = None
    for n_chief in range(1, int(max_chief_orbits) + 1):
        fleets: list[FleetClosure] = []
        worst = 0.0
        closed = True
        for name in names:
            hit = _closure(n_chief, t_chief, periods[name])
            if hit is None:
                closed = False
                break
            n_tx, err = hit
            worst = max(worst, err)
            fleets.append(FleetClosure(name, periods[name], n_tx, err))
        if not closed:
            continue
        if best is None or worst < best[0]:
            best = (worst, n_chief, fleets)
        if worst <= rel_tol:
            return RepeatWindow(n_chief, t_chief, tuple(fleets))

    if best is None:
        raise RuntimeError(
            f"No repeating space track within {max_chief_orbits} chief orbits "
            f"for {', '.join(names)}"
        )
    raise RuntimeError(
        f"No repeating space track within {rel_tol:.3%} closure and "
        f"{max_chief_orbits} chief orbits for {', '.join(names)}. "
        f"Closest is {best[1]} chief orbits at {best[0]:.3%} closure."
    )


def format_window(window: RepeatWindow) -> str:
    lines = ["Repeating space track:"]
    for fleet in window.fleets:
        lines.append(
            f"  {fleet.name}: {window.n_chief} chief orbits = {fleet.n_tx} "
            f"transmitter orbits (median period {fleet.period_s / 3600:.3f} h, "
            f"closure {100.0 * fleet.closure:.3f}%)"
        )
    lines.append(
        f"  window: {window.n_chief} chief orbits, "
        f"{window.duration_s / 86400:.3f} day"
    )
    return "\n".join(lines)


def window_for_chief(chief, constellations: list[str]) -> RepeatWindow:
    return repeat_window(float(chief.a), constellations)


def _parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    from cygnss_chief import add_chief_arguments

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--chief-sat", type=int, default=2)
    add_chief_arguments(p)
    p.add_argument("--constellations", nargs="+", required=True)
    p.add_argument(
        "--quiet",
        action="store_true",
        help="Print only the chief-orbit count. The description goes to stderr.",
    )
    return p.parse_args(argv)


def main(argv: list[str] | None = None) -> None:
    args = _parse_args(argv)
    from cygnss_chief import load_chief

    chief = load_chief(args)
    window = window_for_chief(chief, list(args.constellations))
    text = format_window(window)
    if args.quiet:
        print(text, file=sys.stderr)
        print(window.n_chief)
    else:
        print(text)


if __name__ == "__main__":
    main()
