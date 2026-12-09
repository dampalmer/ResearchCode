"""
Transmitter constellation position generator for the optimizer cost function.

Loads SOCRATES-style TLE catalogs for supported SoOp constellations and
propagates each satellite with Keplerian mean elements plus J2 secular and
short-period effects (see tx_orbit_j2.py).

Typical use in a cost function::

    tx = TxConstellationPropagator.from_socrates("GPS")
    t = tx.epoch_j2000 + 3600.0  # DynTime [s since J2000 TT]
    positions = tx.positions_eci(t)  # (n_sat, 3) ECI [m]
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np

from tx_orbit_j2 import (
    J2OrbitElements,
    SUPPORTED_TX_CONSTELLATIONS,
    _stack_j2_element_arrays,
    jd_to_dyn_time,
    parse_socrates_tle_file,
    propagate_satellites_j2,
    propagate_satellites_j2_series,
    tle_to_j2_elements,
)

# SOCRATES updateTxSc.m / createTxFiles.m naming variants
_CONSTELLATION_TLE_BASENAMES: dict[str, tuple[str, ...]] = {
    "MUOS": ("MUOS",),
    "ORBCOMM": ("ORBCOMM",),
    "GPS": ("GPS",),
    "GLONASS": ("GLONASS", "Glonass"),
    "Galileo": ("Galileo",),
    "Beidou": ("Beidou", "BEIDOU"),
    "NOAA": ("NOAA",),
    "Starlink": ("Starlink",),
    "Iridium": ("Iridium",),
    "SWARM": ("SWARM",),
    "METEOR": ("METEOR",),
    "Xona": ("Xona",),
}


def _repo_root() -> Path:
    return Path(__file__).resolve().parents[1]


def _default_socrates_tle_dirs() -> list[Path]:
    root = _repo_root() / "SOCRATES" / "orbit" / "42input"
    return [
        root / "Demo-design",
        root / "TLE2InputFiles",
        root / "Demo-space",
        root / "Demo-tower",
    ]


def resolve_tle_path(
    constellation: str,
    *,
    tle_path: str | Path | None = None,
    search_dirs: list[Path] | None = None,
) -> Path:
    if tle_path is not None:
        path = Path(tle_path).expanduser().resolve()
        if not path.is_file():
            raise FileNotFoundError(f"TLE file not found: {path}")
        return path

    key = constellation.strip()
    if key not in _CONSTELLATION_TLE_BASENAMES:
        supported = ", ".join(sorted(_CONSTELLATION_TLE_BASENAMES))
        raise ValueError(f"Unknown constellation {constellation!r}. Supported: {supported}")

    dirs = search_dirs if search_dirs is not None else _default_socrates_tle_dirs()
    for basename in _CONSTELLATION_TLE_BASENAMES[key]:
        filename = f"Inp_TLE_{basename}.txt"
        for directory in dirs:
            candidate = directory / filename
            if candidate.is_file():
                return candidate.resolve()

    raise FileNotFoundError(
        f"No bundled TLE file for {constellation!r}. "
        f"Pass tle_path= to TxConstellationPropagator.from_socrates(). "
        f"Searched: {', '.join(str(d) for d in dirs)}"
    )


@dataclass(frozen=True)
class TxSatellite:
    name: str
    elements: J2OrbitElements


class TxConstellationPropagator:
    """
    Propagate all satellites in one SoOp transmitter constellation.

    Times are SOCRATES DynTime: seconds since J2000 (TT), matching 42.
  """

    def __init__(
        self,
        constellation: str,
        satellites: list[TxSatellite],
        *,
        tle_path: Path | None = None,
        enable_j2: bool = True,
    ) -> None:
        if not satellites:
            raise ValueError(f"No satellites loaded for constellation {constellation!r}")
        self.constellation = constellation
        self.satellites = satellites
        self.tle_path = tle_path
        self.enable_j2 = enable_j2
        self._names = [sat.name for sat in satellites]
        self._elements = [sat.elements for sat in satellites]
        self._packed = _stack_j2_element_arrays(self._elements)
        epochs = np.array([el.epoch for el in self._elements], dtype=float)
        self.epoch_j2000 = float(np.min(epochs))

    @classmethod
    def from_tle_file(
        cls,
        constellation: str,
        tle_path: str | Path,
        *,
        enable_j2: bool = True,
        leap_sec: float = 37.0,
    ) -> TxConstellationPropagator:
        path = Path(tle_path).expanduser().resolve()
        satellites = _load_satellites_from_tle(path, enable_j2=enable_j2, leap_sec=leap_sec)
        return cls(constellation, satellites, tle_path=path, enable_j2=enable_j2)

    @classmethod
    def from_socrates(
        cls,
        constellation: str,
        *,
        tle_path: str | Path | None = None,
        enable_j2: bool = True,
        leap_sec: float = 37.0,
        search_dirs: list[Path] | None = None,
    ) -> TxConstellationPropagator:
        path = resolve_tle_path(constellation, tle_path=tle_path, search_dirs=search_dirs)
        return cls.from_tle_file(
            constellation,
            path,
            enable_j2=enable_j2,
            leap_sec=leap_sec,
        )

    @property
    def n_satellites(self) -> int:
        return len(self.satellites)

    @property
    def satellite_names(self) -> list[str]:
        return list(self._names)

    def positions_eci(self, dyn_time: float) -> np.ndarray:
        """ECI positions [m], shape (n_sat, 3), at one DynTime."""
        pos, _ = propagate_satellites_j2(
            self._elements, dyn_time, packed=self._packed
        )
        return pos

    def velocities_eci(self, dyn_time: float) -> np.ndarray:
        """ECI velocities [m/s], shape (n_sat, 3), at one DynTime."""
        _, vel = propagate_satellites_j2(
            self._elements, dyn_time, packed=self._packed
        )
        return vel

    def states_eci(self, dyn_time: float) -> tuple[np.ndarray, np.ndarray]:
        """Return (positions, velocities) each with shape (n_sat, 3)."""
        return propagate_satellites_j2(
            self._elements, dyn_time, packed=self._packed
        )

    def positions_eci_offset(self, dt_sec: float, *, ref_dyn_time: float | None = None) -> np.ndarray:
        """
        Positions at ref_dyn_time + dt_sec.

        If ref_dyn_time is omitted, uses the earliest TLE epoch in the catalog.
        """
        t0 = self.epoch_j2000 if ref_dyn_time is None else ref_dyn_time
        return self.positions_eci(t0 + dt_sec)

    def positions_eci_series(
        self,
        dyn_times: np.ndarray,
    ) -> np.ndarray:
        """Positions at multiple times, shape (n_times, n_sat, 3)."""
        pos, _ = propagate_satellites_j2_series(
            self._elements, dyn_times, packed=self._packed
        )
        return pos


class TxConstellationSet:
    """Bundle of transmitter propagators (e.g. GPS + MUOS + ORBCOMM)."""

    def __init__(self, propagators: dict[str, TxConstellationPropagator]) -> None:
        if not propagators:
            raise ValueError("At least one constellation propagator is required")
        self.propagators = dict(propagators)

    @classmethod
    def from_socrates(
        cls,
        constellations: list[str],
        *,
        enable_j2: bool = True,
        leap_sec: float = 37.0,
    ) -> TxConstellationSet:
        props = {
            name: TxConstellationPropagator.from_socrates(
                name, enable_j2=enable_j2, leap_sec=leap_sec
            )
            for name in constellations
        }
        return cls(props)

    @property
    def epoch_j2000(self) -> float:
        return min(prop.epoch_j2000 for prop in self.propagators.values())

    def positions_eci(self, dyn_time: float) -> dict[str, np.ndarray]:
        return {name: prop.positions_eci(dyn_time) for name, prop in self.propagators.items()}

    def all_positions_eci(self, dyn_time: float) -> np.ndarray:
        """Stack all constellations, shape (n_total_sat, 3)."""
        blocks = [prop.positions_eci(dyn_time) for prop in self.propagators.values()]
        return np.vstack(blocks)


def _load_satellites_from_tle(
    path: Path,
    *,
    enable_j2: bool,
    leap_sec: float,
) -> list[TxSatellite]:
    satellites: list[TxSatellite] = []
    for name, line1, line2 in parse_socrates_tle_file(str(path)):
        elements = tle_to_j2_elements(line1, line2, enable_j2=enable_j2, leap_sec=leap_sec)
        satellites.append(TxSatellite(name=name, elements=elements))
    return satellites


def dyn_time_from_utc(
    year: int,
    month: int,
    day: int,
    hour: int = 0,
    minute: int = 0,
    second: float = 0.0,
    *,
    leap_sec: float = 37.0,
) -> float:
    """
    Convert UTC calendar date to SOCRATES DynTime (seconds since J2000 TT).

    Uses the same TT offset as SOCRATES/42 (leap_sec + 32.184 s).
    """
    from tx_orbit_j2 import SECONDS_PER_DAY, _date_to_jd

    jd_utc = _date_to_jd(year, month, day) + (hour * 3600.0 + minute * 60.0 + second) / SECONDS_PER_DAY
    return jd_to_dyn_time(jd_utc, leap_sec=leap_sec)


if __name__ == "__main__":
    demo_constellations = ["GPS", "MUOS", "ORBCOMM", "Galileo"]
    for name in demo_constellations:
        try:
            prop = TxConstellationPropagator.from_socrates(name)
        except FileNotFoundError as exc:
            print(f"{name}: skipped ({exc})")
            continue
        t0 = prop.epoch_j2000
        pos = prop.positions_eci(t0)
        alt_km = (np.linalg.norm(pos, axis=1) - 6378137.0) / 1000.0
        print(
            f"{name}: {prop.n_satellites} sats from {prop.tle_path.name} | "
            f"alt range {alt_km.min():.0f}–{alt_km.max():.0f} km"
        )
