"""Orekit high-fidelity Cowell propagator for CYGNSS / SOCRATES validation."""

from __future__ import annotations

from dataclasses import dataclass
from datetime import datetime, timezone
from typing import Any

import jpype
import numpy as np

from propagator_orekit.runtime import init_orekit

init_orekit()

from org.hipparchus.geometry.euclidean.threed import Vector3D  # noqa: E402
from org.hipparchus.ode.nonstiff import DormandPrince853Integrator  # noqa: E402
from org.orekit.bodies import CelestialBodyFactory, OneAxisEllipsoid  # noqa: E402
from org.orekit.forces.drag import DragForce, IsotropicDrag  # noqa: E402
from org.orekit.forces.gravity import (  # noqa: E402
    HolmesFeatherstoneAttractionModel,
    ThirdBodyAttraction,
)
from org.orekit.forces.gravity.potential import GravityFieldFactory  # noqa: E402
from org.orekit.forces.radiation import (  # noqa: E402
    IsotropicRadiationSingleCoefficient,
    SolarRadiationPressure,
)
from org.orekit.frames import FramesFactory  # noqa: E402
from org.orekit.models.earth.atmosphere import (  # noqa: E402
    NRLMSISE00,
    NRLMSISE00InputParameters,
)
from org.orekit.orbits import KeplerianOrbit, OrbitType  # noqa: E402
from org.orekit.propagation import SpacecraftState  # noqa: E402
from org.orekit.propagation.numerical import NumericalPropagator  # noqa: E402
from org.orekit.time import AbsoluteDate, TimeScalesFactory  # noqa: E402
from org.orekit.utils import Constants, IERSConventions, PVCoordinates  # noqa: E402

SC_MASS_KG = 27.8
DRAG_CD = 2.2
BALLISTIC_DRAG_AREA_M2 = 0.005
SRP_AREA_M2 = 0.005
SRP_RADIATION_COEFF = 1.2
F107 = 230.0
AP = 100.0

_INERTIAL_FRAME = FramesFactory.getEME2000()
_ELEMENT_FRAME = FramesFactory.getTEME()
_ITRF = FramesFactory.getITRF(IERSConventions.IERS_2010, True)
_UTC = TimeScalesFactory.getUTC()
_EARTH = OneAxisEllipsoid(
    Constants.WGS84_EARTH_EQUATORIAL_RADIUS,
    Constants.WGS84_EARTH_FLATTENING,
    _ITRF,
)


@jpype.JImplements(NRLMSISE00InputParameters)
class _FixedMsisParameters:
    """Constant F10.7 / Ap for dates outside CSSI space-weather tables (e.g. 2026)."""

    def __init__(self, f107: float, ap: float) -> None:
        self._f107 = float(f107)
        self._ap = float(ap)
        self._tmin = AbsoluteDate(2000, 1, 1, 0, 0, 0.0, _UTC)
        self._tmax = AbsoluteDate(2100, 1, 1, 0, 0, 0.0, _UTC)

    @jpype.JOverride
    def getDailyFlux(self, date) -> float:
        return self._f107

    @jpype.JOverride
    def getAverageFlux(self, date) -> float:
        return self._f107

    @jpype.JOverride
    def getAp(self, date):
        return jpype.JArray(jpype.JDouble)([self._ap] * 7)

    @jpype.JOverride
    def getMinDate(self):
        return self._tmin

    @jpype.JOverride
    def getMaxDate(self):
        return self._tmax


@dataclass(frozen=True)
class OrekitPropagationConfig:
    grav_degree: int = 20
    grav_order: int = 20
    enable_drag: bool = True
    enable_srp: bool = True
    enable_third_body: bool = True
    mass_kg: float = SC_MASS_KG
    drag_cd: float = DRAG_CD
    drag_area_m2: float = BALLISTIC_DRAG_AREA_M2
    srp_area_m2: float = SRP_AREA_M2
    srp_radiation_coeff: float = SRP_RADIATION_COEFF
    f107: float = F107
    ap: float = AP
    min_step_s: float = 0.001
    max_step_s: float = 300.0
    position_tolerance: float = 1e-12
    velocity_tolerance: float = 1e-12


def datetime_to_absolute_date(dt: datetime) -> AbsoluteDate:
    if dt.tzinfo is None:
        dt = dt.replace(tzinfo=timezone.utc)
    dt = dt.astimezone(timezone.utc)
    micro = dt.microsecond
    sec = dt.second + micro / 1_000_000.0
    return AbsoluteDate(dt.year, dt.month, dt.day, dt.hour, dt.minute, sec, _UTC)


def _eci_state_from_rv(
    pos_m: np.ndarray,
    vel_mps: np.ndarray,
    epoch: AbsoluteDate,
    mass_kg: float,
) -> SpacecraftState:
    pv = PVCoordinates(
        Vector3D(float(pos_m[0]), float(pos_m[1]), float(pos_m[2])),
        Vector3D(float(vel_mps[0]), float(vel_mps[1]), float(vel_mps[2])),
    )
    orbit = KeplerianOrbit(pv, _INERTIAL_FRAME, epoch, Constants.WGS84_EARTH_MU)
    return SpacecraftState(orbit, float(mass_kg))


def _osculating_coe_dict(state: SpacecraftState) -> dict[str, float]:
    pv = state.getPVCoordinates(_ELEMENT_FRAME)
    orbit = KeplerianOrbit(pv, _ELEMENT_FRAME, state.getDate(), Constants.WGS84_EARTH_MU)
    return {
        "sma_m": float(orbit.getA()),
        "ecc": float(orbit.getE()),
        "inc_rad": float(orbit.getI()),
        "raan_rad": float(orbit.getRightAscensionOfAscendingNode()),
        "argp_rad": float(orbit.getPerigeeArgument()),
        "nu_rad": float(orbit.getTrueAnomaly()),
    }


_FORCE_MODELS_CACHE: dict[tuple, tuple] = {}


def _config_cache_key(config: OrekitPropagationConfig) -> tuple:
    return (
        int(config.grav_degree),
        int(config.grav_order),
        bool(config.enable_drag),
        bool(config.enable_srp),
        bool(config.enable_third_body),
        float(config.mass_kg),
        float(config.drag_cd),
        float(config.drag_area_m2),
        float(config.srp_area_m2),
        float(config.srp_radiation_coeff),
        float(config.f107),
        float(config.ap),
        float(config.min_step_s),
        float(config.max_step_s),
        float(config.position_tolerance),
        float(config.velocity_tolerance),
    )


def _cached_force_models(config: OrekitPropagationConfig) -> tuple:
    """
    Build gravity / drag / SRP / third-body models once per config.

    Force models are immutable w.r.t. the spacecraft initial state, so they can
    be reused across deputy evaluations (new propagator + new IC each time).
    """
    key = _config_cache_key(config)
    cached = _FORCE_MODELS_CACHE.get(key)
    if cached is not None:
        return cached

    models: list = []
    provider = GravityFieldFactory.getNormalizedProvider(
        config.grav_degree, config.grav_order
    )
    models.append(HolmesFeatherstoneAttractionModel(_EARTH.getBodyFrame(), provider))

    if config.enable_drag:
        atmo = NRLMSISE00(
            _FixedMsisParameters(config.f107, config.ap),
            CelestialBodyFactory.getSun(),
            _EARTH,
        )
        models.append(DragForce(atmo, IsotropicDrag(config.drag_area_m2, config.drag_cd)))

    if config.enable_srp:
        sun = CelestialBodyFactory.getSun()
        models.append(
            SolarRadiationPressure(
                sun,
                _EARTH,
                IsotropicRadiationSingleCoefficient(
                    config.srp_area_m2, config.srp_radiation_coeff
                ),
            )
        )

    if config.enable_third_body:
        models.append(ThirdBodyAttraction(CelestialBodyFactory.getSun()))
        models.append(ThirdBodyAttraction(CelestialBodyFactory.getMoon()))

    cached = tuple(models)
    _FORCE_MODELS_CACHE[key] = cached
    return cached


def _build_propagator(
    initial_state: SpacecraftState,
    config: OrekitPropagationConfig,
) -> NumericalPropagator:
    integrator = DormandPrince853Integrator(
        config.min_step_s,
        config.max_step_s,
        config.position_tolerance,
        config.velocity_tolerance,
    )
    prop = NumericalPropagator(integrator)
    prop.setOrbitType(OrbitType.KEPLERIAN)
    prop.setInitialState(initial_state)
    for force in _cached_force_models(config):
        prop.addForceModel(force)
    return prop


def orekit_propagate_rv_history(
    pos_m: np.ndarray,
    vel_mps: np.ndarray,
    epoch_utc: datetime,
    times_s: np.ndarray,
    *,
    config: OrekitPropagationConfig | None = None,
    include_osculating: bool = True,
) -> dict[str, Any]:
    """
    Numerical Cowell propagation; returns EME2000 RV and optional TEME osculating
    elements.

    Set ``include_osculating=False`` when only positions/velocities are needed
    (e.g. specular scoring) — skips the expensive TEME Keplerian conversion at
    every sample.
    """
    config = config or OrekitPropagationConfig()
    times = np.asarray(times_s, dtype=float).reshape(-1)
    if times.size == 0:
        raise ValueError("times_s must be non-empty.")
    if times[0] != 0.0:
        raise ValueError("times_s[0] must be 0 (epoch sample).")

    epoch = datetime_to_absolute_date(epoch_utc)
    state0 = _eci_state_from_rv(pos_m, vel_mps, epoch, config.mass_kg)
    prop = _build_propagator(state0, config)

    t_final = float(times[-1])
    generator = prop.getEphemerisGenerator()
    prop.propagate(epoch.shiftedBy(t_final))
    ephem = generator.getGeneratedEphemeris()

    n = int(times.size)
    pos_eci_m = np.empty((n, 3), dtype=float)
    vel_eci_mps = np.empty((n, 3), dtype=float)
    osc: dict[str, np.ndarray] | None
    if include_osculating:
        osc = {
            "sma_m": np.empty(n, dtype=float),
            "ecc": np.empty(n, dtype=float),
            "inc_rad": np.empty(n, dtype=float),
            "raan_rad": np.empty(n, dtype=float),
            "argp_rad": np.empty(n, dtype=float),
            "nu_rad": np.empty(n, dtype=float),
        }
    else:
        osc = None

    for i, t in enumerate(times):
        state = ephem.propagate(epoch.shiftedBy(float(t)))
        pv_eci = state.getPVCoordinates(_INERTIAL_FRAME)
        p = pv_eci.getPosition()
        v = pv_eci.getVelocity()
        pos_eci_m[i, 0] = float(p.getX())
        pos_eci_m[i, 1] = float(p.getY())
        pos_eci_m[i, 2] = float(p.getZ())
        vel_eci_mps[i, 0] = float(v.getX())
        vel_eci_mps[i, 1] = float(v.getY())
        vel_eci_mps[i, 2] = float(v.getZ())
        if osc is not None:
            sample = _osculating_coe_dict(state)
            for key in osc:
                osc[key][i] = sample[key]

    grav_label = f"{config.grav_degree}×{config.grav_order} grav"
    if config.grav_degree == 2 and config.grav_order == 0:
        grav_label = "J2 grav"

    forces = [grav_label]
    if config.enable_drag:
        forces.append("drag")
    if config.enable_srp:
        forces.append("SRP")
    if config.enable_third_body:
        forces.append("3rd body")

    return {
        "times_s": times,
        "pos_eci_m": pos_eci_m,
        "vel_eci_mps": vel_eci_mps,
        "osc": osc if osc is not None else {},
        "config": config,
        "force_label": " + ".join(forces),
        "frame": "TEME (elements); EME2000 propagation",
        "integrator": "DormandPrince853 (adaptive)",
    }
