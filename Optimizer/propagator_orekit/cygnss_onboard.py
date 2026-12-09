"""CYGNSS onboard ECEF position/velocity → inertial RV and TEME osculating elements."""

from __future__ import annotations

from datetime import datetime, timezone

import numpy as np

from propagator_orekit.propagate import (  # noqa: E402 — init_orekit via propagate
    _ELEMENT_FRAME,
    _INERTIAL_FRAME,
    datetime_to_absolute_date,
)
from org.hipparchus.geometry.euclidean.threed import Vector3D  # noqa: E402
from org.orekit.frames import FramesFactory  # noqa: E402
from org.orekit.orbits import KeplerianOrbit  # noqa: E402
from org.orekit.utils import Constants, IERSConventions, PVCoordinates  # noqa: E402

_ITRF = FramesFactory.getITRF(IERSConventions.IERS_2010, True)


def unix_to_datetime(t_unix: float) -> datetime:
    return datetime.fromtimestamp(float(t_unix), tz=timezone.utc)


def ecef_to_eci_rv(
    time_unix: np.ndarray,
    pos_ecef_m: np.ndarray,
    vel_ecef_mps: np.ndarray,
    *,
    output_indices: np.ndarray | None = None,
) -> tuple[np.ndarray, np.ndarray]:
    """WGS84 ECEF position and velocity → EME2000 RV at each sample."""
    t = np.asarray(time_unix, dtype=float).reshape(-1)
    pos = np.asarray(pos_ecef_m, dtype=float)
    vel = np.asarray(vel_ecef_mps, dtype=float)
    if pos.shape != (t.size, 3) or vel.shape != (t.size, 3):
        raise ValueError("pos_ecef_m and vel_ecef_mps must be (N, 3) aligned with time_unix.")

    if output_indices is None:
        indices = np.arange(t.size, dtype=int)
    else:
        indices = np.asarray(output_indices, dtype=int).reshape(-1)

    r_out = np.empty((indices.size, 3), dtype=float)
    v_out = np.empty((indices.size, 3), dtype=float)
    for k, idx in enumerate(indices):
        date = datetime_to_absolute_date(unix_to_datetime(float(t[idx])))
        pv_ecef = PVCoordinates(
            Vector3D(float(pos[idx, 0]), float(pos[idx, 1]), float(pos[idx, 2])),
            Vector3D(float(vel[idx, 0]), float(vel[idx, 1]), float(vel[idx, 2])),
        )
        pv_eci = _ITRF.getTransformTo(_INERTIAL_FRAME, date).transformPVCoordinates(pv_ecef)
        p = pv_eci.getPosition()
        v_eci = pv_eci.getVelocity()
        r_out[k] = (p.getX(), p.getY(), p.getZ())
        v_out[k] = (v_eci.getX(), v_eci.getY(), v_eci.getZ())
    return r_out, v_out


def rv_to_osculating_coe_teme(
    epoch_utc: datetime,
    times_s: np.ndarray,
    pos_m: np.ndarray,
    vel_mps: np.ndarray,
) -> dict[str, np.ndarray]:
    """Osculating Keplerian elements in TEME at each sample."""
    epoch = datetime_to_absolute_date(epoch_utc)
    t = np.asarray(times_s, dtype=float).reshape(-1)
    pos = np.asarray(pos_m, dtype=float)
    vel = np.asarray(vel_mps, dtype=float)
    keys = ("sma_m", "ecc", "inc_rad", "raan_rad", "argp_rad", "nu_rad")
    out: dict[str, list[float]] = {k: [] for k in keys}
    for k, dt_s in enumerate(t):
        date = epoch.shiftedBy(float(dt_s))
        pv_em2000 = PVCoordinates(
            Vector3D(float(pos[k, 0]), float(pos[k, 1]), float(pos[k, 2])),
            Vector3D(float(vel[k, 0]), float(vel[k, 1]), float(vel[k, 2])),
        )
        pv_teme = _INERTIAL_FRAME.getTransformTo(_ELEMENT_FRAME, date).transformPVCoordinates(pv_em2000)
        orbit = KeplerianOrbit(pv_teme, _ELEMENT_FRAME, date, Constants.WGS84_EARTH_MU)
        out["sma_m"].append(float(orbit.getA()))
        out["ecc"].append(float(orbit.getE()))
        out["inc_rad"].append(float(orbit.getI()))
        out["raan_rad"].append(float(orbit.getRightAscensionOfAscendingNode()))
        out["argp_rad"].append(float(orbit.getPerigeeArgument()))
        out["nu_rad"].append(float(orbit.getTrueAnomaly()))
    return {k: np.asarray(v, dtype=float) for k, v in out.items()}
