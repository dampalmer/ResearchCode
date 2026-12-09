"""
J2-invariant ROE design vector.

The four free ROEs are carried in physical units throughout the pipeline,
``x = (δλ [km or m], δe_x, δe_y, δi_y [km or m])``; ``_delta0`` maps them to
the dimensionless quasi-nonsingular ROE vector with ``δa = δi_x = 0``.
"""

from __future__ import annotations

import numpy as np

# Reference formation for demonstrations (DOF-effect figure, delay-Doppler maps).
BASE_ALONG_M = 30_000.0  # δλ along-track offset
BASE_DIY_M = 20_000.0  # δi_y cross-track amplitude
BASE_DEX = 0.0010
BASE_DEY = 0.0000


def _delta0(
    a_m: float,
    *,
    dlambda_m: float = 0.0,
    dex: float = 0.0,
    dey: float = 0.0,
    diy_m: float = 0.0,
) -> np.ndarray:
    """Near-circular J2-invariant ROE vector (δa = δi_x = 0)."""
    return np.array(
        [0.0, dlambda_m / a_m, dex, dey, 0.0, diy_m / a_m],
        dtype=float,
    )
