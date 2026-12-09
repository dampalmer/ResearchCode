"""
Per-constellation signal parameters for delay-Doppler geometry and SigDDGI.

The delay bin inside σ is ``DELAY_BIN_CHIPS`` of the signal's own path
``C_LIGHT / R``. For a navigation code, ``R`` is the chip rate. For a
downlink with no spreading code, ``R`` is the occupied bandwidth, so one
chip is the range resolution ``c / B``. The glistening-zone overlap path
is separate: it stays the GPS L1 C/A three-chip path for every fleet.
"""

from __future__ import annotations

import math

import numpy as np

C_LIGHT = 299_792_458.0

# Fraction of the scored signal's chip (or c/B) used as one delay bin.
DELAY_BIN_CHIPS = 0.25

# Delay bins in R(σ): quarter-chip bins out to three chips.
N_RESOLVABLE_BINS = 12

# Catalog / scoring incidence gate (receiver and transmitter at the specular point).
# CYGNSS wind retrieval commonly drops samples above ~55–60°; 90° is only the horizon.
MAX_INCIDENCE_DEG = 60.0

# Optional footprint-overlap gate for SigDDGI compliance: require
#   |x_s^d - x_s^c| <= OVERLAP_ALPHA * r_gz
# where r_gz = sqrt(2 * τ_gz / h_e) and τ_gz is the GPS L1 C/A three-chip
# excess path. The glistening zone is a slope contour, so that path does not
# scale with the signal being scored. None disables the gate.
# 1.0 = deputy SP inside the zone; 2.0 ≈ two such zones touch.
OVERLAP_ALPHA: float | None = None
OVERLAP_REFERENCE_CONSTELLATION = "GPS"

# Resolvability rings for σ, in chips of the signal being scored.
# The overlap contour reuses this chip count, but only of the GPS reference.
N_DELAY_RINGS = 6
DELAY_RING_STEP_CHIPS = 0.5  # so outermost ring is at N_DELAY_RINGS * step = 3 chips

# (carrier Hz, chip rate Hz, label) per constellation.
# Keys match tx_constellation_propagator catalog names, so
# ``--constellations <name>`` scores that fleet. For a downlink with no
# spreading code, the chip rate is the occupied bandwidth.
SIGNALS: dict[str, tuple[float, float, str]] = {
    "GPS": (1_575.42e6, 1.023e6, "L1 C/A, 1.023 Mcps"),
    "GLONASS": (1_602.0e6, 0.511e6, "L1 C/A, 1602 MHz, 0.511 Mcps"),
    "Galileo": (1_575.42e6, 1.023e6, "E1, 1.023 Mcps"),
    "Beidou": (1_561.098e6, 2.046e6, "B1I, 1561.098 MHz, 2.046 Mcps"),
    "MUOS": (370.0e6, 3.84e6, "370 MHz, 3.84 Mcps"),
    "ORBCOMM": (137.5e6, 10.0e3, "VHF subscriber, 137.5 MHz, 10 kHz"),
    "Iridium": (1_626.27e6, 35.0e3, "simplex, 1626.27 MHz, 35 kHz"),
    # Ku-band OFDM downlink; 240 MHz channel bandwidth (Humphreys et al. 2023), assumed.
    "Starlink": (11.7e9, 240.0e6, "Ku 11.7 GHz OFDM, 240 MHz (assumed)"),
    "SWARM": (137.5e6, 41.7e3, "LoRa, 137.5 MHz, 41.7 kHz"),
    "NOAA": (1_702.5e6, 2.5e6, "HRPT, 1702.5 MHz, 2.5 MHz"),
    "METEOR": (1_700.0e6, 2.5e6, "HRPT, 1700 MHz, 2.5 MHz"),
    # Pulsar X1, the L1-band navigation code. X5 (1190.51625 MHz, 10.23 Mcps)
    # is the companion signal and is not the rate used for the delay bin.
    # Nominal full constellation; see Inp_TLE_Xona.txt.
    "Xona": (1_593.3225e6, 1.023e6, "Pulsar X1, 1593.3225 MHz, 1.023 Mcps"),
}


def resolvable_fraction(sigma) -> np.ndarray:
    """Share of ambiguous pairs resolved at SigDDGI value σ. N_b = 12."""
    k = np.arange(1, N_RESOLVABLE_BINS + 1, dtype=float)
    weight = np.sqrt(k)
    values = np.asarray(sigma, dtype=float)
    out = np.zeros(values.shape, dtype=float)
    ok = np.isfinite(values) & (values > 0.0)
    if np.any(ok):
        rad = 1.0 - 1.0 / (8.0 * k * values[ok][..., None] ** 2)
        frac = np.sqrt(np.maximum(rad, 0.0))
        out[ok] = (frac * weight).sum(axis=-1) / weight.sum()
    return out


def sigma_for_resolvable_fraction(r_cut: float) -> float:
    """σ such that R(σ) equals the requested resolved-pair fraction."""
    target = float(r_cut)
    if not 0.0 < target < 1.0:
        raise ValueError(f"Resolved-pair fraction must be in (0, 1), got {target}.")
    lo = 1.0 / math.sqrt(8.0 * N_RESOLVABLE_BINS)
    hi = lo
    while float(resolvable_fraction(hi)) < target:
        hi *= 2.0
        if hi > 1.0e6:
            raise ValueError(f"No σ reaches resolved fraction {target}.")
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if float(resolvable_fraction(mid)) < target:
            lo = mid
        else:
            hi = mid
    return float(hi)


def chip_m(constellation: str) -> float:
    """One chip of bistatic path length [m]."""
    if constellation not in SIGNALS:
        raise KeyError(
            f"No signal model for {constellation!r} (have {', '.join(SIGNALS)}); "
            "add it to signal_models.SIGNALS"
        )
    return C_LIGHT / SIGNALS[constellation][1]


def delay_bin_m(constellation: str) -> float:
    """One delay bin of the scored signal, as bistatic path length [m]."""
    return DELAY_BIN_CHIPS * chip_m(constellation)


def outer_ring_path_m(constellation: str | None = None) -> float:
    """Excess path [m] of the α = 1 overlap ring.

    The ring is the glistening-zone contour, a fixed excess path equal to
    three chips of GPS L1 C/A. ``constellation`` is ignored. The delay bin
    inside σ follows the signal being scored and does not set this path.
    """
    del constellation
    return (
        N_DELAY_RINGS
        * DELAY_RING_STEP_CHIPS
        * chip_m(OVERLAP_REFERENCE_CONSTELLATION)
    )
