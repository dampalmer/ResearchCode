"""Initialize Orekit JVM and load orekit-data (idempotent)."""

from __future__ import annotations

import os
from pathlib import Path

import jdk4py

_PKG_DIR = Path(__file__).resolve().parent
_OREKIT_DATA = _PKG_DIR / "orekit-data"
_INITIALIZED = False


def init_orekit() -> None:
    global _INITIALIZED
    if _INITIALIZED:
        return

    os.environ["JAVA_HOME"] = str(jdk4py.JAVA_HOME)
    import orekit_jpype as orekit  # noqa: WPS433

    orekit.initVM()
    from orekit_jpype.pyhelpers import setup_orekit_data  # noqa: WPS433

    if not _OREKIT_DATA.is_dir():
        raise FileNotFoundError(
            f"Missing orekit-data at {_OREKIT_DATA}. "
            "Clone https://gitlab.orekit.org/orekit/orekit-data.git into propagator_orekit/."
        )
    setup_orekit_data(str(_OREKIT_DATA), from_pip_library=False)
    _INITIALIZED = True
