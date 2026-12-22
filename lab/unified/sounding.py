"""Access layer for the observed Moore-2013 soundings (Norman OUN 72357).

The profile loading itself lives in ``lab/atmospheric_fv.py::load_sounding_profile``
so that the solver and the study scripts share one implementation.  This module
only fixes the repository paths and the two observation times committed in
``empirical/data/curated/moore_soundings.csv`` (12 and 18 UTC, 20 May 2013).
"""
from __future__ import annotations

import sys
from pathlib import Path
from typing import Any, Dict

_REPO = Path(__file__).resolve().parents[2]
_LAB = _REPO / "lab"
for _path in (str(_LAB), str(_LAB / "unified")):
    if _path not in sys.path:
        sys.path.insert(0, _path)

from core.atmospheric_fv import load_sounding_profile  # noqa: E402  (path bootstrap above)

SOUNDING_CSV = _REPO / "empirical" / "data" / "curated" / "moore_soundings.csv"
UTC_12 = "2013-05-20T12:00:00Z"
UTC_18 = "2013-05-20T18:00:00Z"


def load_sounding(utc: str = UTC_12) -> Dict[str, Any]:
    """Return the observed profile dict (height_agl_m, pressure_pa, temperature_k, meta)."""
    return load_sounding_profile(SOUNDING_CSV, utc=utc)


def sounding_config(utc: str = UTC_12) -> Dict[str, str]:
    """Config fragment that makes AtmosphericFiniteVolume use the observed background."""
    return {"sounding_csv": str(SOUNDING_CSV), "sounding_utc": utc}
