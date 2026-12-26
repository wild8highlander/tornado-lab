"""Package tornado_master_equation_lab: master-equation tornado laboratory."""

# Make the ensemble modules importable: some experiments (mass flow, cascade,
# boundary birth) reuse the tasks/ solver branches (atmospheric_fv, moisture,
# sounding). Add every tasks/<code>/ folder that carries a module of the same
# name to sys.path, mirroring the pipeline bootstrap.
import sys as _sys
from pathlib import Path as _Path

_REPO = _Path(__file__).resolve().parents[3]
if (_REPO / "tasks").is_dir():
    for _sib in sorted((_REPO / "tasks").glob("*/")):
        if (_sib / (_sib.name + ".py")).is_file() and str(_sib) not in _sys.path:
            _sys.path.append(str(_sib))

from .config import (
    ControlVector,
    PHI,
    THETA_B_RAD,
    THETA_NEEDLE_MACRO_RAD,
    THETA_NEEDLE_MICRO_RAD,
)
from .master_equation import evaluate_si_conical_master, evaluate_needle_twist_summary

__all__ = [
    "ControlVector",
    "PHI",
    "THETA_B_RAD",
    "THETA_NEEDLE_MACRO_RAD",
    "THETA_NEEDLE_MICRO_RAD",
    "evaluate_si_conical_master",
    "evaluate_needle_twist_summary",
]
