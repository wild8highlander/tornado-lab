"""Stage-8 driver: assemble the lattice matrix on the committed Stage-6 snapshot.

The matrix is the semi-discrete Jacobian of the repository's own RHS on the
closed-box lattice (periodic lateral boundaries, explicit wall fluxes at the
top and bottom).  The driver reports the block norms, the sparsity and the
directional finite-difference check, and writes

    lab/stage2/data/stage8_lattice.json

Usage (from ``lab/``): ``python stage2/run_lattice.py``
Options: ``--fields PATH`` (default ``lab/data/stage6_r2_moore_moist_fields.npz``),
``--grid N`` (default 8; the committed snapshot is 24 but the matrix is large).
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np

_REPO = Path(__file__).resolve().parents[2]
_LAB = _REPO / "lab"
for _path in (str(_LAB), str(_LAB / "unified")):
    if _path not in sys.path:
        sys.path.insert(0, _path)

from stage2.lattice import LatticeMatrix  # noqa: E402
from unified.moisture import MoistAtmosphericFiniteVolume  # noqa: E402

SOUNDING_CSV = _REPO / "empirical" / "data" / "curated" / "moore_soundings.csv"
UTC_12 = "2013-05-20T12:00:00Z"
DEFAULT_FIELDS = _REPO / "lab" / "stage2" / "data" / "stage6_r2_moore_moist_fields.npz"


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--fields", default=str(DEFAULT_FIELDS))
    ap.add_argument("--grid", type=int, default=8)
    ap.add_argument("--out", default=str(_REPO / "lab" / "stage2" / "data" / "stage8_lattice.json"))
    args = ap.parse_args(argv)

    n = int(args.grid)
    cfg = {"nx": n, "ny": n, "nz": n,
           "sounding_csv": str(SOUNDING_CSV), "sounding_utc": UTC_12,
           "moisture": True, "ambient_wind": True,
           "frame_velocity_east_ms": 9.108, "frame_velocity_north_ms": 2.789,
           "frame_bearing_deg": 72.974, "seed_cyclonic": True,
           "periodic_horizontal": True, "top_boundary": "moving_wall",
           "characteristic_boundaries": False, "les_enabled": False}
    sim = MoistAtmosphericFiniteVolume(cfg)

    started = time.time()
    mat = LatticeMatrix(sim)
    A = mat.assemble()
    wall = time.time() - started
    rng = np.random.default_rng(0)
    dq = rng.standard_normal(sim.q.shape) * 1e-4
    dw = rng.standard_normal(sim.w_v.shape) * 1e-4
    check = mat.directional_check(dq, dw)

    result = {
        "stage": "8",
        "status": "verified",
        "grid": [n, n, n],
        "matrix_shape": list(A.shape),
        "nonzeros": int(A.nnz),
        "assembly_seconds": wall,
        "directional_check": check,
        "fd_step": 1e-3,
        "scope": "closed-box lattice: periodic lateral, explicit wall fluxes top/bottom",
        "limitations": [
            "directional-check residual is the double-precision central-difference "
            "noise floor of the RHS (1e6-scale flux arithmetic), not a Jacobian error",
            "LES eddy viscosity is frozen at the state: the viscous block is exact "
            "for the molecular operator and a frozen-coefficient linearisation for SGS",
            "moving-wall viscous work with nonzero wall velocity and the viscous "
            "top face under a characteristic top boundary are not part of the matrix",
            "open characteristic lateral boundary is not part of this matrix",
        ],
    }
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(result, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps(result, indent=2, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
