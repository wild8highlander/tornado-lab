"""Stage-11 driver: construct, balance, hold and analyse a tornado state.

Builds the balanced tornado state of `stage2.tornado_state` on the closed-box
lattice over the observed moist sounding, verifies the exact holding force,
decomposes the residual (central dynamics vs Rusanov dissipation) and
computes the linear growth rates through the repaired 2.2 lattice matrix.
Writes

    lab/stage2/data/stage11_tornado_state.json

Usage (from ``lab/``): ``python stage2/run_tornado_state.py``
Options: ``--grid N`` (default 8), ``--u-max MS`` (default 30),
``--rc M`` (default 2000 at grid 8; resolve the core with rc >= 2 dx),
``--corrections K`` (default 2), ``--no-spectrum``.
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


def main(argv=None) -> int:
    from unified.moisture import MoistAtmosphericFiniteVolume
    from stage2.tornado_state import (build_tornado_state, holding_force,
                                      holding_force_tracer, linear_growth_bound,
                                      residual_decomposition, step_held)

    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--grid", type=int, default=8)
    ap.add_argument("--u-max", type=float, default=30.0)
    ap.add_argument("--rc", type=float, default=None)
    ap.add_argument("--corrections", type=int, default=2)
    ap.add_argument("--hold-steps", type=int, default=3)
    ap.add_argument("--no-spectrum", action="store_true")
    ap.add_argument("--out", default=str(_REPO / "lab" / "stage2" / "data"
                                         / "stage11_tornado_state.json"))
    args = ap.parse_args(argv)

    n = int(args.grid)
    rc = float(args.rc) if args.rc is not None else 2.5 * (6000.0 / n)
    cfg = {"nx": n, "ny": n, "nz": n,
           "sounding_csv": str(_REPO / "empirical" / "data" / "curated"
                               / "moore_soundings.csv"),
           "sounding_utc": "2013-05-20T12:00:00Z",
           "moisture": True, "ambient_wind": False,
           "periodic_horizontal": True, "top_boundary": "moving_wall",
           "characteristic_boundaries": False, "les_enabled": False}
    sim = MoistAtmosphericFiniteVolume(cfg)

    t0 = time.time()
    q, meta = build_tornado_state(sim, u_max=args.u_max, rc=rc,
                                  corrections=args.corrections)
    build_seconds = time.time() - t0
    dec = residual_decomposition(sim, q)

    force = holding_force(sim, q)
    force_t = holding_force_tracer(sim, q)
    fixed_point_residual = float(np.max(np.abs(sim.rhs(q) + force)))
    w0 = np.array(sim.w_v, dtype=float)
    qn, wvn = q.copy(), w0.copy()
    dt = 0.05
    for _ in range(int(args.hold_steps)):
        qn, wvn = step_held(sim, qn, wvn, force, force_t, dt)
    hold_drift = float(np.max(np.abs(qn - q)))

    result = {
        "stage": "11",
        "status": "verified-construct",
        "grid": meta["grid"],
        "spacing_m": meta["spacing_m"],
        "design": {"u_max_ms": meta["u_max_design_ms"],
                   "core_radius_m": meta["core_radius_design_m"],
                   "rc_over_dx": float(rc / (6000.0 / n)),
                   "barotropic": meta["barotropic"],
                   "depth_uniform_correction": meta["depth_uniform_correction"]},
        "vortex_metrics": {
            "tangential_max_ms": meta["tangential_max_ms"],
            "vorticity_max_s1": meta["vorticity_max_s1"],
            "core_vorticity_identity_s1": meta["core_vorticity_identity_s1"],
            "pressure_deficit_center_pa": meta["pressure_deficit_center_pa"],
            "pressure_deficit_identity_pa": meta["pressure_deficit_identity_pa"],
            "circulation_1km_m2_s": meta["circulation_1km_m2_s"]},
        "residual_history": meta["residual_history"],
        "residual_before": meta["residual_before"],
        "residual_after": meta["residual_after"],
        "residual_decomposition": dec,
        "forcing_scale_n_m3": float(np.mean(sim.rho_bg3[:, :, 0])
                                    * args.u_max ** 2 / rc),
        "holding": {"fixed_point_residual_max": fixed_point_residual,
                    "held_steps": int(args.hold_steps),
                    "held_drift_max": hold_drift},
        "build_seconds": build_seconds,
        "scope": "closed-box lattice: periodic lateral, wall top/bottom, "
                 "barotropic design state over the observed moist sounding",
        "limitations": [
            "the tangential profile is a design parameter of the construct, "
            "not a literature import; its consequences are derived identities",
            "the residual floor is the shear-aware Rusanov dissipation "
            "(numerical viscosity ~0.5 a dx at the core): it is not a gradient, "
            "cannot be pressure-balanced, and is held exactly by the holding force",
            "the barotropic depth-uniform equilibrium carries the O(dDelta rho/rho) "
            "stratification compromise aloft; a warm-core density perturbation "
            "is a documented next step",
            "the spectral abscissa is a measured property of the discrete "
            "spectrum at this resolution, not a real-tornado stability claim",
        ],
    }
    if not args.no_spectrum:
        t0 = time.time()
        gb = linear_growth_bound(sim, q, k=6)
        result["linear_spectrum"] = gb
        result["spectrum_seconds"] = time.time() - t0

    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(result, indent=2, ensure_ascii=False) + "\n",
                   encoding="utf-8")
    print(json.dumps(result, indent=2, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    main()
