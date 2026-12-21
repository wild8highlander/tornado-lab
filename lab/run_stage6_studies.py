"""Stage-6 milestone R4: convergence and sensitivity policy for the coupled
Moore configuration (grid ladder, dt refinement, seed ensemble, Coriolis).

ROADMAP R4 specifies a grid ladder 48 -> 64 -> 96 on the Moore configuration.
That full ladder is hours of NumPy compute, so the defaults here are the
modest ladder 24 -> 32 with a short horizon: the harness is the deliverable,
the committed protocol records exactly what was run, and the full ladder is
one command away:

    python run_stage6_studies.py --full            # 48, 64, 96, 24 steps
    python run_stage6_studies.py --ladder 24,32 --steps 8   # quick check

Studies (each writes cached per-run JSONs under ``data/stage6_r4_cache/`` so
interrupted sweeps resume):

1. grid ladder on the R2 coupled configuration (sounding + Coriolis +
   moisture + storm-relative wind + radar-bounded seed);
2. dt refinement at the finest ladder grid (stable_dt and stable_dt/2);
3. seed-variant ensemble: +-10 % on ``velocity_scale_ms``;
4. Coriolis sensitivity: the R2 case with rotation off.

A GCI-style table (Roache, formal order p = 2, safety factor Fs = 1.25) is
computed between successive ladder pairs for enstrophy, peak vorticity and
peak speed.  Like every Stage-5/6 sensitivity study, this is a
sensitivity/resolution-difference report, NOT a convergence proof: the
committed protocol states that explicitly.
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path
from typing import Any, Dict, List

import numpy as np

_LAB = Path(__file__).resolve().parent
_REPO = _LAB.parent
for _path in (str(_LAB), str(_LAB / "unified")):
    if _path not in sys.path:
        sys.path.insert(0, _path)

from moisture import MoistAtmosphericFiniteVolume  # noqa: E402
from moving_frame import (  # noqa: E402
    build_seed_config,
    frame_velocity_vector,
    load_committed_couplets,
    load_track_timing,
    radar_bound_velocity_scale,
    time_alignment,
)
from radar_reference import load_radar_volume  # noqa: E402
from run_unified_moore import moore_coriolis_f_s1  # noqa: E402

DATA = _LAB / "data"
CACHE = DATA / "stage6_r4_cache"
SOUNDING_CSV = _REPO / "empirical" / "data" / "curated" / "moore_soundings.csv"
UTC_12 = "2013-05-20T12:00:00Z"

GCI_FS = 1.25
GCI_P = 2.0  # formal order of the second-order finite-volume core


def coupled_config(grid: int, velocity_scale_factor: float = 1.0,
                   rotation: bool = True) -> Dict[str, Any]:
    """The R2 coupled Moore configuration at a requested grid and seed variant."""
    timing = load_track_timing()
    couplet = load_committed_couplets()["observed_reference"]["tornado_couplets_track_anchored"]
    volume = load_radar_volume()
    radar = {"volume_start_utc": str(volume["volume_start_utc"]),
             "volume_end_utc": str(volume["volume_end_utc"])}
    alignment = time_alignment(timing, radar)
    frame = frame_velocity_vector(timing)
    bound = radar_bound_velocity_scale(couplet)
    config = build_seed_config(timing, alignment, frame, couplet, bound,
                               SOUNDING_CSV, UTC_12, moore_coriolis_f_s1(),
                               grid=grid, les=True)
    config["velocity_scale_ms"] *= velocity_scale_factor
    if not rotation:
        config["rotation"] = False
        config["coriolis_f_s1"] = 0.0
    return config


def run_case(tag: str, config: Dict[str, Any], steps: int, dt_factor: float = 1.0,
             use_cache: bool = True) -> Dict[str, Any]:
    """One coupled run with diagnostics summary; cached by tag.

    ``dt_factor`` scales the RK2 time step below the stable CFL value and
    increases the step count by the same factor, so the physical horizon
    ``steps * dt`` stays comparable across dt-refinement pairs.
    """
    cache_path = CACHE / f"{tag}.json"
    if use_cache and cache_path.exists():
        return json.loads(cache_path.read_text(encoding="utf-8"))
    started = time.time()
    sim = MoistAtmosphericFiniteVolume(config)
    dt = sim.stable_dt() * dt_factor
    steps_eff = max(int(round(steps / dt_factor)), 2) if dt_factor > 0 else int(steps)
    for _ in range(steps_eff):
        sim.step_once(dt)
    wall = time.time() - started
    final = sim.history[-1]
    summary = {
        "tag": tag,
        "config": {k: v for k, v in sim.config.items()},
        "steps": steps_eff,
        "dt_factor": dt_factor,
        "dt_base_s": sim.stable_dt(),
        "mean_dt_s": dt,
        "final_time_s": final["time_s"],
        "wall_seconds": wall,
        "metrics": {
            "enstrophy_s2": final["enstrophy_s2"],
            "vorticity_max_s1": final["vorticity_max_s1"],
            "speed_max_ms": final["speed_max_ms"],
            "radial_velocity_mean_ms": final["radial_velocity_mean_ms"],
            "viscous_dissipation_w_m3": final["viscous_dissipation_w_m3"],
            "sgs_dissipation_w_m3": final["sgs_dissipation_w_m3"],
            "surface_mixing_ratio_g_kg": final.get("surface_mixing_ratio_g_kg"),
            "column_water_vapour_mm": final.get("column_water_vapour_mm"),
        },
    }
    CACHE.mkdir(parents=True, exist_ok=True)
    cache_path.write_text(json.dumps(summary, indent=2, ensure_ascii=False, allow_nan=False), encoding="utf-8")
    return summary


def gci_pair(coarse: float, fine: float, ratio: float) -> Dict[str, Any]:
    """Roache grid-convergence-index style difference between two grids.

    eps = (f_coarse - f_fine) / f_fine; GCI_fine = Fs |eps| / (r^p - 1).
    This quantifies the resolution difference; it does NOT certify
    convergence (three grids and monotonicity would be needed for that).
    """
    if not fine or not np.isfinite(fine) or abs(fine) < 1e-30:
        return {"relative_difference_percent": None, "gci_fine_percent": None}
    eps = (coarse - fine) / fine
    return {
        "relative_difference_percent": 100.0 * eps,
        "gci_fine_percent": 100.0 * GCI_FS * abs(eps) / (ratio ** GCI_P - 1.0),
    }


def gci_table(runs: List[Dict[str, Any]]) -> List[Dict[str, Any]]:
    rows = []
    for a, b in zip(runs[:-1], runs[1:]):
        # a is coarser (smaller grid) when the ladder is ascending.
        h_a = a["config"]["lx_m"] / a["config"]["nx"]
        h_b = b["config"]["lx_m"] / b["config"]["nx"]
        ratio = h_a / h_b
        for metric, value in a["metrics"].items():
            coarse_v = value
            fine_v = b["metrics"].get(metric)
            if coarse_v is None or fine_v is None:
                continue
            g = gci_pair(coarse_v, fine_v, ratio)
            rows.append({
                "pair": f"{a['config']['nx']}^3 -> {b['config']['nx']}^3",
                "metric": metric,
                "coarse": coarse_v, "fine": fine_v,
                **g,
            })
    return rows


def main(argv: list[str] | None = None) -> Dict[str, Any]:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--ladder", type=str, default="24,32",
                        help="comma-separated grid sizes, ascending")
    parser.add_argument("--steps", type=int, default=12)
    parser.add_argument("--full", action="store_true",
                        help="full ROADMAP ladder 48,64,96 with 24 steps (hours)")
    parser.add_argument("--dt-factors", type=str, default="1.0,0.5")
    parser.add_argument("--no-cache", action="store_true")
    args = parser.parse_args(argv)

    if args.full:
        ladder = [48, 64, 96]
        steps = max(args.steps, 24)
    else:
        ladder = [int(x) for x in args.ladder.split(",")]
        steps = int(args.steps)
    dt_factors = [float(x) for x in args.dt_factors.split(",")]

    result: Dict[str, Any] = {
        "stage": "6-R4",
        "study": "convergence and sensitivity policy for the coupled Moore configuration "
                 "(R2 seed: sounding + Coriolis + moisture + storm-relative wind)",
        "design": {
            "grid_ladder": ladder,
            "steps_per_run": steps,
            "dt_factors": dt_factors,
            "seed_ensemble": [-0.10, +0.10],
            "coriolis_control": True,
        },
        "interpretation": "sensitivity/resolution-difference report with a GCI-style table; "
                          "NOT a convergence proof (the ladder is too short to claim one)",
        "runs": {},
    }

    # 1. Grid ladder.
    ladder_runs = []
    for n in ladder:
        run = run_case(f"grid_{n}", coupled_config(n), steps, use_cache=not args.no_cache)
        ladder_runs.append(run)
        result["runs"][f"grid_{n}"] = run
    result["gci_table"] = gci_table(ladder_runs)

    # 2. dt refinement at the finest grid (run_case keeps the horizon fixed).
    #    The x1.0 reference is the ladder run itself; skip it here.
    finest = ladder[-1]
    for factor in dt_factors:
        if abs(factor - 1.0) < 1e-12:
            continue
        tag = f"dt_{finest}_x{factor}"
        run = run_case(tag, coupled_config(finest), steps, dt_factor=factor,
                       use_cache=not args.no_cache)
        result["runs"][tag] = run
    fine_ref = result["runs"][f"grid_{finest}"]
    dt_rows = []
    for factor in dt_factors:
        if abs(factor - 1.0) < 1e-12:
            continue
        run = result["runs"][f"dt_{finest}_x{factor}"]
        for metric, value in fine_ref["metrics"].items():
            other = run["metrics"].get(metric)
            if value is None or other is None:
                continue
            eps = (other - value) / value if abs(value) > 1e-30 else None
            dt_rows.append({"pair": f"dt x{1.0} -> x{factor}", "metric": metric,
                            "relative_difference_percent": 100.0 * eps if eps is not None else None})
    result["dt_refinement_table"] = dt_rows

    # 3. Seed-variant ensemble at the finest grid.
    for factor in (0.9, 1.1):
        tag = f"seed_{finest}_{factor:+.2f}".replace(".", "p").replace("+", "plus").replace("-", "minus")
        run = run_case(tag, coupled_config(finest, velocity_scale_factor=factor), steps,
                       use_cache=not args.no_cache)
        result["runs"][tag] = run
    ens_rows = []
    base = result["runs"][f"grid_{finest}"]
    for factor in (0.9, 1.1):
        tag = f"seed_{finest}_{factor:+.2f}".replace(".", "p").replace("+", "plus").replace("-", "minus")
        run = result["runs"][tag]
        for metric, value in base["metrics"].items():
            other = run["metrics"].get(metric)
            if value is None or other is None or abs(value) < 1e-30:
                continue
            ens_rows.append({"pair": f"seed x1.00 -> x{factor:.2f}", "metric": metric,
                             "relative_difference_percent": 100.0 * (other - value) / value})
    result["seed_ensemble_table"] = ens_rows

    # 4. Coriolis control.
    run = run_case(f"norot_{finest}", coupled_config(finest, rotation=False), steps,
                   use_cache=not args.no_cache)
    result["runs"][f"norot_{finest}"] = run
    cor_rows = []
    for metric, value in base["metrics"].items():
        other = run["metrics"].get(metric)
        if value is None or other is None or abs(value) < 1e-30:
            continue
        cor_rows.append({"pair": "Coriolis on -> off", "metric": metric,
                         "relative_difference_percent": 100.0 * (other - value) / value})
    result["coriolis_table"] = cor_rows

    result["limitations"] = [
        "short-horizon sensitivity differences, not a convergence proof",
        "GCI values assume formal order p = 2 and Fs = 1.25; monotonicity across the "
        "full ROADMAP ladder (48, 64, 96) is required before any convergence claim",
        "the coupled configuration is the R2 seed: results inherit its documented "
        "approximations (moisture operator splitting, upwind tracers, phi-seed choice)",
    ]

    out_path = DATA / "stage6_r4_sensitivity.json"
    out_path.write_text(json.dumps(result, indent=2, ensure_ascii=False, allow_nan=False), encoding="utf-8")
    print(json.dumps({"output": str(out_path),
                      "ladder": ladder,
                      "gci_rows": len(result.get("gci_table", [])),
                      "runs": list(result["runs"].keys())}, indent=2))
    return result


if __name__ == "__main__":
    main()
