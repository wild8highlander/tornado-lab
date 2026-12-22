"""Stage-6 R2+R3 driver: moving-frame seed, short coupled run, forward operator,
comparability flips, and the committed protocols.

Run from anywhere (paths are repository-relative):

    python lab/unified/run_stage6_r2_r3.py --grid 24 --steps 24

Produces, all committed:

- ``lab/data/stage6_r2_seed.json``            the R2 protocol: track timing,
  time alignment, frame velocity, radar-bounded seed scale, storm-relative
  wind profile, seed configuration, acceptance criterion;
- ``lab/data/stage6_r2_moore_moist_fields.npz``  final SI fields of the
  coupled case (sounding + Coriolis + moisture + storm-relative wind);
- ``empirical/data/curated/stage6_r3_comparison.json``  the R3 per-pair
  protocol with the forward-operator values and the comparable flags;
- ``empirical/data/curated/comparison_manifest.json``  gains the
  ``stage6_coupled_pairs`` block (regeneration via
  ``empirical/scripts/compare_model.py`` preserves it).

Every number comes from the committed code paths and committed data files;
nothing is hard-coded from a previous run.
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path
from typing import Any, Dict

import numpy as np

_REPO = Path(__file__).resolve().parents[2]
_LAB = _REPO / "lab"
for _path in (str(_LAB), str(_LAB / "unified")):
    if _path not in sys.path:
        sys.path.insert(0, _path)

from unified.moisture import MoistAtmosphericFiniteVolume  # noqa: E402
from unified.moving_frame import (  # noqa: E402
    build_seed_config,
    frame_velocity_vector,
    load_committed_couplets,
    load_track_timing,
    radar_bound_velocity_scale,
    seed_protocol,
    storm_relative_wind_profile,
    time_alignment,
)
from unified.forward_operator import comparability_pairs_v2, forward_operate_fields, observed_common_grid  # noqa: E402
from unified.radar_reference import load_radar_volume, spc_track  # noqa: E402
from unified.run_unified_moore import moore_coriolis_f_s1  # noqa: E402  (committed R1 helper)

SOUNDING_CSV = _REPO / "empirical" / "data" / "curated" / "moore_soundings.csv"
UTC_12 = "2013-05-20T12:00:00Z"


def _finite(value: Any) -> Any:
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        return value
    value = float(value)
    if not np.isfinite(value):
        return None
    return value


def _clean(node: Any) -> Any:
    """Recursively replace non-finite floats with None so JSON stays strict."""
    if isinstance(node, dict):
        return {k: _clean(v) for k, v in node.items()}
    if isinstance(node, (list, tuple)):
        return [_clean(v) for v in node]
    return _finite(node)


def main(argv: list[str] | None = None) -> Dict[str, Any]:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--grid", type=int, default=24)
    parser.add_argument("--steps", type=int, default=24)
    parser.add_argument("--no-les", action="store_true")
    parser.add_argument("--output-dir", type=Path, default=_LAB / "data")
    args = parser.parse_args(argv)

    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    # ---- observational inputs (committed files only) ----------------------
    timing = load_track_timing()
    pairs_json = load_committed_couplets()
    couplet = pairs_json["observed_reference"]["tornado_couplets_track_anchored"]
    radar = load_radar_volume()
    track = spc_track()
    alignment = time_alignment(timing, radar)
    frame = frame_velocity_vector(timing)
    bound = radar_bound_velocity_scale(couplet)
    coriolis_f = moore_coriolis_f_s1()

    z_grid = np.linspace(0.0, 3000.0, 61)
    wind_profile = storm_relative_wind_profile(SOUNDING_CSV, UTC_12, frame, z_grid)
    config = build_seed_config(timing, alignment, frame, couplet, bound,
                               SOUNDING_CSV, UTC_12, coriolis_f,
                               grid=args.grid, les=not args.no_les)

    # ---- R2 protocol -------------------------------------------------------
    r2 = seed_protocol(timing, alignment, frame, couplet, bound, wind_profile, config)
    r2_path = out_dir / "stage6_r2_seed.json"
    r2_path.write_text(json.dumps(_clean(r2), indent=2, ensure_ascii=False, allow_nan=False), encoding="utf-8")

    # ---- coupled run (moisture + storm-relative wind + rotation) -----------
    started = time.time()
    sim = MoistAtmosphericFiniteVolume(config)
    for _ in range(int(args.steps)):
        sim.step_once()
    wall = time.time() - started
    fields_path = out_dir / "stage6_r2_moore_moist_fields.npz"
    sim.export_fields(fields_path)

    r2["run"] = {
        "steps": int(args.steps),
        "grid": args.grid,
        "wall_seconds": _finite(wall),
        "final_time_s": _finite(sim.time),
        "final_diagnostics": _clean(sim.history[-1]),
        "fields_npz": str(fields_path),
    }

    r2_path.write_text(json.dumps(_clean(r2), indent=2, ensure_ascii=False, allow_nan=False), encoding="utf-8")

    # ---- R3 forward operator + comparability flips -------------------------
    with np.load(fields_path, allow_pickle=False) as data:
        fields = {key: data[key] for key in data.files}
    model_forward = forward_operate_fields(fields, radar, sweep=1, track=track,
                                           origin_deg=r2["frame_origin_deg"],
                                           bearing_deg=frame["bearing_deg"],
                                           sounding_csv=SOUNDING_CSV)
    observed_grid = observed_common_grid(radar, sweep=1)
    dx = float(fields["x"][1] - fields["x"][0])
    protocol = comparability_pairs_v2(couplet, observed_grid, model_forward, model_dx_m=dx)
    protocol["observed_reference"] = {
        "tornado_couplets_track_anchored": _clean(couplet),
        "spc_track": _clean(track),
        "common_grid_operators": observed_grid["fields"] is not None,
    }
    protocol["model_reference_case"] = "stage6_r2_moore_moist"
    protocol["model_fields"] = str(fields_path)
    protocol["run"] = r2["run"]

    r3_path = _REPO / "empirical" / "data" / "curated" / "stage6_r3_comparison.json"
    r3_path.write_text(json.dumps(_clean(protocol), indent=2, ensure_ascii=False, allow_nan=False), encoding="utf-8")

    # Keep the descriptive manifest intact and attach the coupled-pair block.
    manifest_path = _REPO / "empirical" / "data" / "curated" / "comparison_manifest.json"
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    manifest["stage6_coupled_pairs"] = {
        "status": "comparability earned per pair through the R3 forward operator",
        "protocol_reference": "empirical/data/curated/stage6_r3_comparison.json",
        "pairs": protocol["pairs"],
    }
    manifest_path.write_text(json.dumps(manifest, indent=2, ensure_ascii=False, allow_nan=False), encoding="utf-8")

    summary = {
        "r2_seed_protocol": str(r2_path),
        "r3_comparison_protocol": str(r3_path),
        "manifest": str(manifest_path),
        "fields": str(fields_path),
        "flipped_pairs": [p["pair_id"] for p in protocol["pairs"] if p["comparable"]],
        "steps": int(args.steps),
        "wall_seconds": _finite(wall),
    }
    print(json.dumps(summary, indent=2, ensure_ascii=False))
    return summary


if __name__ == "__main__":
    main()
