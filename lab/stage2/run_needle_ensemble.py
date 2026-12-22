"""Generate reproducible Stage-8 mixed-needle experiments and JSON results."""
from __future__ import annotations
import argparse
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve()
REPO = HERE.parents[2]
if str(HERE.parent) not in sys.path:
    sys.path.insert(0, str(HERE.parent))
from stage2.needle_model import NeedleConfig, run_scenario


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, default=REPO / "lab" / "stage2" / "data" / "stage8_needle_ensemble.json")
    parser.add_argument("--count", type=int, default=6)
    args = parser.parse_args()
    cfg = NeedleConfig(axial_count_per_class=args.count)
    scenarios = [
        ("balanced", {"filament": 1.0, "subvortex": 1.0, "kelvin": 1.0}),
        ("filament_dominant", {"filament": 1.8, "subvortex": 0.8, "kelvin": 0.7}),
        ("subvortex_dominant", {"filament": 0.8, "subvortex": 1.8, "kelvin": 0.7}),
        ("wave_dominant", {"filament": 0.8, "subvortex": 0.7, "kelvin": 1.8}),
    ]
    payload = {
        "stage": 8,
        "title": "Mixed vortex-needle ensemble",
        "config": {
            "box_length": cfg.box_length,
            "transverse_diameter": cfg.transverse_diameter,
            "needle_length": cfg.needle_length,
            "core_radius": cfg.core_radius,
            "viscosity": cfg.viscosity,
            "axial_count_per_class": cfg.axial_count_per_class,
            "points_per_loop": cfg.points_per_loop,
            "kelvin_points": cfg.kelvin_points,
        },
        "scenarios": [run_scenario(n, m, cfg) for n, m in scenarios],
        "interpretation": "All scenarios contain all three classes; mix changes relative circulation only.",
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(payload, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(f"wrote {args.output}")


if __name__ == "__main__":
    main()
