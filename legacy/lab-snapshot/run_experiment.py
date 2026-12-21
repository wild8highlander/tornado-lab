#!/usr/bin/env python3
"""Reproducible command-line experiments for the Phi-Gyre Tornado Lab."""
from __future__ import annotations

import argparse
import json
from pathlib import Path

from solver import DEFAULT_CONFIG, TornadoSimulation


def run_one(config: dict, steps: int) -> TornadoSimulation:
    simulation = TornadoSimulation(config)
    simulation.step(steps)
    return simulation


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--grid", type=int, default=16, choices=(8, 16, 24, 32))
    parser.add_argument("--re", type=float, default=400.0)
    parser.add_argument("--steps", type=int, default=200)
    parser.add_argument("--dt", type=float, default=0.025)
    parser.add_argument("--mode", choices=("control", "gyre", "pulsed"), default="gyre")
    parser.add_argument("--initial-condition", choices=("phi", "taylor_green", "abc"), default="phi")
    parser.add_argument("--no-normalize-energy", action="store_true",
                        help="retain the analytical field amplitude instead of normalizing it")
    parser.add_argument("--no-rotation", action="store_true",
                        help="disable the optional Coriolis term")
    parser.add_argument("--theta-deg", type=float, default=3.5765013143)
    parser.add_argument("--gain", type=float, default=0.35)
    parser.add_argument("--kick-every", type=int, default=2)
    parser.add_argument("--compare", action="store_true", help="also run an uncontrolled baseline")
    parser.add_argument("--output", type=Path, default=Path("data/experiment.json"))
    args = parser.parse_args()

    config = dict(DEFAULT_CONFIG)
    config.update({
        "grid": args.grid, "re": args.re, "dt": args.dt, "mode": args.mode,
        "initial_condition": args.initial_condition,
        "normalize_energy": not args.no_normalize_energy,
        "rotation": not args.no_rotation,
        "theta_deg": args.theta_deg, "gain": args.gain, "kick_every": args.kick_every,
    })
    if args.initial_condition != "phi" and (args.mode != "control" or not args.no_rotation):
        parser.error("analytical validation requires --mode control --no-rotation")
    simulation = run_one(config, args.steps)
    payload = simulation.export_dict()
    if args.compare:
        baseline_config = dict(config)
        baseline_config["mode"] = "control"
        baseline = run_one(baseline_config, args.steps)
        payload["baseline"] = baseline.export_dict()
        payload["comparison"] = {
            "energy_delta": simulation.history[-1]["energy"] - baseline.history[-1]["energy"],
            "enstrophy_delta": simulation.history[-1]["enstrophy"] - baseline.history[-1]["enstrophy"],
            "vorticity_max_delta": simulation.history[-1]["vorticity_max"] - baseline.history[-1]["vorticity_max"],
            "bkm_integral_delta": simulation.history[-1]["bkm_integral"] - baseline.history[-1]["bkm_integral"],
        }
        # Keep the baseline CSV next to the requested JSON as a companion file.
        csv_path = args.output.with_name(args.output.stem + "_baseline.csv")
        csv_path.parent.mkdir(parents=True, exist_ok=True)
        csv_path.write_text(baseline.history_csv(), encoding="utf-8")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(payload, ensure_ascii=False, indent=2, allow_nan=False), encoding="utf-8")
    csv_path = args.output.with_suffix(".csv")
    csv_path.write_text(simulation.history_csv(), encoding="utf-8")
    print(json.dumps({
        "output": str(args.output), "csv": str(csv_path),
        "final": simulation.history[-1],
        "comparison": payload.get("comparison"),
    }, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
