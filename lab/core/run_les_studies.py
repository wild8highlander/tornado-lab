#!/usr/bin/env python3
"""Reproduce LES on/off and LES grid/time-step sensitivity experiments."""
import csv
import json
from pathlib import Path

from core.boussinesq import BoussinesqTornadoSimulation, run_grid_convergence, run_timestep_convergence


def main():
    out = Path("data")
    out.mkdir(exist_ok=True)
    base = {
        "grid": 16, "re": 400.0, "prandtl": 0.71, "n2": 0.25,
        "dt": 0.0005, "steps": 40, "radial_inflow": 0.04,
        "updraft": 0.12, "seed": 424242, "circulation_scale": 0.035,
        "tornado_seed": 1.0, "smagorinsky_cs": 0.16,
        "turbulent_prandtl": 0.7,
    }
    comparison = {}
    for enabled in (False, True):
        cfg = {**base, "les_enabled": enabled}
        sim = BoussinesqTornadoSimulation(cfg)
        sim.step(base["steps"])
        comparison["les_on" if enabled else "les_off"] = {
            "config": cfg, "initial": sim.history[0], "final": sim.history[-1]
        }
    les_base = {**base, "les_enabled": True}
    spatial = run_grid_convergence(les_base, grids=(8, 16, 24, 32), steps=20)
    temporal = run_timestep_convergence(les_base, dts=(0.001, 0.0005, 0.00025), steps=20)
    payload = {
        "provenance": "All parameters and initial fields are defined by this archive; no external observations or empirical calibration.",
        "model": "dimensionless periodic Boussinesq with constant-Cs Smagorinsky LES closure",
        "les_on_off_comparison": comparison,
        "les_spatial_sensitivity": spatial,
        "les_timestep_sensitivity": temporal,
        "interpretation": [
            "The SGS momentum term has non-positive resolved kinetic-energy production in the tested periodic run.",
            "The time-step comparison is close for the selected short-time metrics.",
            "The spatial comparison remains resolution-sensitive, especially for enstrophy and maximum vorticity; spatial convergence is not established.",
            "This remains a dimensionless idealized model, not an empirically calibrated atmospheric tornado simulation."
        ]
    }
    (out / "les_studies.json").write_text(json.dumps(payload, indent=2, ensure_ascii=False, allow_nan=False), encoding="utf-8")
    for name, study in (("les_grid_sensitivity.csv", spatial), ("les_dt_sensitivity.csv", temporal)):
        rows = study["results"]
        with (out / name).open("w", newline="", encoding="utf-8") as f:
            writer = csv.DictWriter(f, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)
    print(json.dumps({"les_on_off": comparison, "spatial": spatial["results"], "temporal": temporal["results"]}, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
