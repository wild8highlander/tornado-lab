#!/usr/bin/env python3
"""Reproducible grid/time-step sensitivity studies for the Boussinesq extension."""
import csv
import json
from pathlib import Path

from core.boussinesq import run_grid_convergence, run_timestep_convergence


def main():
    out = Path("data")
    out.mkdir(exist_ok=True)
    base = {"grid": 16, "re": 400.0, "prandtl": 0.71, "n2": 0.25,
            "dt": 0.001, "radial_inflow": 0.04, "updraft": 0.12,
            "seed": 424242, "circulation_scale": 0.035, "tornado_seed": 1.0}
    spatial = run_grid_convergence(base, grids=(8, 16, 24, 32), steps=20)
    temporal = run_timestep_convergence(base, dts=(0.002, 0.001, 0.0005), steps=20)
    payload = {"source": "parameters and initial fields defined in this archive; no external observations",
               "spatial_sensitivity": spatial, "timestep_sensitivity": temporal}
    (out / "boussinesq_sensitivity.json").write_text(
        json.dumps(payload, indent=2, ensure_ascii=False, allow_nan=False), encoding="utf-8")
    for name, study in (("boussinesq_grid_sensitivity.csv", spatial),
                        ("boussinesq_dt_sensitivity.csv", temporal)):
        rows = study["results"]
        with (out / name).open("w", newline="", encoding="utf-8") as f:
            writer = csv.DictWriter(f, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)
    print(json.dumps({"spatial": spatial["results"], "temporal": temporal["results"]},
                     indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
