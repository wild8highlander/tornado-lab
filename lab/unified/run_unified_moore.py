"""Stage 6 unified experiment driver.

Run from anywhere (paths are repository-relative):

    python lab/unified/run_unified_moore.py --grid 32 --steps 120

Produces, all committed under ``lab/data/``:

- ``stage6_unified_invariants.json``  cross-branch invariant table
  (ns / boussinesq / compressible / atmospheric_fv evaluated on the same
  physical invariants) plus the 12-vs-18 UTC sounding ensemble comparison;
- ``stage6_unified_moore.json``       the Moore coupled case: observed
  sounding background + planetary Coriolis at the SPC track latitude vs the
  isothermal non-rotating control, with full diagnostics histories;
- ``stage6_unified_moore_<case>_fields.npz``  final SI fields per case;
- ``stage6_unified_radar_pairs.json`` the model-radar comparability-pair
  protocol (all pairs comparable=false with explicit rationale).

Every number written here comes from the committed code paths; nothing is
hard-coded from a previous run.
"""
from __future__ import annotations

import argparse
import json
import math
import sys
import time
from pathlib import Path
from typing import Any, Dict, List

import numpy as np

_REPO = Path(__file__).resolve().parents[2]
_LAB = _REPO / "lab"
for _path in (str(_LAB), str(_LAB / "unified")):
    if _path not in sys.path:
        sys.path.insert(0, _path)

from core.atmospheric_fv import AtmosphericFiniteVolume, load_sounding_profile  # noqa: E402
from core.solver import TornadoSimulation  # noqa: E402
from core.boussinesq import BoussinesqTornadoSimulation  # noqa: E402
from core.compressible import CompressibleTornadoSimulation  # noqa: E402
from unified.sounding import SOUNDING_CSV, UTC_12, UTC_18, load_sounding  # noqa: E402
from unified.radar_reference import (  # noqa: E402
    comparability_pairs,
    load_radar_volume,
    model_vortex_reference,
    observed_tornado_couplets,
    observed_velocity_couplet,
    spc_track,
)

OMEGA_EARTH_RAD_S = 7.292115e-5  # IERS planetary rotation rate
MOORE_MEAN_LATITUDE_DEG = 35.3125  # midpoint of the SPC track start/end latitudes


def moore_coriolis_f_s1(latitude_deg: float = MOORE_MEAN_LATITUDE_DEG) -> float:
    """Planetary Coriolis parameter f = 2*Omega*sin(latitude) [s^-1]."""
    return 2.0 * OMEGA_EARTH_RAD_S * math.sin(math.radians(latitude_deg))


def _finite(value: float) -> float:
    value = float(value)
    if not math.isfinite(value):
        raise FloatingPointError("non-finite value in unified protocol")
    return value


def sounding_ensemble() -> Dict[str, Any]:
    """12 vs 18 UTC observed profiles: surface state and anomaly statistics."""
    profiles = {utc: load_sounding(utc) for utc in (UTC_12, UTC_18)}
    grid = np.linspace(0.0, 3000.0, 101)
    temps = {utc: np.interp(grid, p["height_agl_m"], p["temperature_k"]) for utc, p in profiles.items()}
    rms_diff = _finite(np.sqrt(np.mean((temps[UTC_12] - temps[UTC_18]) ** 2)))
    out: Dict[str, Any] = {"grid_range_m": [0.0, 3000.0], "profiles": {}}
    for utc, prof in profiles.items():
        meta = prof["meta"]
        out["profiles"][utc] = {
            "n_levels": meta["n_levels"],
            "height_max_m": meta["height_max_m"],
            "surface_pressure_pa": _finite(meta["surface_pressure_pa"]),
            "surface_temperature_k": _finite(meta["surface_temperature_k"]),
            "temperature_at_1000m_k": _finite(float(np.interp(1000.0, prof["height_agl_m"], prof["temperature_k"]))),
            "temperature_at_2000m_k": _finite(float(np.interp(2000.0, prof["height_agl_m"], prof["temperature_k"]))),
            "temperature_at_3000m_k": _finite(float(np.interp(3000.0, prof["height_agl_m"], prof["temperature_k"]))),
            "density_surface_kg_m3": _finite(meta["surface_pressure_pa"] / (287.05 * meta["surface_temperature_k"])),
        }
    out["temperature_rms_difference_0_3km_k"] = rms_diff
    out["note"] = "both profiles initialize the same solver as alternative reference states (R1 ensemble)"
    return out


def cross_branch_invariants(spectral_steps: int, atmospheric_steps: int) -> Dict[str, Any]:
    """Run all four physics branches and tabulate the common invariant set.

    The invariants are the Boussinesq diagnostics family transferred to SI
    units in atmospheric_fv.py (plan item В): kinetic energy, enstrophy,
    peak vorticity, viscous/SGS dissipation and divergence.  Branches are
    compared on their own terms (dimensionless vs SI); the table documents
    both so nothing is silently rescaled.
    """
    runs: List[Dict[str, Any]] = []

    for mode in ("control", "gyre"):
        sim = TornadoSimulation({"grid": 16, "mode": mode})
        for _ in range(int(spectral_steps)):  # step() caps at 30; the study wants the exact count
            sim.step_once()
        last = sim.history[-1]
        runs.append({
            "branch": f"ns_{mode}", "units": "dimensionless", "grid": "16^3",
            "time": _finite(last["time"]), "kinetic_energy": _finite(last["energy"]),
            "enstrophy": _finite(last["enstrophy"]), "vorticity_max": _finite(last["vorticity_max"]),
            "viscous_dissipation": _finite(last["dissipation"]), "sgs_dissipation": 0.0,
            "vortex_stretching_mean": None, "divergence_max": _finite(last["divergence_max"]),
        })

    sim = BoussinesqTornadoSimulation({"grid": 16, "steps": 0})
    sim.step(spectral_steps)
    last = sim.history[-1]
    runs.append({
        "branch": "boussinesq", "units": "dimensionless", "grid": "16^3",
        "time": _finite(last["time"]), "kinetic_energy": _finite(last["kinetic_energy"]),
        "enstrophy": _finite(last["enstrophy"]), "vorticity_max": _finite(last["vorticity_max"]),
        "viscous_dissipation": _finite(last["viscous_dissipation"]),
        "sgs_dissipation": _finite(last["sgs_kinetic_dissipation"]),
        "vortex_stretching_mean": _finite(last["vortex_stretching_mean"]),
        "divergence_max": _finite(last["divergence_max"]),
    })

    sim = CompressibleTornadoSimulation({"grid": 16, "steps": 0})
    sim.step(spectral_steps)
    last = sim.history[-1]
    runs.append({
        "branch": "compressible", "units": "dimensionless", "grid": "16^3",
        "time": _finite(last["time"]), "kinetic_energy": _finite(last["kinetic_energy"]),
        "enstrophy": _finite(last["enstrophy"]), "vorticity_max": _finite(last["vorticity_max"]),
        "viscous_dissipation": _finite(last["viscous_dissipation"]), "sgs_dissipation": 0.0,
        "vortex_stretching_mean": None, "divergence_max": _finite(last["divergence_rms"]),
    })

    sim = AtmosphericFiniteVolume({"nx": 24, "ny": 24, "nz": 24, "les_enabled": True})
    for _ in range(atmospheric_steps):
        sim.step_once()
    last = sim.history[-1]
    runs.append({
        "branch": "atmospheric_fv", "units": "SI", "grid": "24^3",
        "time": _finite(last["time_s"]), "kinetic_energy": _finite(last["kinetic_energy_density_j_m3"]),
        "enstrophy": _finite(last["enstrophy_s2"]), "vorticity_max": _finite(last["vorticity_max_s1"]),
        "viscous_dissipation": _finite(last["viscous_dissipation_w_m3"]),
        "sgs_dissipation": _finite(last["sgs_dissipation_w_m3"]),
        "vortex_stretching_mean": _finite(last["vortex_stretching_mean_s2"]),
        "divergence_max": _finite(last["divergence_rms_s1"]),
    })

    return {
        "study": "cross-branch invariant tabulation; branches keep their own nondimensionalization "
                 "(ns/boussinesq/compressible dimensionless, atmospheric_fv SI) - this table documents "
                 "the same invariant family across the unified core, not a rescaled comparison",
        "spectral_steps": int(spectral_steps),
        "atmospheric_steps": int(atmospheric_steps),
        "runs": runs,
    }


def run_moore_case(label: str, grid: int, steps: int, les: bool,
                   sounding: bool, rotation: bool) -> Dict[str, Any]:
    """One Moore coupled-case run; returns the protocol block (and the sim)."""
    config: Dict[str, Any] = {
        "nx": grid, "ny": grid, "nz": grid,
        "les_enabled": bool(les),
        "rotation": bool(rotation),
    }
    if sounding:
        config.update({"sounding_csv": str(SOUNDING_CSV), "sounding_utc": UTC_12})
    if rotation:
        config["coriolis_f_s1"] = moore_coriolis_f_s1()

    started = time.time()
    sim = AtmosphericFiniteVolume(config)
    dt_sum = 0.0
    for _ in range(int(steps)):
        record = sim.step_once()
        dt_sum += record["dt_s"]
    wall = time.time() - started

    final = sim.history[-1]
    def _final_value(value: Any) -> Any:
        # bool is a subclass of int: keep flags as booleans, coerce real numbers.
        if isinstance(value, bool) or not isinstance(value, (int, float)):
            return value
        return _finite(value)

    return {
        "case": label,
        "config": dict(sim.config),
        "wall_seconds": _finite(wall),
        "steps": int(steps),
        "mean_dt_s": _finite(dt_sum / max(int(steps), 1)),
        "final_time_s": _finite(sim.time),
        "final": {key: _final_value(value) for key, value in final.items()},
        "history": sim.history,
        "_sim": sim,
    }


def main(argv: List[str] | None = None) -> Dict[str, Any]:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--grid", type=int, default=32, choices=(16, 24, 32, 48))
    parser.add_argument("--steps", type=int, default=120)
    parser.add_argument("--spectral-steps", type=int, default=40)
    parser.add_argument("--atmospheric-steps", type=int, default=30)
    parser.add_argument("--no-les", action="store_true", help="DNS (no SGS) for the Moore cases")
    parser.add_argument("--no-radar", action="store_true", help="skip the radar pair protocol")
    parser.add_argument("--output-dir", type=Path, default=_LAB / "data")
    args = parser.parse_args(argv)

    out_dir = args.output_dir
    out_dir.mkdir(parents=True, exist_ok=True)
    les = not args.no_les
    f_coriolis = moore_coriolis_f_s1()

    # 1. Cross-branch invariants + sounding ensemble.
    invariants = cross_branch_invariants(args.spectral_steps, args.atmospheric_steps)
    invariants["sounding_ensemble"] = sounding_ensemble()
    invariants_path = out_dir / "stage6_unified_invariants.json"
    invariants_path.write_text(json.dumps(invariants, indent=2, ensure_ascii=False, allow_nan=False), encoding="utf-8")

    # 2. Moore coupled cases: sounding + rotation vs isothermal control.
    cases = [
        run_moore_case("moore_sounding_rotation", args.grid, args.steps, les, sounding=True, rotation=True),
        run_moore_case("isothermal_control", args.grid, args.steps, les, sounding=False, rotation=False),
    ]
    moore_block: Dict[str, Any] = {
        "study": "Stage-6 unified Moore case: observed OUN 12 UTC reference state with planetary "
                 "Coriolis at the SPC track latitude, against the isothermal non-rotating control. "
                 "Scheme-level coupled experiment; not a validation against the radar (see pair protocol).",
        "coriolis_f_s1": _finite(f_coriolis),
        "coriolis_latitude_deg": MOORE_MEAN_LATITUDE_DEG,
        "omega_earth_rad_s": OMEGA_EARTH_RAD_S,
        "cases": [],
    }
    field_paths: Dict[str, Path] = {}
    for case in cases:
        sim: AtmosphericFiniteVolume = case.pop("_sim")
        field_path = out_dir / f"stage6_unified_moore_{case['case']}_fields.npz"
        sim.export_fields(field_path)
        field_paths[case["case"]] = field_path
        moore_block["cases"].append(case)
    moore_path = out_dir / "stage6_unified_moore.json"
    moore_path.write_text(json.dumps(moore_block, indent=2, ensure_ascii=False, allow_nan=False), encoding="utf-8")

    # 3. Radar pair protocol (observed quantities vs the sounding+rotation case).
    pairs_path = None
    if not args.no_radar:
        radar = load_radar_volume()
        track = spc_track()
        anchored = observed_tornado_couplets(radar, track, sweep=1)
        global_extrema = observed_velocity_couplet(radar, sweep=1)
        model_ref = model_vortex_reference(field_paths["moore_sounding_rotation"])
        protocol = comparability_pairs(anchored, model_ref)
        protocol["observed_reference"] = {
            "tornado_couplets_track_anchored": anchored,
            "global_extrema_couplets": global_extrema,
            "spc_track": track,
        }
        protocol["model_reference_case"] = "moore_sounding_rotation"
        pairs_path = out_dir / "stage6_unified_radar_pairs.json"
        pairs_path.write_text(json.dumps(protocol, indent=2, ensure_ascii=False, allow_nan=False), encoding="utf-8")

    summary = {
        "invariants": str(invariants_path),
        "moore": str(moore_path),
        "radar_pairs": str(pairs_path) if pairs_path else None,
        "fields": {name: str(path) for name, path in field_paths.items()},
    }
    print(json.dumps(summary, indent=2, ensure_ascii=False))
    return summary


if __name__ == "__main__":
    main()
