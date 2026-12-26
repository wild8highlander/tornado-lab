#!/usr/bin/env python3
"""Export a small dry finite-volume reference for the browser solver port.

The browser module `app/src/physics/atmosphericFv.ts` ports the dry five-component
core of `lab/atmospheric_fv.py` (Rusanov shear-aware face flux, molecular
viscosity + Fourier conduction, gravity with the discrete hydrostatic
correction, Coriolis and RK2) for a small closed box.

This script builds a deterministic analytic perturbed state on the original
Python solver, advances two RK2 steps and writes diagnostics plus sampled
conservative values to `app/src/physics/atmospheric_fv.reference.ts`.  The
TypeScript self-test compares the browser implementation with this reference.
The state is an analytic validation perturbation.

Run from the repository root:
    python3 lab/tornado_master_equation_lab/atmospheric_fv_reference/atmospheric_fv_reference.py
"""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path
from typing import Any, Dict, List

import numpy as np

REPO = Path(__file__).resolve().parents[3]  # repository root
LAB = REPO / "lab"
TASKS_FV = REPO / "tasks" / "atmospheric_fv"
for _p in (str(LAB), str(TASKS_FV)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from atmospheric_fv import AtmosphericFiniteVolume  # noqa: E402

OUT_TS = REPO / "app" / "src" / "physics" / "atmospheric_fv.reference.ts"
OUT_JSON = Path(__file__).resolve().parent / "results" / "atmospheric_fv_reference.json"

FV_CONFIG: Dict[str, Any] = {
    "nx": 8, "ny": 8, "nz": 8,
    "lx_m": 6000.0, "ly_m": 6000.0, "lz_m": 3000.0,
    "p_surface_pa": 101325.0, "temperature_k": 288.15,
    "gas_constant_j_kg_k": 287.05, "gamma": 1.4,
    "gravity_m_s2": 9.80665,
    "dynamic_viscosity_pa_s": 1.81e-5,
    "prandtl": 0.71,
    "les_enabled": False,
    "smagorinsky_cs": 0.12,
    "turbulent_prandtl": 0.7,
    "rotation": True,
    "coriolis_f_s1": 8.43e-5,
    "rossby": 1.0,
    "periodic_horizontal": True,
    "top_boundary": "moving_wall",
    "top_wall_velocity_ms": 0.0,
    "characteristic_boundaries": False,
    "cfl_target": 0.30,
    "sounding_csv": "",
}

U_PERTURB_MS = 5.0
P_PERTURB_PA = 100.0
STEPS = 2
SAMPLES = [0, 1, 7, 9, 27, 63, 64, 100, 255, 511]


def analytic_state(sim: AtmosphericFiniteVolume) -> np.ndarray:
    c = sim.config
    x, y, z = sim.X, sim.Y, sim.Z
    tp = 2.0 * math.pi
    cosz = np.cos(math.pi * z / c["lz_m"])
    u = np.zeros((3,) + x.shape)
    u[0] = U_PERTURB_MS * np.sin(tp * x / c["lx_m"]) * np.cos(tp * y / c["ly_m"]) * cosz
    u[1] = -U_PERTURB_MS * np.cos(tp * x / c["lx_m"]) * np.sin(tp * y / c["ly_m"]) * cosz
    u[2] = (
        0.5 * U_PERTURB_MS
        * np.sin(math.pi * z / c["lz_m"])
        * np.sin(tp * x / c["lx_m"])
        * np.sin(tp * y / c["ly_m"])
    )
    rho = np.array(sim.rho_bg3, copy=True)
    p = np.array(sim.p_bg3, copy=True) + (
        P_PERTURB_PA
        * np.cos(tp * x / c["lx_m"])
        * np.cos(tp * y / c["ly_m"])
        * np.sin(math.pi * z / c["lz_m"])
    )
    return sim._conservative(rho, u, p)


DIAG_KEYS = [
    "mass_kg",
    "mass_mean_density_kg_m3",
    "rho_min_kg_m3",
    "rho_max_kg_m3",
    "pressure_min_pa",
    "pressure_max_pa",
    "temperature_min_k",
    "temperature_max_k",
    "speed_max_ms",
    "vorticity_max_s1",
    "enstrophy_s2",
    "vertical_vorticity_rms_s1",
    "vortex_stretching_mean_s2",
    "viscous_dissipation_w_m3",
    "sgs_dissipation_w_m3",
    "eddy_viscosity_max_pa_s",
    "temperature_anomaly_rms_k",
    "divergence_rms_s1",
    "kinetic_energy_density_j_m3",
    "total_energy_density_j_m3",
]


def diag_subset(d: Dict[str, Any]) -> Dict[str, float]:
    return {k: float(d[k]) for k in DIAG_KEYS}


def q_samples(q: np.ndarray) -> List[List[float]]:
    flat = q.reshape(5, -1)
    return [[float(flat[c, i]) for c in range(5)] for i in SAMPLES]


def build_payload() -> Dict[str, Any]:
    sim = AtmosphericFiniteVolume(dict(FV_CONFIG))
    sim.q = analytic_state(sim)
    sim.time = 0.0
    sim.history = [sim.diagnostics()]
    dt = float(sim.stable_dt())
    initial_diag = diag_subset(sim.diagnostics())
    initial_q = q_samples(sim.q)
    steps: List[Dict[str, Any]] = []
    for _ in range(STEPS):
        d = sim.step_once(dt)
        steps.append(
            {
                "time_s": float(sim.time),
                "dt_s": dt,
                "cfl": float(sim.cfl_number(dt)),
                "diagnostics": diag_subset(d),
            }
        )
    return {
        "generated_by": "lab/tornado_master_equation_lab/atmospheric_fv_reference/atmospheric_fv_reference.py",
        "sources": ["lab/atmospheric_fv.py"],
        "scope": (
            "dry five-component finite-volume core on an 8^3 closed box "
            "(periodic horizontal, moving-wall top, isothermal hydrostatic background, "
            "coriolis_f_s1=8.43e-5, LES off); analytic perturbation"
        ),
        "config": dict(FV_CONFIG),
        "perturbation": {"u_ms": U_PERTURB_MS, "p_pa": P_PERTURB_PA},
        "steps": STEPS,
        "dt_s": dt,
        "initial": {"diagnostics": initial_diag, "q_samples": initial_q},
        "history": steps,
        "final_q_samples": q_samples(sim.q),
        "sample_indices": SAMPLES,
    }


def write_ts(payload: Dict[str, Any], path: Path = OUT_TS) -> None:
    header = (
        "// AUTO-GENERATED by lab/tornado_master_equation_lab/atmospheric_fv_reference/"
        "atmospheric_fv_reference.py\n"
        "// Do not edit by hand. Regenerate with:\n"
        "//   python3 lab/tornado_master_equation_lab/atmospheric_fv_reference/atmospheric_fv_reference.py\n"
        "// Values are produced by the original Python lab/atmospheric_fv.py and are\n"
        "// compared with the browser port in atmosphericFv.selftest.ts.\n"
    )
    body = json.dumps(payload, indent=2, ensure_ascii=False)
    path.write_text(
        f"{header}export const ATMOSPHERIC_FV_REFERENCE = {body} as const;\n",
        encoding="utf-8",
    )


def main() -> None:
    payload = build_payload()
    write_ts(payload)
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(payload, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"wrote {OUT_TS}")
    print(f"wrote {OUT_JSON}")
    print("initial diagnostics:", json.dumps(payload["initial"]["diagnostics"], indent=1))
    print("final diagnostics:", json.dumps(payload["history"][-1]["diagnostics"], indent=1))
    print("dt_s:", payload["dt_s"])


if __name__ == "__main__":
    main()
