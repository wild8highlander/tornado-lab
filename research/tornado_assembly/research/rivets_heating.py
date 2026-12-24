#!/usr/bin/env python3
"""Block 5 — rivets: headwind stagnation, friction heating and strengthening.

Physical picture
----------------
* The "rivets" are the discrete fastener / roughness sites on the trunk
  (30 stations x n_theta = 4 = 120 sites on the golden-step collar).
* Incoming headwind meets the rotating wall with relative speed
  ``U_rel = U_head + V_max`` (opposing wind cases).  At a rivet the flow
  stagnates: ``delta p_stag = 0.5 rho U_rel^2``.
* Viscous friction in the boundary layer converts kinetic energy into heat;
  with recovery factor ``r = Pr^(1/3)`` the temperature rise is
  ``delta T = r U_rel^2 / (2 c_p)``.  Heated air is buoyant:
  ``a_b = g delta T / T_ref``; over the trunk height this adds a buoyant
  updraft ``delta w = sqrt(2 a_b H)`` that stretches and strengthens the
  vortex.  The heat flux is ``q'' = 0.5 rho C_f U_rel^3`` with a declared
  turbulent skin-friction coefficient.
* Committed headwind scales: surface storm-relative wind (~10.36 m/s),
  0-6 km bulk shear from the 12Z / 18Z soundings (~25.9 / 26.5 m/s) and the
  KTLX folded radial peak (26.0 m/s).  These enter only this comparison
  block; the structural geometry above is not tuned to them.

Run: ``python3 research/tornado_assembly/research/rivets_heating.py``
"""
from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import (  # noqa: E402
    CP_AIR,
    DATA_DIR,
    G,
    H_TRUNK,
    N_STATIONS,
    N_THETA,
    PRANDTL,
    R_CORE,
    RHO_REF,
    SURFACE_STORM_RELATIVE_WIND_MS,
    T_REF,
    V_MAX,
    ensure_dirs,
    write_json,
)

C_F_TURBULENT = 0.005  # declared turbulent skin-friction coefficient
RECOVERY_FACTOR = PRANDTL ** (1.0 / 3.0)  # laminar recovery ~ Pr^(1/3)
CAPE_18Z_J_KG = 3316.2  # committed Norman 18Z most-unstable CAPE
CAPE_12Z_J_KG = 4434.8  # committed Norman 12Z most-unstable CAPE
BULK_SHEAR_18Z_MS = 26.493589533541854
BULK_SHEAR_12Z_MS = 25.926435605254927
RADAR_RADIAL_PEAK_MS = 26.0
# headwind scales from committed empirical data
HEADWIND_CASES = {
    "surface_storm_relative_12z": SURFACE_STORM_RELATIVE_WIND_MS,
    "sounding_bulk_shear_12z": BULK_SHEAR_12Z_MS,
    "sounding_bulk_shear_18z": BULK_SHEAR_18Z_MS,
    "radar_folded_radial_peak": RADAR_RADIAL_PEAK_MS,
}


def rivet_case(u_head: float, mode: str = "opposing") -> dict:
    """Headwind -> stagnation pressure, friction heating, buoyant updraft."""
    if mode == "opposing":
        u_rel = abs(u_head) + V_MAX
    elif mode == "cross":
        u_rel = math.hypot(u_head, V_MAX)
    else:
        raise ValueError("mode must be opposing or cross")
    p_dyn_vortex = 0.5 * RHO_REF * V_MAX ** 2
    dp_stag = 0.5 * RHO_REF * u_rel ** 2
    dT = RECOVERY_FACTOR * u_rel ** 2 / (2.0 * CP_AIR)
    a_b = G * dT / T_REF
    dw_H = math.sqrt(2.0 * a_b * H_TRUNK)
    dw_3km = math.sqrt(2.0 * a_b * 3000.0)
    q_flux = 0.5 * RHO_REF * C_F_TURBULENT * u_rel ** 3
    area_trunk = 2.0 * math.pi * R_CORE * H_TRUNK
    p_total = q_flux * area_trunk
    n_rivets = N_STATIONS * N_THETA
    return {
        "u_head_ms": float(u_head),
        "mode": mode,
        "u_relative_ms": u_rel,
        "stagnation_pressure_pa": dp_stag,
        "vortex_dynamic_pressure_pa": p_dyn_vortex,
        "stagnation_to_vortex_pressure_ratio": dp_stag / p_dyn_vortex,
        "recovery_factor": RECOVERY_FACTOR,
        "temperature_rise_k": dT,
        "buoyancy_accel_m_s2": a_b,
        "buoyant_updraft_over_trunk_ms": dw_H,
        "buoyant_updraft_over_3km_ms": dw_3km,
        "friction_heat_flux_w_m2": q_flux,
        "trunk_area_m2": area_trunk,
        "total_friction_power_mw": p_total / 1.0e6,
        "n_rivets": n_rivets,
        "power_per_rivet_w": p_total / n_rivets,
        "dT_over_CAPE_cp_18z": dT / (CAPE_18Z_J_KG / CP_AIR),
    }


def build_report() -> dict:
    ensure_dirs()
    cases = {name: rivet_case(u) for name, u in HEADWIND_CASES.items()}
    # extended sweep for the plot
    u_grid = np.linspace(0.0, 60.0, 121)
    rows = [rivet_case(float(u)) for u in u_grid]

    report = {
        "block": "rivets_heating",
        "title": "Rivets: incoming headwind friction heating strengthens the vortex",
        "status": "exact stagnation / recovery algebra; boundary-layer closures declared",
        "constants": {
            "V_max_ms": V_MAX,
            "recovery_factor": RECOVERY_FACTOR,
            "recovery_formula": "r = Pr^(1/3)",
            "cp_air_j_kg_k": CP_AIR,
            "T_ref_k": T_REF,
            "C_f_turbulent": C_F_TURBULENT,
            "n_rivets": N_STATIONS * N_THETA,
            "rivet_placement": "30 golden-step stations x 4 azimuthal arms",
        },
        "committed_headwind_cases": cases,
        "relative_closure": "U_rel = U_head + V_max for opposing headwind; cross mode reported separately",
        "cape_context": {
            "CAPE_12z_J_kg": CAPE_12Z_J_KG,
            "CAPE_18z_J_kg": CAPE_18Z_J_KG,
            "CAPE_over_cp_12z_k": CAPE_12Z_J_KG / CP_AIR,
            "CAPE_over_cp_18z_k": CAPE_18Z_J_KG / CP_AIR,
            "note": "CAPE/cp is a parcel temperature scale, not a friction-heating measurement",
        },
        "sweep": rows,
        "model_notes": [
            "Stagnation pressure and recovery temperature are standard compressible-flow algebra for a relative wind.",
            "The boundary-layer skin friction and the conversion of buoyant updraft into vortex strengthening are reduced-order closures.",
            "Headwind values come from the committed empirical sample; they are not used to tune the structural model.",
        ],
    }
    write_json(DATA_DIR / "rivets_heating.json", report)
    for name, c in cases.items():
        print(f"rivets_heating: {name:28s} U_h={c['u_head_ms']:.2f} -> U_rel={c['u_relative_ms']:.2f} m/s, "
              f"dT={c['temperature_rise_k']:.3f} K, dp_stag={c['stagnation_pressure_pa']:.0f} Pa, "
              f"dw_H={c['buoyant_updraft_over_trunk_ms']:.2f} m/s")
    return report


if __name__ == "__main__":
    build_report()
