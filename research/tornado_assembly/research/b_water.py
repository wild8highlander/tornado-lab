#!/usr/bin/env python3
"""Block 3 — b-correction, water concentration and redirection.

Physical picture
----------------
* ``b = 1 / (4*pi + 2*sqrt(3))`` is the exact correction constant from the
  companion ``navier-stokes-b`` line of work (see
  ``research/analytical_study/B_CORRECTION_THEORY.md``).
* Re-winding the same steel into a 3-start helical screw with
  ``sin(beta) = 3 / n_theta`` gives the baseline screw.  The b-correction
  shifts the helix angle: additive node ``sin(beta) - b`` locks the screw to
  the k = 3 Kelvin resonance (n_res = 3.01); multiplicative node
  ``sin(beta)*(1 - b)`` reaches maximum chirality chi -> 0.5.
* The screw tensor has the exact trace invariant ``eta_lat + eta_heave = 2``.
  We use the vertical (heave) fraction ``f_z = eta_heave / 2`` as the
  fraction of captured water flux that the helix redirects upward along the
  trunk; the remaining lateral fraction is the trunk-loading share.  The
  b-correction increases f_z and concentrates the flux into the resonant
  k = 3 helical band, reducing the water load that weighs down the trunk.

Run: ``python3 research/tornado_assembly/research/b_water.py``
"""
from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import (  # noqa: E402
    B_CONST,
    DATA_DIR,
    H_TRUNK,
    N_THETA,
    PI_L,
    R_CORE,
    R_FUNNEL,
    RHO_REF,
    U_IN_DESIGN,
    ensure_dirs,
    meridional_velocity,
    write_json,
)

STARTS = 3
RM_RATIO = 1.0 + PI_L / 2.0
SIN_BETA_0 = STARTS / N_THETA  # 0.75
# Declared condensate mixing ratio (kg water / kg air).  The sounding vapour
# mixing ratio is ~17.9 g/kg; only a small fraction is condensed hydrometeor.
Q_COND = 1.0e-3
Q_VAPOUR_CONTEXT = 17.92e-3


def screw_metrics(sin_b: float) -> dict:
    sin_b = max(1e-12, min(1.0, float(sin_b)))
    cos2 = max(0.0, 1.0 - sin_b * sin_b)
    cos_b = math.sqrt(cos2)
    beta = math.asin(sin_b)
    chi = sin_b * cos_b
    eta_lat = 2.0 - cos2  # 1 + sin^2 beta
    eta_heave = cos2
    n_turns = 0.0 if sin_b >= 1.0 else (cos_b / sin_b) / (2.0 * RM_RATIO)
    n_res = 2.0 * STARTS * n_turns
    pitch = None if n_turns <= 0 else H_TRUNK / n_turns
    steel_length = None if sin_b <= 0 else STARTS * H_TRUNK / sin_b
    return {
        "sin_beta": sin_b,
        "beta_deg": math.degrees(beta),
        "chi": chi,
        "chi_over_max": chi / 0.5,
        "gamma_xx_lateral": 1.0 - 0.5 * cos2,
        "eta_lat": eta_lat,
        "eta_heave": eta_heave,
        "trace_invariant": eta_lat + eta_heave,
        "n_turns": n_turns,
        "n_res_kelvin": n_res,
        "pitch_m": pitch,
        "pitch_over_D": None if pitch is None else pitch / (2.0 * R_CORE),
        "steel_length_total_m": steel_length,
        "mid_radius_m": R_CORE * RM_RATIO,
    }


def captured_water_flux(q_cond: float = Q_COND) -> dict:
    """Integrate air and condensate mass flux through the funnel mouth."""
    z = np.linspace(0.0, 0.999 * H_TRUNK, 4000)
    r = np.full_like(z, R_FUNNEL)
    u_r, u_z = meridional_velocity(r, z, u_in_ground=U_IN_DESIGN)
    inward = np.maximum(-u_r, 0.0)
    trap = getattr(np, "trapezoid", None) or getattr(np, "trapz")
    transport = float(trap(inward, z))  # int |u_r| dz, m^2/s
    side_area = 2.0 * math.pi * R_FUNNEL * H_TRUNK
    air_flux = RHO_REF * transport * 2.0 * math.pi * R_FUNNEL  # kg/s
    water_flux = air_flux * q_cond
    # also integrate the vertical updraft flux at the top for a mass check
    r_grid = np.linspace(0.0, R_FUNNEL, 2000)
    _ur, uz_top = meridional_velocity(r_grid, H_TRUNK, u_in_ground=U_IN_DESIGN)
    up_flux = RHO_REF * float(trap(2.0 * math.pi * r_grid * np.maximum(uz_top, 0.0), r_grid))
    return {
        "q_cond_kg_kg": q_cond,
        "q_vapour_context_kg_kg": Q_VAPOUR_CONTEXT,
        "mean_inward_speed_mouth_ms": transport / H_TRUNK,
        "funnel_mouth_side_area_m2": side_area,
        "air_mass_flux_kg_s": air_flux,
        "water_mass_flux_kg_s": water_flux,
        "top_updraft_air_flux_kg_s": up_flux,
        "flux_closure_ratio_top_to_side": up_flux / air_flux if air_flux else None,
        "note": "water flux uses a declared condensate mixing ratio; the vapour mixing ratio is context only",
    }


def build_report() -> dict:
    ensure_dirs()
    baseline = screw_metrics(SIN_BETA_0)
    sb_add = SIN_BETA_0 - B_CONST
    sb_mult = SIN_BETA_0 * (1.0 - B_CONST)
    b_add = screw_metrics(sb_add)
    b_mult = screw_metrics(sb_mult)
    exact_45 = screw_metrics(1.0 / math.sqrt(2.0))
    # exact targets from B_CORRECTION_THEORY
    b_for_45_mult = 1.0 - (1.0 / math.sqrt(2.0)) / SIN_BETA_0
    rm = RM_RATIO
    sin_res3 = 1.0 / math.sqrt(1.0 + rm * rm)
    b_for_res3_add = SIN_BETA_0 - sin_res3

    flux = captured_water_flux()
    trunk_area = 2.0 * math.pi * R_CORE * H_TRUNK

    def water_split(metrics: dict) -> dict:
        f_redirect = metrics["eta_heave"] / 2.0
        f_trunk = metrics["eta_lat"] / 2.0
        trunk_flux = flux["water_mass_flux_kg_s"] * f_trunk
        return {
            "vertical_redirect_fraction": f_redirect,
            "lateral_trunk_fraction": f_trunk,
            "redirected_water_flux_kg_s": flux["water_mass_flux_kg_s"] * f_redirect,
            "trunk_water_flux_kg_s": trunk_flux,
            "trunk_water_loading_kg_m2_s": trunk_flux / trunk_area,
        }

    split_base = water_split(baseline)
    split_add = water_split(b_add)
    split_mult = water_split(b_mult)

    def relative_change(new: float, old: float) -> float:
        return (new - old) / old if old else 0.0

    report = {
        "block": "b_water",
        "title": "b-correction: concentration and redirection of captured water",
        "status": "exact constant and tensor algebra; water split is a declared reduced closure",
        "b_const": B_CONST,
        "one_over_b": 1.0 / B_CONST,
        "baseline_sin_beta": SIN_BETA_0,
        "nodes": {
            "baseline": baseline,
            "additive_minus_b": b_add,
            "multiplicative_1_minus_b": b_mult,
            "exact_beta_45_mult": exact_45,
            "b_for_beta_45_mult": b_for_45_mult,
            "b_for_nres_3_add": b_for_res3_add,
        },
        "trace_identity": {
            "eta_lat_plus_eta_heave": baseline["trace_invariant"],
            "identity": "eta_lat + eta_heave = 2 exactly",
        },
        "captured_water": flux,
        "water_partition": {
            "baseline": split_base,
            "additive_minus_b": split_add,
            "multiplicative_1_minus_b": split_mult,
            "additive": {
                "vertical_redirect_gain_relative": relative_change(
                    split_add["vertical_redirect_fraction"], split_base["vertical_redirect_fraction"]),
                "trunk_load_reduction_relative": -relative_change(
                    split_add["trunk_water_flux_kg_s"], split_base["trunk_water_flux_kg_s"]),
                "resonant_band_concentration_gain": b_add["n_res_kelvin"] / baseline["n_res_kelvin"],
            },
            "multiplicative": {
                "vertical_redirect_gain_relative": relative_change(
                    split_mult["vertical_redirect_fraction"], split_base["vertical_redirect_fraction"]),
                "trunk_load_reduction_relative": -relative_change(
                    split_mult["trunk_water_flux_kg_s"], split_base["trunk_water_flux_kg_s"]),
                "resonant_band_concentration_gain": b_mult["n_res_kelvin"] / baseline["n_res_kelvin"],
            },
        },
        "model_notes": [
            "The screw tensor trace identity is exact algebra.",
            "Water flux partition f_z = eta_heave/2 is a reduced-order closure, not a two-phase flow solution.",
            "The additive b-node locks n_res to the k=3 Kelvin mode; the multiplicative node maximises chi.",
        ],
    }
    write_json(DATA_DIR / "b_water.json", report)
    print(f"b_water: baseline beta={baseline['beta_deg']:.2f} deg, chi={baseline['chi']:.4f}, n_res={baseline['n_res_kelvin']:.3f}")
    print(f"b_water: additive beta={b_add['beta_deg']:.2f} deg, chi={b_add['chi']:.5f}, n_res={b_add['n_res_kelvin']:.3f}")
    print(f"b_water: water flux={flux['water_mass_flux_kg_s']:.1f} kg/s, trunk load reduction(add)="
          f"{report['water_partition']['additive']['trunk_load_reduction_relative']*100:.2f}%")
    return report


if __name__ == "__main__":
    build_report()
