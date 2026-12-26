"""Assembly of the tornado master equation.

The two entry points are deliberately separated by dimensionality and state vector:
1. evaluate_si_conical_master(cfg): dimensional SI form on an axisymmetric (r, z) grid
   with the cone r_c(z), the lateral cylinder S_cyl, the piercing cylinder S_pierce and
   a separate accounting of the residual (without the masking C_hold term).
2. evaluate_needle_twist_summary(cfg): divergence-free 3D diagnostics of the needles
   and of the pi/30 and pi/1200 twist angles.
"""

from __future__ import annotations

import math
import numpy as np
from .config import ControlVector
from .cone_profile import (
    conical_tornado_state,
    condensation_funnel_radius,
    zeta_axis_exact,
    zeta_axis_legacy_pdf,
)
from .lateral_cylinder import lateral_cylinder_operator
from .piercing_cylinder import piercing_cylinder_field, counter_flow_diagnostics
from .needles_twist import (
    divergence_free_needle_perturbation_3d,
    needle_twist_effect_metric,
)


def build_rz_grid(cfg: ControlVector) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Builds the 2D axisymmetric (r, z) grid."""
    r_1d = np.linspace(0.0, cfg.domain_radius_m, cfg.nr)
    z_1d = np.linspace(0.0, cfg.z_top_m, cfg.nz)
    R, Z = np.meshgrid(r_1d, z_1d)
    return r_1d, z_1d, R, Z


def evaluate_si_conical_master(cfg: ControlVector, *, sounding_utc: str | None = None,
                               vertical_weight: float = 2.0) -> dict:
    """Computes the fields and the residual of the dimensional SI master equation."""
    if sounding_utc is not None:
        if cfg.enable_c_hold:
            raise ValueError('Sounding projection requires C_hold off')
        if min(cfg.nr, cfg.nz) < 3 or min(cfg.domain_radius_m, cfg.z_top_m) <= 0:
            raise ValueError('Projection requires a positive domain and at least 3x3 nodes')
    r_1d, z_1d, R, Z = build_rz_grid(cfg)
    cone = conical_tornado_state(R, Z, cfg)
    pierce = piercing_cylinder_field(R, Z, cfg)

    # Full velocity field = conical trunk + piercing cylinder + lateral-cylinder inflow
    u_r_base = cone["u_r"] + pierce["u_r_pierce"]
    u_theta_base = cone["u_theta"] + pierce["u_theta_pierce"]
    u_z_base = cone["u_z"] + pierce["u_z_pierce"]

    cyl = lateral_cylinder_operator(R, Z, u_r_base, u_theta_base, u_z_base, cfg)

    u_r_tot = u_r_base + cyl["u_r_cyl"]
    u_theta_tot = u_theta_base + cyl["u_theta_cyl"]
    u_z_tot = u_z_base + cyl["u_z_cyl"]

    # Condensation funnel radius R_funnel(z)
    r_funnel = condensation_funnel_radius(z_1d, cfg)

    observed = {}
    if sounding_utc is not None:
        from .sounding_balance import balance
        state = balance(r_1d, z_1d, u_r_tot, u_theta_tot, u_z_tot,
                        cone['delta_p'], sounding_utc, vertical_weight)
        observed['sounding_balance'] = state
        r_funnel = state['r_funnel']

    # Diagnostics of the counter-directed flow phases
    cf = counter_flow_diagnostics(R, Z, u_z_tot, u_theta_tot, cfg)

    # Cyclostrophic-balance check d(Delta_p)/dr - rho*u_theta^2/r directly on the cone
    dp_dr_num = np.gradient(cone["delta_p"], r_1d, axis=1)
    # Exclude the r=0 boundary and the r=R_max edge
    cyclo_residual = dp_dr_num[:, 2:-2] - cone["dp_dr_analytic"][:, 2:-2]
    cyclo_rms = float(np.sqrt(np.mean(cyclo_residual**2)))

    # Ratio of the numerical near-axis vorticity to the exact one (with sqrt(e))
    # and to the previous expression (without sqrt(e))
    dr = r_1d[1] - r_1d[0]
    zeta_num_z0 = float((cone["u_theta"][0, 1] - cone["u_theta"][0, 0]) / dr * 2.0)
    zeta_exact_z0 = float(zeta_axis_exact(np.array([0.0]), cfg)[0])
    zeta_legacy_z0 = float(zeta_axis_legacy_pdf(np.array([0.0]), cfg)[0])

    # If the C_hold retaining force is enabled it subtracts the residual (flagged explicitly!)
    c_hold_active = bool(cfg.enable_c_hold)
    reported_residual = 0.0 if c_hold_active else cyclo_rms

    # Lateral-cylinder residual (RMS of the S_cyl acceleration)
    cyl_accel_rms = float(
        np.sqrt(np.mean(cyl["S_r"] ** 2 + cyl["S_theta"] ** 2 + cyl["S_z"] ** 2))
    )

    return {
        **observed,
        "r_1d": r_1d,
        "z_1d": z_1d,
        "R": R,
        "Z": Z,
        "cone": cone,
        "cyl": cyl,
        "pierce": pierce,
        "u_r_total": u_r_tot,
        "u_theta_total": u_theta_tot,
        "u_z_total": u_z_tot,
        "r_funnel": r_funnel,
        "counterflow": cf,
        "metrics": {
            "cone_mode": cfg.cone_mode,
            "r_c_ground_m": float(cone["r_c"][0, 0]),
            "r_c_top_m": float(cone["r_c"][-1, 0]),
            "cone_angle_eff_deg": float(cyl["cone_angle_eff_deg"]),
            "u_theta_max_ms": float(np.max(u_theta_tot)),
            "delta_p_min_pa": float(np.min(observed.get("sounding_balance", cone)["delta_p"])),
            "r_funnel_max_m": float(np.max(r_funnel)),
            "zeta_axis_num_s1": zeta_num_z0,
            "zeta_axis_exact_sqrt_e_s1": zeta_exact_z0,
            "zeta_axis_legacy_no_sqrt_e_s1": zeta_legacy_z0,
            "zeta_exact_rel_err": abs(zeta_num_z0 - zeta_exact_z0) / max(zeta_exact_z0, 1e-12),
            "zeta_legacy_rel_err": abs(zeta_num_z0 - zeta_legacy_z0) / max(zeta_exact_z0, 1e-12),
            "cyclostrophic_residual_pa_per_m": cyclo_rms,
            "reported_residual_with_c_hold_flag": reported_residual,
            "c_hold_active": c_hold_active,
            "cyl_coupling_accel_rms": cyl_accel_rms,
            "swirl_ratio_mean": float(np.mean(cyl["swirl_ratio"])),
            "counterflow_area_fraction": cf["counterflow_area_fraction"],
            "max_downdraft_ms": cf["max_downdraft_ms"],
            "max_updraft_ms": cf["max_updraft_ms"],
            "mean_abs_helicity": cf["mean_abs_helicity"],
        },
    }


def evaluate_needle_twist_summary(cfg: ControlVector) -> dict:
    """Diagnostics of the pi/30 and pi/1200 twist angles and of the 3D divergence-free needles."""
    macro = needle_twist_effect_metric(cfg.needle_twist_macro_rad, cfg)
    micro = needle_twist_effect_metric(cfg.needle_twist_micro_rad, cfg)
    field3d = divergence_free_needle_perturbation_3d(nx=24, ny=24, nz=24, cfg=cfg)
    return {
        "macro_pi_over_30": macro,
        "micro_pi_over_1200": micro,
        "ratio_macro_to_micro": macro["theta_rad"] / micro["theta_rad"],
        "needle_3d_div_to_grad_ratio": float(field3d["div_to_grad_ratio"]),
        "needle_3d_omega_rms": float(field3d["omega_rms"]),
        "needle_3d_max_speed_ms": float(field3d["max_speed_ms"]),
    }
