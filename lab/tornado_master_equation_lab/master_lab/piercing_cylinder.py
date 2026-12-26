"""Top-to-bottom piercing cylinder S_pierce with counter-directed flow phases.

Physical meaning: an internal descending channel running from above (the cloud base)
to the ground pierces the main ascending trunk. A counter-directed phase shear arises:
- inside r < R_pierce: descending flow (w < 0)
- outside R_pierce < r < R_cone: ascending swirling flow (w > 0)
"""

from __future__ import annotations

import numpy as np
from .config import ControlVector


def piercing_cylinder_field(R: np.ndarray, Z: np.ndarray, cfg: ControlVector) -> dict:
    """Computes the top-to-bottom piercing-cylinder field u_pierce(r, z)."""
    if not cfg.pierce_enabled:
        zeros = np.zeros_like(R)
        return {
            "mask": zeros,
            "u_z_pierce": zeros,
            "u_theta_pierce": zeros,
            "u_r_pierce": zeros,
        }

    # Radial profile of the narrow piercing core
    radial = np.exp(-((R / max(cfg.R_pierce_m, 1e-6)) ** 2))
    # Vertical decay from the top (z = z_top) down (z = 0)
    dist_from_top = np.maximum(cfg.z_top_m - Z, 0.0)
    vertical = np.exp(-dist_from_top / max(cfg.pierce_decay_m, 1e-6))
    # Near the ground the descending-channel vertical velocity is damped (turns into radial outflow)
    ground_damp = np.tanh(np.maximum(Z, 0.0) / 80.0)

    mask = radial * vertical
    u_z_pierce = cfg.w_down_ms * mask * ground_damp
    # Radial outflow near the ground from the braking of the descending jet
    u_r_pierce = (
        -cfg.w_down_ms
        * 0.25
        * (R / max(cfg.R_pierce_m, 1e-6))
        * radial
        * vertical
        * (1.0 - ground_damp)
    )
    # Possible counter-/co-directed swirl inside the piercing channel
    u_theta_pierce = (
        cfg.pierce_swirl_sign
        * 0.20
        * cfg.u_max_ref
        * (R / max(cfg.R_pierce_m, 1e-6))
        * radial
        * vertical
    )

    return {
        "mask": mask,
        "u_z_pierce": u_z_pierce,
        "u_theta_pierce": u_theta_pierce,
        "u_r_pierce": u_r_pierce,
    }


def counter_flow_diagnostics(
    R: np.ndarray,
    Z: np.ndarray,
    u_z_total: np.ndarray,
    u_theta_total: np.ndarray,
    cfg: ControlVector,
) -> dict:
    """Diagnostics of the counter-directed flow phases (updraft vs downdraft)."""
    r_1d = R[0, :]
    z_1d = Z[:, 0]

    down_mask = u_z_total < 0.0
    up_mask = u_z_total > 0.0
    counterflow_fraction = float(np.mean(down_mask))
    max_down_ms = float(np.min(u_z_total)) if np.any(down_mask) else 0.0
    max_up_ms = float(np.max(u_z_total)) if np.any(up_mask) else 0.0

    # Vertical-velocity shear at the boundary of the counter flows
    duz_dr = np.gradient(u_z_total, r_1d, axis=1)
    max_shear_s1 = float(np.max(np.abs(duz_dr)))

    # Approximate helicity H = u · omega (axisymmetric estimate: u_theta * (-d(u_z)/dr) + u_z * (1/r d(r u_theta)/dr))
    d_rut_dr = np.gradient(R * u_theta_total, r_1d, axis=1)
    omega_z = np.where(R > 1e-6, d_rut_dr / np.maximum(R, 1e-6), 2.0 * d_rut_dr[:, 0:1] / max(r_1d[1] - r_1d[0], 1e-6))
    omega_theta = -duz_dr
    helicity_density = u_theta_total * omega_theta + u_z_total * omega_z

    return {
        "counterflow_area_fraction": counterflow_fraction,
        "max_downdraft_ms": max_down_ms,
        "max_updraft_ms": max_up_ms,
        "max_vertical_shear_s1": max_shear_s1,
        "mean_abs_helicity": float(np.mean(np.abs(helicity_density))),
        "helicity_density": helicity_density,
    }
