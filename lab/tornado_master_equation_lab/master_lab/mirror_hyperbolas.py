"""Mirror hyperbolas on the (x, y) plane and their input into the second (piercing) cylinder.

Analytical basis:
Classical divergence-free hyperbolic stream function:
    Psi_hyp(x, y, z) = Lambda(z) * (x_rot * y_rot)
where (x_rot, y_rot) are rotated by the angle phi_hyp.
Velocity field in the (x, y) plane:
    u_x = +d(Psi)/dy,   u_y = -d(Psi)/dx
Identity: du_x/dx + du_y/dy = 0 (machine precision).

Physical interpretation:
- The first pair of mirror hyperbolas (xy > 0): flows descending from the sky.
- The mirror pair of hyperbolas (xy < 0): flows rising from the ground.
- At the input of the piercing cylinder (r <= R_pierce) the convergence flux
  (amplifies momentum and widens the core) is measured against the lateral
  shear/drift (erodes particles and destroys needles).
"""

from __future__ import annotations

import math
from dataclasses import dataclass
import numpy as np


@dataclass(frozen=True)
class HyperbolaConfig:
    """Parameters of the superimposed hyperbolic wind field."""

    strain_rate_s1: float = 0.015       # amplitude of the hyperbolic shear Lambda_0 (s^-1)
    angle_deg: float = 0.0              # rotation of the mirror-hyperbola axes
    sky_down_bias: float = 0.45         # amplitude of the vertical descending phase (m/s per 100 m)
    ground_up_bias: float = 0.40        # amplitude of the vertical ascending phase (m/s per 100 m)
    crosswind_drift_x_ms: float = 0.0   # asymmetric lateral drift along X (m/s)
    crosswind_drift_y_ms: float = 0.0   # asymmetric lateral drift along Y (m/s)
    z_top_m: float = 1200.0
    R_pierce_m: float = 42.0


def mirror_hyperbola_field_3d(
    X: np.ndarray,
    Y: np.ndarray,
    Z: np.ndarray,
    hcfg: HyperbolaConfig,
) -> dict:
    """Computes the 3D mirror-hyperbola field on the grid (X, Y, Z)."""
    phi = math.radians(hcfg.angle_deg)
    c, s = math.cos(phi), math.sin(phi)
    xr = c * X + s * Y
    yr = -s * X + c * Y

    z_norm = np.clip(Z / max(hcfg.z_top_m, 1.0), 0.0, 1.0)
    # Height profile: stronger in the lower and upper exchange zones
    lam = hcfg.strain_rate_s1 * (0.65 + 0.35 * np.cos(math.pi * z_norm))

    # Stream function of the mirror hyperbolas: Psi = Lambda(z) * xr * yr
    psi_hyp = lam * xr * yr

    # Velocity in the rotated coordinates (d_xr u_xr + d_yr u_yr = 0 identically)
    ux_r = lam * xr
    uy_r = -lam * yr

    # Reverse rotation into (x, y) + a possible asymmetric lateral drift
    ux = c * ux_r - s * uy_r + hcfg.crosswind_drift_x_ms * (0.4 + 0.6 * z_norm)
    uy = s * ux_r + c * uy_r + hcfg.crosswind_drift_y_ms * (0.4 + 0.6 * z_norm)

    # Vertical phase corridors of the mirror hyperbolas:
    # quadrants xr*yr > 0 -> descent from the sky (uz < 0)
    # quadrants xr*yr < 0 -> rise from below (uz > 0)
    r2 = xr**2 + yr**2
    quad_sign = np.tanh((xr * yr) / max((hcfg.R_pierce_m * 1.5) ** 2, 1.0))
    envelope_r = np.exp(-r2 / max((4.0 * hcfg.R_pierce_m) ** 2, 1.0))
    uz_sky = -hcfg.sky_down_bias * 25.0 * np.maximum(quad_sign, 0.0) * (0.3 + 0.7 * z_norm) * envelope_r
    uz_ground = hcfg.ground_up_bias * 25.0 * np.maximum(-quad_sign, 0.0) * (1.0 - 0.6 * z_norm) * envelope_r
    uz = uz_sky + uz_ground

    # Input of the hyperbolic flows into the second (piercing) cylinder r <= R_pierce
    R = np.sqrt(X**2 + Y**2)
    r_safe = np.maximum(R, 1e-6)
    u_radial = (ux * X + uy * Y) / r_safe

    # Average the radial flux at the edge of the piercing cylinder
    shell_mask = np.abs(R - hcfg.R_pierce_m) <= max(0.35 * hcfg.R_pierce_m, 12.0)
    if np.any(shell_mask):
        mean_inflow_into_pierce = float(-np.mean(u_radial[shell_mask]))
        max_shear_at_pierce = float(np.max(np.sqrt(ux[shell_mask] ** 2 + uy[shell_mask] ** 2)))
    else:
        mean_inflow_into_pierce = 0.0
        max_shear_at_pierce = 0.0

    # Lateral drift (asymmetry) estimate
    drift_mag = float(math.hypot(hcfg.crosswind_drift_x_ms, hcfg.crosswind_drift_y_ms))

    # Check of the analytical 2D divergence-free property of the hyperbolas (without external drift)
    ux_pure = c * ux_r - s * uy_r
    uy_pure = s * ux_r + c * uy_r

    return {
        "psi_hyp": psi_hyp,
        "u_x": ux,
        "u_y": uy,
        "u_z": uz,
        "ux_pure": ux_pure,
        "uy_pure": uy_pure,
        "quad_sign": quad_sign,
        "mean_inflow_into_pierce_ms": mean_inflow_into_pierce,
        "max_shear_at_pierce_ms": max_shear_at_pierce,
        "crosswind_drift_mag_ms": drift_mag,
    }


def needle_survival_index(
    u_drift_ms: np.ndarray | float,
    anchoring_speed_ms: float = 12.0,
    shear_ratio: np.ndarray | float = 0.0,
) -> np.ndarray | float:
    """Needle survival index S_needle ∈ (0, 1] against lateral drift and particle erosion.

    When the drift and shear are small -- S_needle -> 1 (the needles hold the trunk).
    When the drift exceeds the anchoring scale -- S_needle drops (particle erosion).
    """
    u_d = np.asarray(u_drift_ms, dtype=float)
    s_r = np.asarray(shear_ratio, dtype=float)
    denom = 1.0 + (u_d / max(anchoring_speed_ms, 1e-6)) ** 2 + 0.35 * np.maximum(s_r, 0.0) ** 2
    out = 1.0 / denom
    return float(out) if np.ndim(out) == 0 else out
