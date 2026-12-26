"""Particle-lift, viscosity, force and pressure module driven by the "rivet and screw" needles.

Physical concept:
Parabolic needles ("rivets and screws") running up the trunk from bottom to top:
1. Pick up dust, soil and moisture particles near the ground and lift them into the
   atmosphere, forming a dust cloud around the tornado (with a real centrifugal ejection
   outward from the axis — the weak-echo-hole signature, WEH).
2. Increase the effective mixture viscosity nu_eff(r, z) (a concentration-based
   suspension correction) and create a directed upward lift force F_lift(r, z).
3. Redistribute pressure upward delta_p_lift(r, z) and thin the lower part of the
   trunk r_c_thinned(z) near the ground through the upward flux of mass and momentum.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
import numpy as np
from .config import ControlVector
from .cone_profile import r_c_profile


@dataclass(frozen=True)
class DebrisLiftConfig:
    """Parameters of particle lift, viscosity and trunk thinning."""

    nu_air_m2s: float = 1.5e-5            # kinematic viscosity of clean air (m^2/s)
    nu_turb_base_m2s: float = 12.0        # base turbulent viscosity (m^2/s)
    einstein_viscosity_coeff: float = 2.5 # classical Einstein multiplier for suspensions
    dust_loading_scale: float = 0.35      # characteristic volumetric/mass dust loading
    lift_force_max_ms2: float = 1.8       # max lift acceleration from the screw needles (m/s^2)
    pressure_lift_pa: float = 260.0       # upward pressure-redistribution scale (Pa)
    throat_thinning_frac: float = 0.28    # trunk-thinning fraction at the ground in [0, 0.6)
    throat_thinning_h_m: float = 220.0    # height at which the thinning manifests (m)
    weh_inner_clear_frac: float = 0.55    # core-radius fraction with the centrifugal WEH "eye"


def compute_rivet_lift_profiles(
    r_1d: np.ndarray,
    z_1d: np.ndarray,
    cfg: ControlVector,
    dcfg: DebrisLiftConfig | None = None,
) -> dict:
    """Computes the 2D fields of the dust cloud, viscosity, lift force, pressure and trunk thinning."""
    if dcfg is None:
        dcfg = DebrisLiftConfig()

    R, Z = np.meshgrid(r_1d, z_1d)
    rc_orig = r_c_profile(z_1d, cfg)

    # 1. Trunk thinning at the bottom: strongest at the ground, vanishing toward the cone top
    thin_factor = 1.0 - dcfg.throat_thinning_frac * np.exp(-np.maximum(z_1d, 0.0) / max(dcfg.throat_thinning_h_m, 1.0))
    rc_thinned = rc_orig * thin_factor
    RC_THIN = np.broadcast_to(rc_thinned[:, None], R.shape)

    # 2. Needle ("rivet/screw") activity over height: lift from bottom to top
    z_norm = np.clip(z_1d / max(cfg.z_top_m, 1.0), 0.0, 1.0)
    rivet_activity_z = (0.45 + 0.55 * np.exp(-z_norm / 0.55)) * np.sin(math.pi * np.clip(0.15 + 0.8 * z_norm, 0.0, 1.0))
    rivet_activity_z = np.clip(rivet_activity_z, 0.0, 1.0)

    # 3. Dust cloud C_dust(r, z):
    # - near the ground particle pickup starts at the edge of the thin trunk
    # - as height grows the cloud spreads outward
    # - at the very center (r < weh_inner_clear_frac * r_c) centrifugal force clears the axis (WEH)
    r_ring = RC_THIN * (1.15 + 0.55 * (Z / max(cfg.z_top_m, 1.0)))
    ring_width = np.maximum(0.45 * RC_THIN, 16.0)
    radial_ring = np.exp(-0.5 * ((R - r_ring) / ring_width) ** 2)
    # Centrifugal clearing at the very center ("weak echo hole", WEH)
    weh_clear = 1.0 - 0.82 * np.exp(-0.5 * (R / np.maximum(dcfg.weh_inner_clear_frac * RC_THIN, 8.0)) ** 2)
    # Upward transport preserving the dust plume in the atmosphere
    vertical_plume = 0.35 + 0.65 * np.exp(-Z / (0.85 * max(cfg.z_top_m, 1.0)))
    c_dust = dcfg.dust_loading_scale * radial_ring * weh_clear * vertical_plume

    # 4. Effective mixture viscosity nu_eff(r, z): grows where particles are lifted
    nu_eff = (dcfg.nu_air_m2s + dcfg.nu_turb_base_m2s) * (1.0 + dcfg.einstein_viscosity_coeff * c_dust)

    # 5. Directed upward lift force (acceleration) from the screw needles
    F_lift = dcfg.lift_force_max_ms2 * rivet_activity_z[:, None] * np.exp(
        -0.5 * ((R - RC_THIN) / np.maximum(0.7 * RC_THIN, 15.0)) ** 2
    )

    # 6. Upward pressure redistribution delta_p_lift(r, z):
    # - near the ground (throat thinning) the pressure dips further (< 0)
    # - higher up the trunk (mass and momentum lift) a compensating rise forms (> 0)
    vertical_dipole = np.tanh((z_norm - 0.38) / 0.25)
    dp_lift = dcfg.pressure_lift_pa * vertical_dipole[:, None] * np.exp(
        -((R / np.maximum(1.3 * RC_THIN, 20.0)) ** 2)
    )

    # "Weak echo hole" (WEH) diagnostics at the mid height z ~ 0.3 * z_top
    k_mid = int(0.3 * (len(z_1d) - 1))
    dust_axis = float(c_dust[k_mid, 0])
    dust_ring_peak = float(np.max(c_dust[k_mid, :]))
    weh_ratio = dust_axis / max(dust_ring_peak, 1e-12)

    return {
        "R": R,
        "Z": Z,
        "r_c_orig_z": rc_orig,
        "r_c_thinned_z": rc_thinned,
        "rivet_activity_z": rivet_activity_z,
        "c_dust": c_dust,
        "nu_eff": nu_eff,
        "nu_eff_z_mean": np.mean(nu_eff, axis=1),
        "F_lift": F_lift,
        "F_lift_z_max": np.max(F_lift, axis=1),
        "dp_lift": dp_lift,
        "dp_lift_axis_z": dp_lift[:, 0],
        "metrics": {
            "r_c_ground_orig_m": float(rc_orig[0]),
            "r_c_ground_thinned_m": float(rc_thinned[0]),
            "throat_thinning_pct": float(100.0 * (1.0 - rc_thinned[0] / max(rc_orig[0], 1e-12))),
            "nu_base_m2s": float(dcfg.nu_air_m2s + dcfg.nu_turb_base_m2s),
            "nu_eff_max_m2s": float(np.max(nu_eff)),
            "nu_increase_pct": float(100.0 * (np.max(nu_eff) / (dcfg.nu_air_m2s + dcfg.nu_turb_base_m2s) - 1.0)),
            "F_lift_max_ms2": float(np.max(F_lift)),
            "dp_lift_ground_pa": float(dp_lift[0, 0]),
            "dp_lift_top_pa": float(dp_lift[-1, 0]),
            "weh_axis_to_ring_ratio": weh_ratio,
            "dust_cloud_upper_mean": float(np.mean(c_dust[z_1d > 0.6 * cfg.z_top_m, :])),
        },
    }
