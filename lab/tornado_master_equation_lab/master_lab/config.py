"""Configuration of the control vector kappa for the tornado master equation.

All parameters are explicit, with a clear separation:
- Analytical constants (phi, theta_b)
- Physical parameters of the conical trunk and lateral cylinder (S_cyl)
- Parameters of the top-to-bottom piercing cylinder (S_pierce) with counter-directed flows
- Hypothetical angular twist scales of particle/needle vortices (pi/30 and pi/1200)
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Tuple


# Analytical constants
PHI: float = (1.0 + math.sqrt(5.0)) / 2.0
THETA_B_RAD: float = math.asin(1.0 / (4.0 * math.pi + 2.0 * math.sqrt(3.0)))  # ~3.5765 deg

# Custom angular scales of needle vortex cores (hypotheses under test)
THETA_NEEDLE_MACRO_RAD: float = math.pi / 30.0     # 6.0 deg ≈ 0.10472 rad
THETA_NEEDLE_MICRO_RAD: float = math.pi / 1200.0   # 0.15 deg ≈ 0.002618 rad


@dataclass(frozen=True)
class ControlVector:
    """Extended control vector kappa with the parameters of all modules."""

    # --- Base parameters ---
    branch: str = "atmospheric_fv"       # "ns" | "atmospheric_fv"
    s_mode: float = 1.0                  # 0 = control, 1 = correction "b"
    theta_gyre_rad: float = THETA_B_RAD  # B_theta angle, default theta_b
    gain: float = 1.0                    # bob weight g in [0, 1]
    reynolds: float = 1000.0             # Re in [100, 1600] -> nu = 1/Re
    coriolis_f: float = 8.43e-5          # s^-1 (SI)
    u_max_ref: float = 30.0              # m/s (base near-ground maximum velocity)
    rho_s: float = 1.1104                # kg/m^3 (OUN 72357, 12 UTC)
    cs_les: float = 0.12                 # Smagorinsky constant
    delta_lcl_pa: float = 850.0          # pressure-drop threshold for funnel condensation (Pa)
    seed_circulations: Tuple[float, float, float, float] = (13.0, 13.0, 21.0, 21.0)
    gate_q: float = 0.5                  # correction "b" gate threshold
    delta_reg: float = 1e-3              # vorticity-axis regularizer delta

    # --- Weights of the three needle classes (filaments, subvortices, Kelvin spirals) ---
    w_filament: float = 0.5
    w_subvortex: float = 0.3
    w_kelvin: float = 0.2

    # --- Conical trunk r_c(z) ---
    cone_mode: str = "smooth_tanh"       # "cylinder" | "linear" | "smooth_tanh"
    r0_m: float = 35.0                   # core radius at the ground (m)
    alpha_c: float = 0.08                # tangent of the cone half-opening angle
    z_top_m: float = 1200.0              # trunk height up to cloud base (m)
    z_trans_m: float = 250.0             # height of the smooth near-ground transition (m)
    conserve_circulation: bool = True    # Gamma(z) = 2*pi*r_c(z)*u_max(z) ≈ const

    # --- Lateral-cylinder operator S_cyl ---
    cyl_enabled: bool = True
    R_cyl_m: float = 220.0               # mean radius of the lateral cylinder (m)
    cyl_thickness_m: float = 55.0        # wall transition-layer thickness (m)
    cyl_z_min_m: float = 0.0             # lower bound of action (m)
    cyl_z_max_m: float = 950.0           # upper bound of action (m)
    u_inflow_ms: float = 14.0            # characteristic radial-inflow speed (m/s)
    cyl_swirl_boost: float = 0.35        # shear/swirl amplification coefficient
    cyl_cone_coupling: float = 0.004     # coupling of U_in to the cone opening angle

    # --- Top-to-bottom piercing cylinder S_pierce (counter-directed flows) ---
    pierce_enabled: bool = True
    R_pierce_m: float = 42.0             # radius of the piercing descending channel (m)
    w_down_ms: float = -26.0             # descending speed (from sky to ground, < 0)
    w_up_peak_ms: float = 18.0           # ascending speed around the channel (> 0)
    pierce_decay_m: float = 900.0        # downward penetration scale (m)
    pierce_swirl_sign: float = -1.0      # -1 = swirl counter-current, +1 = co-directed

    # --- Parameters of the parabolic needles ("rivets/screws") and dust/droplet cores ---
    n_parabolic_branches: int = 4        # number of parabolic branches
    parabola_a: float = 45.0             # parabola curvature r(t) = (R_branch - a) + a*t^2
    needle_core_m: float = 6.0           # vortex-filament core radius a_core (m)
    needle_twist_macro_rad: float = THETA_NEEDLE_MACRO_RAD   # pi/30
    needle_twist_micro_rad: float = THETA_NEEDLE_MICRO_RAD   # pi/1200
    n_nucleation_sites: int = 24         # number of entrained-particle cores (dust/drops/air)
    nucleation_strength: float = 0.18    # secondary-core amplitude relative to u_max
    enable_c_hold: bool = False          # off by default so the residual term is omitted

    # --- Service grid parameters ---
    domain_radius_m: float = 350.0
    nr: int = 80
    nz: int = 64
    extra: dict = field(default_factory=dict)

    @property
    def nu(self) -> float:
        return 1.0 / self.reynolds

    @property
    def gamma_0(self) -> float:
        return 2.0 * math.pi * self.r0_m * self.u_max_ref
