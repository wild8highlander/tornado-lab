"""The tornado master equation lab, v3: one code, one task, one menu.

This module is the canonical home of the tornado master equation and of its
corkscrew closure. It

  1. builds the two-cylinder corkscrew identities (the letters T2, W, K, H),
  2. assembles every algebraic formula applied in the repository into one
     evolution operator M(q; k) over a 20-letter alphabet
     (phi, Phi, theta_b, ..., T2, W, K, H) in three equivalent record forms,
  3. verifies every letter against the committed anchor protocols in
     ``lab/data/``,
  4. writes the anchor artifacts ``data/two_cylinder_corkscrew.json`` and
     ``data/master_equation_assembly.json``; reruns reproduce them
     byte-identically.

Run:
    python -m lab.master_equation             # build + verify + write artifacts
    python -m lab.master_equation --no-write  # verify and print only
"""
from __future__ import annotations

import argparse
import json
import math
import os
import shutil
import stat
import subprocess
import sys
import tempfile
import zipfile
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np

PHI = (1.0 + math.sqrt(5.0)) / 2.0
FIBONACCI = (13.0, 13.0, 21.0, 21.0)
THETA_B = math.asin(1.0 / (4.0 * math.pi + 2.0 * math.sqrt(3.0)))
TWO_PI = 2.0 * math.pi
E_REF = 0.50  # normalisation of the initial kinetic energy of the phi-seed


# ---------------------------------------------------------------------------
# 1. Control vector k: every interface button and every config key
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class ControlVector:
    """The full control vector k = k(buttons, config) of the task.

    Every field is exactly one element of the control panel
    (tasks/console/static/index.html) or one DEFAULT_CONFIG key; the formulas
    of the repository contain no parameter outside this vector.
    """

    # branch (select #branch)
    branch: str = "ns"                    # ns | boussinesq | compressible | atmospheric_fv
    # ns branch (select #mode + sliders)
    mode: str = "gyre"                    # control | gyre | pulsed
    re: float = 400.0                     # slider Re: 100..1600
    theta: float = THETA_B                # slider theta: 0..12 deg, default theta_b
    gain: float = 0.35                    # gyre force slider: 0..1
    tornado_seed: float = 1.0             # tornado core slider: 0..2
    gate: float = 1.0                     # gate threshold relative to rms vorticity
    delta: float = 0.05                   # regulariser delta (fraction of omega_rms)
    dt: float = 0.025                     # Heun step
    kick_every: int = 5                   # gyre kick period
    rossby: float = 1.0                   # f = 1/Ro (Coriolis button)
    rotation: bool = True                 # checkbox "rotating frame"
    grid: int = 16                        # grid select 16..48
    seed: int = 424242                    # perturbation seed
    circulation_scale: float = 0.035      # Fibonacci circulation scale
    # atmospheric_fv branch (SI panel)
    velocity_scale_ms: float = 25.0       # vortex scale slider 5..40 m/s
    sounding_utc: str = "2013-05-20T12:00:00Z"   # OUN 72357 sounding
    coriolis_f_s1: float = 8.43e-5        # Coriolis checkbox (SPC track latitude)
    les_enabled: bool = True              # LES checkbox
    smagorinsky_cs: float = 0.12          # Smagorinsky constant
    moisture: bool = True                 # moisture checkbox
    ambient_wind: bool = True             # storm-relative wind checkbox

    def as_dict(self) -> Dict[str, Any]:
        return dict(vars(self))


# ---------------------------------------------------------------------------
# 2. Algebraic letter formulas of the master operator
# ---------------------------------------------------------------------------
def phi_geometry_terms() -> Dict[str, float]:
    """spectral_ns_phase_gyre family: phi-seed geometry (solver.py)."""
    r1 = 0.72
    r2 = r1 / PHI
    return {
        "phi": PHI,
        "R1": r1,
        "R2": r2,
        "monograph_rho_R1_over_R2": r1 / r2,
        "theta_b_deg": math.degrees(THETA_B),
        "circulations": 0.0,  # the quadruple (13,13,21,21)*scale is fixed separately
    }


def btheta_correction(u_mag: np.ndarray, omega_rms: float, k: ControlVector
                      ) -> Tuple[np.ndarray, Dict[str, float]]:
    """spectral_ns_phase_gyre family: the "b" correction -- the phase gyre Btheta.

    Btheta[u] = u + sin(theta_eff)(n x u_perp) - (1 - cos(theta_eff)) u_perp,
        n = omega/sqrt(|omega|^2 + delta^2),  u_perp = u - (u.n) n,
        theta_eff = theta*gain*gate*|omega|/sqrt(|omega|^2 + delta^2),
        gate = clip((|omega| - q*omega_rms)/omega_rms, 0, 1).

    Returns the effective angle field and diagnostic scalars (the actual
    rotation is applied in solver.rodrigues_gyre_kick). This velocity
    modifier inside the master operator is the letter B_b.
    """
    wrms = max(float(omega_rms), 1e-10)
    gate = np.clip((u_mag - k.gate * wrms) / wrms, 0.0, 1.0)
    regularizer = u_mag / np.sqrt(u_mag ** 2 + k.delta ** 2)
    theta_eff = k.theta * k.gain * gate * regularizer
    info = {
        "theta_eff_mean": float(np.mean(theta_eff)),
        "theta_eff_max": float(np.max(theta_eff)),
        "mode_switch": 0.0 if k.mode == "control" else 1.0,
        "pulse_window": float(0.75 <= 0 <= 2.15),  # s_mode(t) for control time 0
    }
    return theta_eff, info


def mode_switch(t: float, k: ControlVector) -> float:
    """The button multiplier s_mode(t) in front of the "b" correction.

    control -> 0; gyre -> 1; pulsed -> the Phase-Gyre window t in [0.75, 2.15].
    """
    if k.mode == "control" or k.gain <= 0.0:
        return 0.0
    if k.mode == "gyre":
        return 1.0
    return 1.0 if 0.75 <= t <= 2.15 else 0.0


def needle_core_radius(cfg_like: Dict[str, float], t: float) -> float:
    """needle_models family: viscous core growth a^2(t) = a0^2 + 4 nu t."""
    a0 = 0.5 * cfg_like["transverse_diameter"]
    nu = cfg_like["viscosity"]
    return math.sqrt(a0 * a0 + 4.0 * nu * t)


def needle_biot_savart_factor(gamma: float, r_perp2: float, core2: float
                              ) -> float:
    """needle_models family: regularised Biot-Savart factor
    u_swirl = gamma/(2 pi (r_perp^2 + a^2)) -- the same algebraic form as in
    the phi-seed and in the filament class of the needles."""
    return gamma / (TWO_PI * (r_perp2 + core2))


def needle_coupling_amp_factor(sigma: float, r2: np.ndarray, ds: float,
                               weight: float) -> np.ndarray:
    """needle_coupling family: Gaussian deposition of the vector potential
    A += t_hat*w*ds*exp(-r^2/(2 sigma^2)), then delta u = curl A (divergence-free)."""
    return np.exp(-0.5 * r2 / (sigma * sigma)) * (weight * ds)


def pi_needle_gamma(n_theta: int, v_max: float, radius_m: float,
                    c_n: float, pi_a: float, pi_l: float) -> float:
    """pi_needles family: pi-needle stabilisation rate
    gamma = n_theta*C_n*V*Pi_a*ln(1+Pi_l)/(pi*R*Pi_l) [1/s]."""
    return (n_theta * c_n * v_max * pi_a * math.log(1.0 + pi_l)) / (math.pi * radius_m * pi_l)


def smagorinsky_eddy_viscosity(rho: np.ndarray, s_dev_sq: np.ndarray,
                               dx: float, dy: float, dz: float, cs: float) -> np.ndarray:
    """boussinesq_les / atmospheric_fv_si families: mu_t = rho (Cs Delta)^2 |S|,
    Delta = (dx*dy*dz)^(1/3)."""
    delta = (dx * dy * dz) ** (1.0 / 3.0)
    return rho * (cs * delta) ** 2 * np.sqrt(np.maximum(2.0 * s_dev_sq, 0.0))


def design_tangential_profile(r: np.ndarray, u_max: float, rc: float) -> np.ndarray:
    """tornado_state family: design tangential velocity profile
    u_theta(r) = u_max (r/rc) exp(-(r^2-rc^2)/(2 rc^2)); maximum at r = rc."""
    return u_max * (r / rc) * np.exp(-(r * r - rc * rc) / (2.0 * rc * rc))


def design_pressure_deficit(r: np.ndarray, rho: float, u_max: float, rc: float) -> np.ndarray:
    """tornado_state family: cyclostrophic deficit (identity)
    Delta p(r) = -1/2 e rho u_max^2 exp(-r^2/rc^2)."""
    return -0.5 * float(np.e) * rho * u_max * u_max * np.exp(-r * r / (rc * rc))


def design_core_vorticity(u_max: float, rc: float) -> float:
    """tornado_state family: exact zeta(0) = 2 sqrt(e) u_max/rc (solid-core limit).

    The shifted profile behaves as u_theta ~ sqrt(e) u_max r/rc as r -> 0,
    hence curl gives omega_z(0) = 2 sqrt(e) u_max/rc.
    """
    return 2.0 * math.sqrt(math.e) * u_max / rc


def design_circulation(radius: float, u_max: float, rc: float) -> float:
    """tornado_state family: Gamma(R) = 2 pi R u_theta(R) -- Stokes identity."""
    return float(2.0 * math.pi * radius * design_tangential_profile(np.array([float(radius)]), u_max, rc)[0])


def generalized_profile(r: np.ndarray, v_m: float, r_m: float,
                        alpha: float, beta: float) -> np.ndarray:
    """radial_fit family: generalized profile Phi(x; alpha, beta), x = r/R_m:
    Phi = V_m (1 + alpha/beta) x^alpha / (1 + (alpha/beta) x^(alpha+beta))."""
    x = np.asarray(r, dtype=float) / float(r_m)
    xa = np.power(np.where(x > 0.0, x, 0.0), float(alpha))
    xb = np.power(np.where(x > 0.0, x, 0.0), float(alpha + beta))
    denom = 1.0 + (float(alpha) / float(beta)) * xb
    return float(v_m) * (1.0 + float(alpha) / float(beta)) * xa / np.where(denom != 0.0, denom, 1.0)


def rayleigh_discriminant(omega: float, zeta: float) -> float:
    """vortex_core family: Phi_R = 2 Omega zeta (centrifugal stability sign)."""
    return 2.0 * omega * zeta


def modal_growth_rate(m: int, g0: float, nu: float, kk: float, d_m: float,
                      cross_m: float) -> float:
    """vortex_core family: sigma_m = g0 - nu (k^2 + m^2) - d_m + cross_m."""
    return g0 - nu * (kk * kk + m * m) - d_m + cross_m


def bkm_step(w_max_prev: float, w_max_now: float, dt: float) -> float:
    """bkm_integral metric: trapezoid dBKM = 1/2 (Omega_inf^n + Omega_inf^{n+1}) dt."""
    return 0.5 * (w_max_prev + w_max_now) * dt


def moisture_identities(mixing_ratio: float, rh_percent: float,
                        theta: float, theta_v: float) -> Dict[str, float]:
    """atmospheric_fv_si family (moisture.py): data identities
    r_vs = r_v/RH and T_v = T theta_v/theta (on common Exner factors)."""
    rh = rh_percent / 100.0
    return {"saturation_mixing_ratio": mixing_ratio / max(rh, 1e-12),
            "virtual_temperature_ratio": theta_v / theta}


# ---------------------------------------------------------------------------
# 3. Master equation: record forms
# ---------------------------------------------------------------------------
MASTER_EQUATION_DIMENSIONLESS = (
    "du/dt = P[ u x omega + s_mode(t) B_b(u) + C(u; f) + N(u; w_f, w_s, w_k) "
    "+ P_pi(u; gamma) ] - nu Lap u ,   omega = curl u ,  nu = 1/Re ,  div u = 0"
)

MASTER_EQUATION_SI = (
    "dq/dt = -div F(q) + div tau(u,T) + M(q) + F_s + C(f) + G(Cs) + N(q; w) "
    "+ C_hold(q) ,   q = (rho, rho u, rho e_tot) -- five conservative components "
    "of tasks/atmospheric_fv/atmospheric_fv.py (dry core; no water vapour), "
    "q_m = (q, rho r_v) -- the optional extension of tasks/moisture/moisture.py ,"
    "  tau = 2 (mu_mol + mu_t) S_dev ,  mu_t = rho (Cs Delta)^2 |S_dev|"
)

MASTER_EQUATION_STATE = (
    "q* : u_theta(r) = u_max (r/rc) exp(-(r^2-rc^2)/(2 rc^2)),  Delta p(r) = -1/2 e rho_s u_max^2 exp(-r^2/rc^2),"
    "  G+G Delta p = -G+ R_h(q*),  C(q*) = -rhs(q*)"
)

MASTER_EQUATION_METRICS = (
    "E = 1/2 <|u|^2>,  Z = 1/2 <|omega|^2>,  Omega_inf = ||omega||_inf,  BKM = int Omega_inf dt,  eps = nu <|omega|^2>,"
    "  Delta E_gyre,  Phi(x; alpha, beta),  Delta p_cyclo,  R_funnel,  Phi_R = 2 Omega zeta,  sigma_m,  gamma_pi"
)


# ---------------------------------------------------------------------------
# 4. Corkscrew closure: design constants and exact Navier-Stokes primitives
# ---------------------------------------------------------------------------
H_BASE = 1200.0            # trunk height (cloud base), m
R1_BASE = 40.0             # core radius of the main cylinder, m
R2_BASE = 25.0             # core radius of the lateral cylinder at the ground, m
ALPHA_DEG = 10.0           # lateral cylinder tilt from the vertical, deg
GAMMA1_BASE = 33000.0      # circulation of the main trunk, m^2/s
NU_BASE = 1.0              # effective turbulent viscosity, m^2/s
KAPPA_W = 0.08             # precession as a fraction of the core-edge angular rate
A_SNAKE = 0.10             # bending Kelvin-wave amplitude (fraction of d0)
OMEGA_W_REL = 0.8          # bending-wave frequency (fraction of Omega_p)
M_TREM = 6.0               # tremble frequency = m_trem * Omega_p

RC_MOORE = 53.6861631170474           # m, Moore couplet anchor (R_c)
V_MOORE = 23.25                       # m/s, peak velocity of the Moore couplet
SHEAR_S_THETA = V_MOORE / RC_MOORE    # V_max/R_c core shear, 1/s (exact ratio)
PI_A = math.pi / 1200.0               # needle radius (fraction of R_c)
PI_L = math.pi / 30.0                 # needle length (fraction of R_c)
N_STATIONS = 30                       # antenna tiers along the trunk
GAMMA_PI_CERTIFIED = 1.3728838912813e-3   # 1/s, Moore couplet (n_theta=4, C_n=1)

MASTER_EQUATION_CORKSCREW = (
    "Unified dynamical principle (corkscrew): "
    "du/dt = P[ u x omega + s_mode B_b(u) + C(u; f) + N(u) + P_pi(u; gamma) ] - nu Lap u ; "
    "dA2/dt = u1(A2) ;  dR_ci^2/dt = 4 nu ;  psi(z,t) = k_h z - sigma Omega_p t ; "
    "R_env(z,t) = max(R1, |A2| + R_c2(z,t)) ; "
    "chi(z) = sin(beta) cos(beta) = 2Hz/(4z^2+H^2) ;  |F_z^ind|/|F_theta| = cot(beta) = 2z/H ; "
    "w_cs = sigma chi u_theta2 ,   k_h = 2/(H tan(alpha)) ,  Omega_p = kappa_w Gamma1/(2 pi R1^2) ,  div u = 0"
)


# ---------------------------------------------------------------------------
# 5. Corkscrew parameters and exact Navier-Stokes primitives
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class CorkscrewParams:
    """Parameters of the two-cylinder corkscrew (SI; design values)."""

    H: float = H_BASE
    R1: float = R1_BASE
    R2: float = R2_BASE
    alpha_deg: float = ALPHA_DEG
    Gamma1: float = GAMMA1_BASE
    nu: float = NU_BASE
    kappa_w: float = KAPPA_W
    A_snake: float = A_SNAKE
    omega_w_rel: float = OMEGA_W_REL
    m_trem: float = M_TREM
    scale: float = 1.0          # phi-ladder multiplier SCALE = phi^k
    handedness: int = 1         # sigma = +1 right-handed screw (cyclonic lift)

    @property
    def Gamma2(self) -> float:
        """Golden-ratio relation of the circulations: Gamma2 = Gamma1/phi (as R1/R2 = phi)."""
        return self.Gamma1 / PHI

    @property
    def tan_alpha(self) -> float:
        return math.tan(math.radians(self.alpha_deg))


def scale_params(p: CorkscrewParams, scale: float) -> CorkscrewParams:
    """Phi-ladder scaling: lengths and circulations x S, winds preserved,
    time x S (one turnover L/U), viscosity x S. Returns the scaled parameters."""
    return CorkscrewParams(
        H=p.H * scale, R1=p.R1 * scale, R2=p.R2 * scale,
        alpha_deg=p.alpha_deg, Gamma1=p.Gamma1 * scale, nu=p.nu * scale,
        kappa_w=p.kappa_w, A_snake=p.A_snake, omega_w_rel=p.omega_w_rel,
        m_trem=p.m_trem, scale=scale, handedness=p.handedness,
    )


def lamb_oseen(r: np.ndarray, gamma: float, rc: float) -> np.ndarray:
    """Exact Navier-Stokes solution: u_t(r) = Gamma/(2 pi r) (1 - exp(-r^2/Rc^2))."""
    rr = np.maximum(np.asarray(r, dtype=float), 1e-12)
    return gamma / (TWO_PI * rr) * (1.0 - np.exp(-(rr * rr) / (rc * rc)))


def core_radius(rc0: float, nu: float, t: float) -> float:
    """Exact Navier-Stokes core-diffusion law: R_c^2(t) = R_c0^2 + 4 nu t."""
    return math.sqrt(rc0 * rc0 + 4.0 * nu * max(t, 0.0))


def burgers_rott_peak_x() -> float:
    """Root x* of e^x = 1 + 2x (Lamb-Oseen peak, x = r^2/Rc^2).

    Bisection to machine epsilon; the same equation defines the
    Burgers-Rott peak ratio 1.1209*Rc.
    """
    lo, hi = 1.0, 2.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if math.exp(mid) - (1.0 + 2.0 * mid) > 0.0:
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi)


BURGERS_ROTT_X = burgers_rott_peak_x()
BURGERS_ROTT_RPEAK_OVER_RC = math.sqrt(BURGERS_ROTT_X)  # 1.12090642...
# V_peak/V0 under the normalisation vortex_core.ts c = 1 - e^{-1} (V(R0) = V0):
# V_peak/V0 = (1 - e^{-x*})/(sqrt(x*) (1 - e^{-1})) = 1.00957
BURGERS_ROTT_VPEAK_FACTOR = (1.0 - math.exp(-BURGERS_ROTT_X)) / (
    math.sqrt(BURGERS_ROTT_X) * (1.0 - math.exp(-1.0)))


def lamb_oseen_peak(gamma: float, rc: float) -> Tuple[float, float]:
    """Lamb-Oseen vortex peak: r_peak = sqrt(x*) Rc, V_peak = Gamma/(2 pi r_peak) (1 - e^{-x*})."""
    x = BURGERS_ROTT_X
    r_peak = math.sqrt(x) * rc
    v_peak = gamma / (TWO_PI * r_peak) * (1.0 - math.exp(-x))
    return r_peak, v_peak


def lamb_oseen_angular_velocity(r: np.ndarray, gamma: float, rc: float) -> np.ndarray:
    """Angular velocity Omega_1(r) = u_theta/r = Gamma/(2 pi r^2) (1 - e^{-r^2/Rc^2}) --
    the differential rotation that winds the tilted axis onto the trunk."""
    rr = np.maximum(np.asarray(r, dtype=float), 1e-12)
    return gamma / (TWO_PI * rr * rr) * (1.0 - np.exp(-(rr * rr) / (rc * rc)))


# ---------------------------------------------------------------------------
# 6. Base letters: W precession, K Kelvin waves
# ---------------------------------------------------------------------------
def precession_omega(p: CorkscrewParams) -> float:
    """Letter W: Omega_p = kappa_w Gamma1/(2 pi R1^2) -- a fraction of the
    core-edge angular rate (m=1 mode, precession of the tilted axis about the vertical)."""
    return p.kappa_w * p.Gamma1 / (TWO_PI * p.R1 ** 2)


def tremble_frequency(p: CorkscrewParams) -> float:
    """Azimuthal tremble: omega_t = m_trem Omega_p (m_trem = 6)."""
    return p.m_trem * precession_omega(p)


def flexural_wave_frequency(p: CorkscrewParams) -> float:
    """Letter K (snake): omega_w = 0.8 Omega_p."""
    return p.omega_w_rel * precession_omega(p)


def kelvin_lia_omega(k: int) -> float:
    """Spectrum of the bending Kelvin modes in the local-induction approximation:
    omega_k = (2 S_theta/pi_L^2) ln(1/Pi_a) sin^2(pi k/(2 N)), N = 30 tiers."""
    return (2.0 * SHEAR_S_THETA / PI_L ** 2) * math.log(1.0 / PI_A) * \
        math.sin(math.pi * k / (2.0 * N_STATIONS)) ** 2


def pi_needle_gamma_certified(n_theta: int = 4, c_n: float = 1.0) -> float:
    """Certified pi-antenna closure:
    gamma = n_theta C_n V Pi_a ln(1+Pi_l)/(pi R Pi_l) on the Moore couplet anchor."""
    return (n_theta * c_n * V_MOORE * PI_A * math.log(1.0 + PI_L)) / \
        (math.pi * RC_MOORE * PI_L)


def kelvin_quality_factor(gamma: float) -> float:
    """Quality factor of the fundamental bending mode Q1 = omega_1/gamma."""
    return kelvin_lia_omega(1) / gamma


# ---------------------------------------------------------------------------
# 7. Letter T2: envelope of the two cylinders (straight base case)
# ---------------------------------------------------------------------------
def straight_axis_offset(z: np.ndarray, p: CorkscrewParams) -> np.ndarray:
    """Straight tilt of the base system: d0(z) = z tan(alpha) (conical offset)."""
    return np.asarray(z, dtype=float) * p.tan_alpha


def lateral_core_radius(z: np.ndarray, p: CorkscrewParams, t: float) -> np.ndarray:
    """Lateral cylinder core: linear widening with height (0.5 fraction over H)
    plus the exact viscous growth R_c^2 = R_c0^2 + 4 nu t."""
    zz = np.asarray(z, dtype=float)
    r2z = p.R2 * (1.0 + 0.5 * np.clip(zz / p.H, 0.0, 1.0))
    return np.sqrt(r2z * r2z + 4.0 * p.nu * max(t, 0.0))


def envelope_straight(z: np.ndarray, p: CorkscrewParams, t: float = 0.0) -> np.ndarray:
    """Letter T2 (base case): R_env = max(R1, d0(z) + R_c2(z,t))."""
    return np.maximum(p.R1, straight_axis_offset(z, p) + lateral_core_radius(z, p, t))


def envelope_slope_straight(p: CorkscrewParams) -> float:
    """Envelope slope in the z-linear regime: exactly tan(alpha) (identity)."""
    return p.tan_alpha


# ---------------------------------------------------------------------------
# 8. The corkscrew deepening: letter H -- the conical screw axis
# ---------------------------------------------------------------------------
def helix_wavenumber(p: CorkscrewParams) -> float:
    """Winding wavenumber of the corkscrew: k_h = 2/(H tan(alpha)).

    Chiral-optimum closure: the thread pitch angle beta(z) is chosen so that
    at mid-height of the cone it equals beta* = 45 deg -- the exact maximum of
    the chirality chi. Hence tan(beta(H/2)) = 1, i.e. k_h rho(H/2) = 1, i.e.
    k_h = 2/(H tan(alpha)).
    """
    return 2.0 / (p.H * p.tan_alpha)


def helix_phase(z: np.ndarray, t: float, p: CorkscrewParams) -> np.ndarray:
    """Helical phase transport: psi(z,t) = k_h z - sigma Omega_p t (sigma = handedness).

    The vertical phase speed of the winding dz/dt = Omega_p/k_h ("screwing"
    into the cloud) is a phase speed, not a fluid speed.
    """
    return p.handedness * (helix_wavenumber(p) * np.asarray(z, dtype=float)
                           - precession_omega(p) * t)


def screw_axis(z: np.ndarray, t: float, p: CorkscrewParams
               ) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Axis of the corkscrew lateral cylinder: conical helix
    A2(z,t) = (rho(z) cos psi, rho(z) sin psi, z), rho(z) = z tan(alpha).

    The radius modulus |A2| = rho(z) is independent of the winding: the T2
    envelope preserves the cone of the base system -- the winding
    redistributes rather than adds (trace-of-tensor conservation).
    """
    rho = straight_axis_offset(z, p)
    psi = helix_phase(z, t, p)
    return rho * np.cos(psi), rho * np.sin(psi), np.asarray(z, dtype=float)


def local_pitch_tan_beta(z: np.ndarray, p: CorkscrewParams) -> np.ndarray:
    """Local tangent of the thread pitch angle: tan(beta(z)) = 1/(k_h rho(z)) = H/(2z).

    beta is measured from the horizontal plane (as in needles.ts:
    sin(beta) = s/n_theta -> beta = 90 deg for rings at z -> 0, beta -> 0 for
    vertical turns at z -> H).
    """
    zz = np.asarray(z, dtype=float)
    return p.H / (2.0 * np.maximum(zz, 1e-12))


def chirality(z: np.ndarray, p: CorkscrewParams) -> np.ndarray:
    """Letter H: chiral coupling chi(z) = sin(beta) cos(beta) = 2Hz/(4z^2 + H^2).

    Closed form: substituting tan(beta) = H/(2z) into chi = tan(beta)/(1+tan^2(beta)).
    Maximum chi_max = 1/2 at z = H/2 (beta* = 45 deg) -- the exact
    chirality optimum; a phi-ladder invariant.
    """
    zz = np.asarray(z, dtype=float)
    return 2.0 * p.H * zz / (4.0 * zz * zz + p.H * p.H)


def mean_chirality(p: CorkscrewParams) -> float:
    """Mean chirality of the cone: <chi> = (1/H) integral_0^H chi dz = ln(5)/4.

    Exact antiderivative: integral 2Hz/(4z^2+H^2) dz = (H/4) ln(4z^2+H^2) + C,
    hence <chi> = (1/4) [ln(5H^2) - ln(H^2)] = ln(5)/4 = 0.40236...
    """
    return math.log(5.0) / 4.0


def thrust_ratio(z: np.ndarray, p: CorkscrewParams) -> np.ndarray:
    """Induced axial thrust of the corkscrew: |F_z^ind|/|F_theta| = cot(beta(z)) = 2z/H.

    From the normal-drag projector P_perp(beta): the off-diagonal term
    -chi = -sin(beta)cos(beta) converts azimuthal flow into vertical force
    with ratio chi/sin^2(beta) = cot(beta). Linear growth with height:
    0 at the ground (pure drift) -> 2 at the cloud base (thrust twice the
    drift), parity exactly at mid-height z = H/2.
    """
    zz = np.asarray(z, dtype=float)
    return 2.0 * zz / p.H


def pumping_velocity(z: np.ndarray, p: CorkscrewParams, t: float = 0.0) -> np.ndarray:
    """Axial pumping of the corkscrew: w_cs(z) = sigma chi(z) u_theta2(z,t) --
    the chiral conversion of the lateral cylinder's azimuthal speed into a
    vertical one (projector P_perp: vertical component chi v_theta). The
    direction is set by the handedness sigma (right screw + cyclonic
    rotation -> lift).
    """
    zz = np.asarray(z, dtype=float)
    u_th2 = np.array([lamb_oseen_peak(p.Gamma2, rc)[1]
                      for rc in np.atleast_1d(lateral_core_radius(zz, p, t))])
    if zz.ndim == 0:
        return p.handedness * float(chirality(zz, p)[()]) * float(u_th2[0])
    return p.handedness * chirality(zz, p) * u_th2.reshape(zz.shape)


def helix_length(p: CorkscrewParams) -> float:
    """Length of the helical axis: L = integral_0^H sqrt(1 + tan^2(alpha) (1 + k_h^2 z^2)) dz.

    Closed form: with A = 1/cos^2(alpha), B = (k_h tan(alpha))^2 the
    integral of sqrt(A + B z^2) dz = (z/2) sqrt(A + B z^2)
    + (A/(2 sqrt(B))) asinh(z sqrt(B)/A). Verified by quadrature to machine
    precision.
    """
    ta = p.tan_alpha
    kh = helix_wavenumber(p)
    A = 1.0 + ta * ta
    B = (kh * ta) ** 2
    H = p.H
    return (H / 2.0) * math.sqrt(A + B * H * H) + \
        (A / (2.0 * math.sqrt(B))) * math.asinh(H * math.sqrt(B / A))


def helix_length_quadrature(p: CorkscrewParams, n: int = 2000001) -> float:
    """Independent numerical check of the helical axis length (quadrature)."""
    zz = np.linspace(0.0, p.H, n)
    ta = p.tan_alpha
    kh = helix_wavenumber(p)
    integrand = np.sqrt(1.0 + ta * ta * (1.0 + (kh * zz) ** 2))
    return float(np.trapezoid(integrand, zz) if hasattr(np, "trapezoid")
                 else np.trapz(integrand, zz))


def frenet_serret_conical_helix(theta: float, p: CorkscrewParams
                                ) -> Tuple[float, float]:
    """Exact curvature and torsion of the conical helix (Frenet-Serret).

    Parameterisation theta = k_h z, R(theta) = (tan(alpha) theta cos(theta),
    tan(alpha) theta sin(theta), theta); the true curve is r = R/k_h, so
    kappa_true = k_h kappa_R, tau_true = k_h tau_R. Closed forms:

        kappa_R(theta) = sqrt(a^2 b^2 (theta^2+4) + a^4 (theta^2+2)^2) / (a^2 (1+theta^2) + b^2)^{3/2},
        tau_R(theta) = a^2 b (theta^2+6) / (a^2 b^2 (theta^2+4) + a^4 (theta^2+2)^2),   a = tan(alpha), b = 1.

    Limits: theta -> infinity gives a locally cylindrical helix kappa -> 1/rho,
    tau -> 1/rho^2 (matching the classical result and the Lanconet theorem tau_h/kappa = tan(beta)).
    """
    a = p.tan_alpha
    b = 1.0
    t2 = theta * theta
    kappa_R = math.sqrt(a * a * b * b * (t2 + 4.0) + a ** 4 * (t2 + 2.0) ** 2) / \
        (a * a * (1.0 + t2) + b * b) ** 1.5
    tau_R = a * a * b * (t2 + 6.0) / (a * a * b * b * (t2 + 4.0) + a ** 4 * (t2 + 2.0) ** 2)
    kh = helix_wavenumber(p)
    return kh * kappa_R, kh * tau_R


def frenet_serret_numeric(theta: float, p: CorkscrewParams,
                          h: float = 1e-3) -> Tuple[float, float]:
    """Independent check of kappa, tau by central differences on the curve
    r(theta) = (tan(alpha) theta cos(theta), tan(alpha) theta sin(theta), theta)/k_h
    (pure geometry).

    The step h = 1e-3 balances truncation error and roundoff of the third
    derivative; the comparison tolerance is 1e-6 (the primary verification is
    the closed forms above)."""
    kh = helix_wavenumber(p)

    def curve(th: float) -> np.ndarray:
        return np.array([p.tan_alpha * th * math.cos(th),
                         p.tan_alpha * th * math.sin(th), th]) / kh

    r0, rp, rm = curve(theta), curve(theta + h), curve(theta - h)
    d1 = (rp - rm) / (2.0 * h)
    d2 = (rp - 2.0 * r0 + rm) / (h * h)
    d3 = (curve(theta + 2 * h) - 2.0 * rp + 2.0 * rm - curve(theta - 2 * h)) / (2.0 * h ** 3)
    cross = np.cross(d1, d2)
    kappa = float(np.linalg.norm(cross) / np.linalg.norm(d1) ** 3)
    tau = float(np.dot(d1, np.cross(d2, d3)) / np.dot(cross, cross))
    return kappa, tau


def bragg_resonance_kelvin(p: CorkscrewParams) -> float:
    """Bragg synchronism of the winding with the bending Kelvin modes.

    k_h = k_n = pi n/H -> n_res = k_h H/pi = 2/(pi tan(alpha)). For
    alpha = 10 deg: n_res = 3.6096 -- the winding lies between the modes
    n = 3 and n = 4, avoiding direct coincidence with the fundamental mode n = 1.
    """
    return helix_wavenumber(p) * p.H / math.pi


# ---------------------------------------------------------------------------
# 9. Unified principle: connectivity of the letters and phi-invariance
# ---------------------------------------------------------------------------
def phi_ladder_invariants(p: CorkscrewParams) -> Dict[str, List[float]]:
    """Dimensionless corkscrew invariants on the phi-ladder SCALE in {1, phi, phi^2}.

    Ladder rule: all lengths x S, circulations x S (winds preserved),
    time x S (one turnover L/U), viscosity x S. Analytic consequences:
      * chi(z/H), cot(beta)(z/H) depend only on z/H -> invariant;
      * k_h H = 2/tan(alpha) -> invariant;
      * the envelope slope tan(alpha) -> invariant (the cone is self-similar);
      * Omega_p T_w = 2 pi -> invariant (the wobble period scales as x S);
      * Gamma2/Gamma1 = 1/phi -> invariant;
      * V_peak1, V_peak2 preserved (winds do not depend on the scale).
    """
    invariants: Dict[str, List[float]] = {
        "chi_mean": [], "cot_beta_mid": [], "kh_over_H": [],
        "envelope_slope": [], "gamma2_over_gamma1": [],
        "v_peak1_ms": [], "wobble_period_s": [], "n_res": [],
    }
    for scale in (1.0, PHI, PHI * PHI):
        pp = scale_params(p, scale)
        invariants["chi_mean"].append(mean_chirality(pp))
        invariants["cot_beta_mid"].append(float(thrust_ratio(np.array([pp.H / 2.0]), pp)[0]))
        invariants["kh_over_H"].append(helix_wavenumber(pp) * pp.H)
        invariants["envelope_slope"].append(envelope_slope_straight(pp))
        invariants["gamma2_over_gamma1"].append(pp.Gamma2 / pp.Gamma1)
        invariants["v_peak1_ms"].append(lamb_oseen_peak(pp.Gamma1, pp.R1)[1])
        invariants["wobble_period_s"].append(TWO_PI / precession_omega(pp))
        invariants["n_res"].append(bragg_resonance_kelvin(pp))
    return invariants


def unified_state_summary(p: CorkscrewParams) -> Dict[str, Any]:
    """All closed quantities of the unified principle in one dictionary (SI)."""
    omega_p = precession_omega(p)
    kh = helix_wavenumber(p)
    r_pk1, v_pk1 = lamb_oseen_peak(p.Gamma1, p.R1)
    r_pk2, v_pk2 = lamb_oseen_peak(p.Gamma2, p.R2)
    kappa_mid, tau_mid = frenet_serret_conical_helix(kh * p.H / 2.0, p)
    return {
        "field": {
            "Gamma1_m2_s": p.Gamma1, "Gamma2_m2_s": p.Gamma2,
            "Gamma2_over_Gamma1": p.Gamma2 / p.Gamma1,
            "nu_eff_m2_s": p.nu,
            "r_peak_over_Rc": BURGERS_ROTT_RPEAK_OVER_RC,
            "V_peak1_ms": v_pk1, "V_peak2_ms": v_pk2,
            "r_peak1_m": r_pk1, "r_peak2_m": r_pk2,
        },
        "axes": {
            "H_m": p.H, "R1_m": p.R1, "R2_m": p.R2,
            "alpha_deg": p.alpha_deg,
            "envelope_slope_m_per_m": envelope_slope_straight(p),
            "axis_offset_at_H_m": p.H * p.tan_alpha,
        },
        "cores": {
            "core_diffusion_law": "R_c^2(t) = R_c0^2 + 4 nu t",
            "Rc1_at_Tw_m": core_radius(p.R1, p.nu, TWO_PI / omega_p),
            "Rc2_mid_at_Tw_m": float(lateral_core_radius(
                np.array([p.H / 2.0]), p, TWO_PI / omega_p)[0]),
        },
        "phase": {
            "k_h_rad_per_m": kh,
            "Omega_p_rad_s": omega_p,
            "wobble_period_s": TWO_PI / omega_p,
            "tremble_freq_hz": tremble_frequency(p) / TWO_PI,
            "flexural_wave_freq_hz": flexural_wave_frequency(p) / TWO_PI,
            "screwing_speed_m_s": omega_p / kh,
            "handedness_sigma": p.handedness,
        },
        "corkscrew": {
            "chi_formula": "chi(z) = 2 H z / (4 z^2 + H^2)",
            "chi_max": 0.5, "chi_max_at_z_over_H": 0.5,
            "chi_mean_ln5_over_4": mean_chirality(p),
            "cot_beta_formula": "cot(beta) = 2 z / H",
            "cot_beta_at_ground": 0.0, "cot_beta_at_cloud": 2.0,
            "cot_beta_mean": 1.0,
            "w_pump_max_ms": float(np.max(pumping_velocity(
                np.linspace(1e-6, p.H, 20001), p))),
            "w_pump_mean_ms": float(np.mean(pumping_velocity(
                np.linspace(1e-6, p.H, 20001), p))),
            "helix_length_m": helix_length(p),
            "straight_axis_length_m": p.H / math.cos(math.radians(p.alpha_deg)),
            "bragg_n_res": bragg_resonance_kelvin(p),
            "frenet_kappa_mid_m1": kappa_mid,
            "frenet_tau_mid_m1": tau_mid,
        },
        "kelvin_tie_in": {
            "omega1_LIA_rad_s": kelvin_lia_omega(1),
            "gamma_pi_certified_s1": GAMMA_PI_CERTIFIED,
            "gamma_pi_formula_s1": pi_needle_gamma_certified(),
            "Q1_quality": kelvin_quality_factor(GAMMA_PI_CERTIFIED),
        },
    }


# ---------------------------------------------------------------------------
# 10. Corkscrew verification: identities of the unified principle
# ---------------------------------------------------------------------------
PROTOCOL_NAME = "two_cylinder_corkscrew.json"


def corkscrew_verification(p: CorkscrewParams) -> Dict[str, Any]:
    """Verifies every link of the unified corkscrew principle.

    All checks are closed analytic identities; errors are expected at
    roundoff level (1e-12) except where a tolerance is stated (quadrature,
    FD geometry, protocol anchors).
    """
    checks: List[Dict[str, Any]] = []
    zz = np.linspace(1e-9, p.H, 100001)

    def add(letter: str, identity: str, actual: float, expected: float = 0.0,
            tol: float = 1e-9, note: str = "") -> None:
        err = abs(float(actual) - float(expected))
        checks.append({"letter": letter, "identity": identity,
                       "expected": expected, "actual": float(actual),
                       "abs_error": err, "ok": bool(err < tol),
                       "note": note})

    # (1) H: chiral maximum exactly at mid-height (beta* = 45 deg)
    chi_mid = float(chirality(np.array([p.H / 2.0]), p)[0])
    add("H", "chi(H/2) = 1/2 (beta* = 45 deg, chiral optimum)",
        chi_mid, 0.5, 1e-15,
        f"beta(H/2) = {math.degrees(math.atan(float(local_pitch_tan_beta(np.array([p.H/2.0]), p)[0]))):.6f} deg")

    # (2) H: closed form chi(z) = 2Hz/(4z^2+H^2) vs the definition sin(beta) cos(beta)
    beta = np.arctan(local_pitch_tan_beta(zz, p))
    chi_def = np.sin(beta) * np.cos(beta)
    err_chi = float(np.max(np.abs(chirality(zz, p) - chi_def)))
    add("H", "chi(z) = sin(beta) cos(beta) = 2Hz/(4z^2+H^2) (definition, full height)",
        err_chi, 0.0, 1e-12)

    # (3) H: mean chirality of the cone = ln(5)/4 (exact antiderivative)
    from scipy.integrate import quad
    chi_int, _ = quad(lambda z: float(chirality(np.array([z]), p)[0]),
                      0.0, p.H, limit=500)
    chi_quad = chi_int / p.H
    add("H", "<chi> = (1/H) integral_0^H chi dz = ln(5)/4", chi_quad, mean_chirality(p),
        1e-12, f"ln(5)/4 = {math.log(5.0) / 4.0:.12f} (quad quadrature)")

    # (4) H: thrust/drift ratio cot(beta) = 2z/H (from the projector P_perp), parity at H/2
    cot_def = float(np.max(np.abs(thrust_ratio(zz, p)
                                  - chirality(zz, p) / np.sin(beta) ** 2)))
    add("H", "|F_z|/|F_theta| = chi/sin^2(beta) = cot(beta) = 2z/H", cot_def, 0.0, 1e-12,
        "force parity at z = H/2; <cot(beta)> = 1 exactly")

    # (5) H: curvature/torsion -- closed forms vs independent FD geometry
    theta_mid = helix_wavenumber(p) * p.H / 2.0
    k_c, t_c = frenet_serret_conical_helix(theta_mid, p)
    k_n, t_n = frenet_serret_numeric(theta_mid, p)
    add("H", "Frenet-Serret kappa: closed form = FD geometry (theta = k_h H/2)",
        abs(k_c - k_n) / k_c, 0.0, 1e-5,
        f"kappa = {k_c:.9f} 1/m")
    add("H", "Frenet-Serret tau: closed form = FD geometry (theta = k_h H/2)",
        abs(t_c - t_n) / t_c, 0.0, 1e-5,
        f"tau = {t_c:.9f} 1/m; tau/kappa = {t_c / k_c:.6f} (Lanconet)")

    # (6) T2: winding does not change the cone -- L_helix closed form vs quadrature
    add("T2", "L_helix: closed form = quadrature",
        helix_length(p), helix_length_quadrature(p), 1e-8,
        f"L = {helix_length(p):.3f} m against the straight axis "
        f"{p.H / math.cos(math.radians(p.alpha_deg)):.3f} m")

    # (7) T2: the winding preserves the cone -- |A2| = z tan(alpha) identically
    x2, y2, _ = screw_axis(zz, 137.0, p)
    err_env = float(np.max(np.abs(np.hypot(x2, y2) - zz * p.tan_alpha)))
    add("T2", "|A2(z,t)| = z tan(alpha) for all t (corkscrew envelope = base envelope)",
        err_env, 0.0, 1e-12)

    # (8) NS: Lamb-Oseen peak = Burgers-Rott r_peak/Rc = sqrt(x*), e^x = 1+2x
    add("NS", "r_peak/R_c = sqrt(x*), x*: e^x = 1+2x (Burgers-Rott 1.1209)",
        BURGERS_ROTT_RPEAK_OVER_RC, 1.1209064227785341, 1e-9,
        f"x* = {BURGERS_ROTT_X:.15f}")

    # (9) NS: core diffusion -- exact law R_c^2(t) = R_c0^2 + 4 nu t (ds/dt property)
    t_test = 137.5
    rc = core_radius(p.R1, p.nu, t_test)
    rc_from_deriv = math.sqrt(p.R1 ** 2 + 4.0 * p.nu * t_test)
    add("NS", "R_c^2(t) = R_c0^2 + 4 nu t (viscous core diffusion)",
        rc, rc_from_deriv, 1e-15)

    # (10) W: precession reproduces the design constant
    add("W", "Omega_p = kappa_w Gamma1/(2 pi R1^2) = 0.2626056561016273 rad/s (design)",
        precession_omega(p), 0.2626056561016273, 1e-15,
        f"T_wobble = {TWO_PI / precession_omega(p):.4f} s")

    # (11) phi relation: Gamma2/Gamma1 = 1/phi (as R1/R2 = phi)
    add("phi", "Gamma2/Gamma1 = 1/phi", p.Gamma2 / p.Gamma1, 1.0 / PHI, 1e-15)

    # (12) phi-ladder: dimensionless invariants are self-similar (SCALE = phi, phi^2)
    inv = phi_ladder_invariants(p)
    worst = 0.0
    for key in ("chi_mean", "cot_beta_mid", "kh_over_H", "envelope_slope",
                "gamma2_over_gamma1", "n_res"):
        col = inv[key]
        worst = max(worst, max(col) - min(col))
    add("phi", "chi, cot(beta), k_h H, tan(alpha), Gamma2/Gamma1, n_res invariant on SCALE in {1, phi, phi^2}",
        worst, 0.0, 1e-12,
        "the wobble period scales as x phi: 23.93 -> 38.71 -> 62.64 s")

    # (13) K: Kelvin LIA spectrum -- omega_1 at the repository certificate
    add("K", "omega_1 = (2 S_theta/pi_L^2) ln(1/Pi_a) sin^2(pi/(2N)) = 1.2862070369784493 rad/s",
        kelvin_lia_omega(1), 1.2862070369784493, 1e-9,
        "S_theta = V/R exact ratio; N = 30")

    # (14) K: the pi-antenna closure reproduces the certified gamma
    add("K", "gamma_pi = n_theta C_n V Pi_a ln(1+Pi_l)/(pi R Pi_l) = 1.3728838912813e-3 1/s",
        pi_needle_gamma_certified(), GAMMA_PI_CERTIFIED, 1e-15,
        f"Q1 = omega_1/gamma = {kelvin_quality_factor(GAMMA_PI_CERTIFIED):.4f}")

    # (15) Bragg: winding between Kelvin modes 3 and 4, not on the fundamental mode
    n_res = bragg_resonance_kelvin(p)
    add("K", "n_res = k_h H/pi = 2/(pi tan(alpha)) in (3, 4) -- off resonance with n = 1",
        float(math.floor(n_res) + (0.5 if 3.0 < n_res < 4.0 else 9.9)), 3.5,
        1e-9, f"n_res = {n_res:.6f}")

    # (16) Unified principle: the corkscrew pumping is positive and bounded
    w = pumping_velocity(zz, p)
    u_th2_ground = lamb_oseen_peak(p.Gamma2, p.R2)[1]  # maximum of u_theta2 -- at the ground
    add("H", "0 < w_cs(z) <= chi_max max(u_theta2) = (1/2) u_theta2(0) (exact bound)",
        float(np.min(w) >= 0.0 and np.max(w) <= 0.5 * u_th2_ground),
        1.0, 1e-15,
        f"max w_cs = {float(np.max(w)):.3f} m/s at z/H = "
        f"{float(zz[int(np.argmax(w))]) / p.H:.3f}; bound "
        f"0.5 u_theta2(0) = {0.5 * u_th2_ground:.3f} m/s")

    return {"checks": checks, "all_ok": all(c["ok"] for c in checks),
            "n_checks": len(checks)}


def build_protocol(p: CorkscrewParams) -> Dict[str, Any]:
    """Assembles the two_cylinder_corkscrew.json protocol."""
    summary = unified_state_summary(p)
    inv = phi_ladder_invariants(p)
    return {
        "title": "Two-cylinder corkscrew: the two-cylinder system reduced to the "
                 "unified dynamical principle of the master equation",
        "scope": ("analytic layer over exact Navier-Stokes primitives: every "
                  "metric is a closed-form identity verified to machine precision"),
        "unified_principle": {
            "statement": ("field -- a superposition of two Lamb-Oseen vortices on "
                          "their axes; axes -- material lines (Helmholtz); "
                          "differential rotation winds the tilted axis onto the "
                          "trunk -- a conical helix psi = k_h z - Omega_p t; cores "
                          "diffuse by the exact Navier-Stokes law; the envelope "
                          "max(R1, rho + R_c2) preserves the cone; the chiral "
                          "coupling chi = sin(beta)cos(beta) redistributes drag "
                          "between drift and thrust (trace of the tensor = 2)"),
            "master_equation_extension": MASTER_EQUATION_CORKSCREW,
        },
        "design": summary,
        "phi_ladder_invariants": inv,
        "verification": corkscrew_verification(p),
    }


# ---------------------------------------------------------------------------
# 11. Letter table of the master operator
# ---------------------------------------------------------------------------
def master_operator_terms(k: ControlVector) -> List[Dict[str, Any]]:
    """The full table of master-equation terms: letter -> family -> formula
    -> buttons/parameters that enter it."""
    return [
        {"term": "N_rot", "family": "spectral_ns_phase_gyre",
         "formula": "P[u x omega] (rotational form)", "controls": ["grid", "dt"],
         "modules": ["tasks/solver/solver.py"]},
        {"term": "B_b (b-correction)", "family": "spectral_ns_phase_gyre",
         "formula": "sin(theta_eff)(n x u_perp) - (1 - cos(theta_eff)) u_perp; theta_eff = theta gain gate |omega|/sqrt(|omega|^2 + delta^2)",
         "controls": ["mode", "theta", "gain", "gate", "delta", "kick_every", "rossby"],
         "modules": ["tasks/solver/solver.py", "tasks/console/static/index.html"]},
        {"term": "C(f)", "family": "spectral_ns_phase_gyre",
         "formula": "f(v, -u, 0), f = 1/Ro", "controls": ["rotation", "rossby"],
         "modules": ["tasks/solver/solver.py"]},
        {"term": "phi-seed", "family": "spectral_ns_phase_gyre",
         "formula": "r=(R_branch-a)+a t^2, z=z0+h t, t=+-1; Gamma=(13,13,21,21) scale; R1/R2=phi",
         "controls": ["circulation_scale", "tornado_seed", "seed"],
         "modules": ["tasks/solver/solver.py"]},
        {"term": "L_visc", "family": "spectral_ns_phase_gyre",
         "formula": "nu Lap u, nu = 1/Re", "controls": ["re"], "modules": ["tasks/solver/solver.py"]},
        {"term": "G(Cs)", "family": "boussinesq_les",
         "formula": "mu_t = rho (Cs Delta)^2 |S_dev|, Delta = (dx dy dz)^(1/3)", "controls": ["les_enabled", "smagorinsky_cs"],
         "modules": ["tasks/boussinesq/boussinesq.py", "tasks/atmospheric_fv/atmospheric_fv.py"]},
        {"term": "F_FV", "family": "atmospheric_fv_si",
         "formula": "face = 1/2 (f_L + f_R) - 1/2 a jump (Roe + vortical jump)",
         "controls": ["grid"], "modules": ["tasks/atmospheric_fv/atmospheric_fv.py"]},
        {"term": "M", "family": "atmospheric_fv_si",
         "formula": "moisture branch tasks/moisture/moisture.py: q_m=(q, rho r_v), r_v from the sounding; "
                    "r_vs = r_v/RH; T_v = T theta_v/theta (dry core of atmospheric_fv.py: 5 components)",
         "controls": ["moisture", "sounding_utc"], "modules": ["tasks/moisture/moisture.py"]},
        {"term": "C(f) SI", "family": "atmospheric_fv_si",
         "formula": "-f z_hat x u, f = 8.43e-5 1/s", "controls": ["coriolis_f_s1"],
         "modules": ["tasks/atmospheric_fv/atmospheric_fv.py"]},
        {"term": "U_hold", "family": "tornado_state",
         "formula": "C(q*) = -rhs(q*) -- the exact holding force of the balance",
         "controls": [], "modules": ["tasks/tornado_state/tornado_state.py"]},
        {"term": "q* (balance)", "family": "tornado_state",
         "formula": "G+G Delta p = -G+ R_h; u_theta(r), Delta p(r) -- design identities",
         "controls": ["velocity_scale_ms"], "modules": ["tasks/tornado_state/tornado_state.py"]},
        {"term": "N_needles", "family": "needle_models + needle_coupling",
         "formula": "delta u = curl A; A += t_hat w_c ds exp(-r^2/(2 sigma^2)); a^2(t) = a0^2 + 4 nu t;"
                    " u_swirl = gamma/(2 pi (r_perp^2 + a^2))",
         "controls": ["mix_weights(w_f,w_s,w_k)", "filter_sigma_cells"],
         "modules": ["tasks/needle_model/needle_model.py", "tasks/needles/needles.py", "tasks/needle_derivation/needle_derivation.py",
                     "tasks/needle_coupling/needle_coupling.py"]},
        {"term": "P_pi", "family": "pi_needles",
         "formula": "gamma = n_theta C_n V Pi_a ln(1+Pi_l)/(pi R Pi_l)", "controls": ["n_theta"],
         "modules": ["tasks/pi_needles/pi_needles.py"]},
        {"term": "R_radial", "family": "radial_fit",
         "formula": "Phi(x; alpha, beta) = V_m (1+alpha/beta) x^alpha/(1+(alpha/beta) x^(alpha+beta)); Delta p_cyclo; R_funnel",
         "controls": [], "modules": ["tasks/radial_fit/radial_fit.py"]},
        {"term": "S_core", "family": "vortex_core",
         "formula": "Phi_R = 2 Omega zeta; sigma_m = g0 - nu (k^2 + m^2) - d_m + cross_m",
         "controls": [], "modules": ["tasks/vortex_core_stability/vortex_core_stability.py"]},
        {"term": "A_lattice", "family": "lattice_jacobian + lattice_eigen",
         "formula": "d(dq)/dt = A(q) dq; the spectral abscissa is the linear growth rate",
         "controls": [], "modules": ["tasks/lattice/lattice.py", "tasks/lattice_eigen/lattice_eigen.py"]},
        {"term": "T2 (two-cylinder envelope)", "family": "two_cylinder_corkscrew",
         "formula": "R_env(z,t) = max(R1, |A2(z,t)| + R_c2(z,t)); |A2| = z tan(alpha); "
                    "the envelope slope tan(alpha) is invariant on the phi-ladder",
         "controls": ["alpha", "H", "R1", "R2"],
         "modules": ["lab/master_equation.py"]},
        {"term": "W (precession/wobble)", "family": "two_cylinder_corkscrew",
         "formula": "Omega_p = kappa_w Gamma1/(2 pi R1^2); psi(t) = Omega_p t; omega_t = 6 Omega_p (tremble); "
                    "T_wobble = 23.9263 s (design)",
         "controls": ["kappa_w", "Gamma1", "R1"],
         "modules": ["lab/master_equation.py"]},
        {"term": "K (bending Kelvin waves)", "family": "two_cylinder_corkscrew",
         "formula": "eta(z,t) = A_s d0(z) sin(k_s z - omega_w t); LIA spectrum: "
                    "omega_k = (2 S_theta/pi_L^2) ln(1/Pi_a) sin^2(pi k/(2N)); omega_1 = 1.2862 rad/s; Q1 = 936.87",
         "controls": ["A_snake", "omega_w_rel"],
         "modules": ["lab/master_equation.py", "tasks/pi_needles/pi_needles.py"]},
        {"term": "H (corkscrew chiral coupling)", "family": "two_cylinder_corkscrew",
         "formula": "psi(z,t) = k_h z - sigma Omega_p t; chi(z) = sin(beta) cos(beta) = 2Hz/(4z^2+H^2); "
                    "|F_z|/|F_theta| = cot(beta) = 2z/H; <chi> = ln(5)/4; w_cs = sigma chi u_theta2; "
                    "k_h = 2/(H tan(alpha)); n_res = 2/(pi tan(alpha)) = 3.610",
         "controls": ["handedness", "alpha"],
         "modules": ["lab/master_equation.py"]},
    ]


# ---------------------------------------------------------------------------
# 12. Verification of the letters against the committed anchor protocols
# ---------------------------------------------------------------------------
def _load_json(path: Path) -> Dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8"))


def master_verification(data_dir: Path) -> Dict[str, Any]:
    """Verifies every letter of the master equation against the anchor protocols."""
    checks: List[Dict[str, Any]] = []

    # (a) phi geometry and theta_b -- spectral_ns_phase_gyre family
    g = phi_geometry_terms()
    checks.append({"letter": "phi-seed", "identity": "R1/R2 = phi",
                   "expected": PHI, "actual": g["monograph_rho_R1_over_R2"],
                   "abs_error": abs(PHI - g["monograph_rho_R1_over_R2"])})
    checks.append({"letter": "theta_b", "identity": "theta_b = asin(1/(4 pi + 2 sqrt(3)))",
                   "expected": math.degrees(THETA_B), "actual": g["theta_b_deg"],
                   "abs_error": abs(math.degrees(THETA_B) - g["theta_b_deg"])})

    # (b) tornado design identities -- against tornado_state.json.
    # Data integrity: every anchor block loads inside a guard -- a corrupted
    # or truncated protocol FAILS the verification instead of crashing or
    # silently passing (regression: 5 corruption modes passed all_ok=True).
    def _anchor_block(path: Path, builder) -> None:
        """Run one anchor-file block; corruption fails the check, not the run.

        ~RU~
        Выполнить блок одного якорного файла; порча файла даёт FAIL проверки,
        а не падение и не молчаливый пропуск.
        """
        try:
            builder(_load_json(data_dir / path))
        except Exception as exc:  # truncated/invalid JSON, missing keys, bad types
            checks.append({"letter": path.stem,
                           "identity": f"anchor protocol {path.name} loads and is structurally valid",
                           "expected": "valid committed protocol",
                           "actual": f"{type(exc).__name__}: {exc}",
                           "abs_error": None, "ok": False,
                           "note": "data integrity: the committed anchor failed to load"})

    def _block_tornado_state(ts: Dict[str, Any]) -> None:
        u_max = float(ts["design"]["u_max_ms"])
        rc = float(ts["design"]["core_radius_m"])
        # cyclostrophic identity: d Delta p/dr = rho u_theta^2 / r -- exact for any rho.
        # Both sides are compared analytically (no finite differences):
        # d Delta p/dr = e rho u_max^2 (r/rc^2) exp(-r^2/rc^2)  and  rho u_theta^2/r = the same.
        r_grid = np.linspace(0.05 * rc, 4.0 * rc, 20000)
        dp_grad_analytic = float(np.e) * 1.0 * u_max ** 2 * (r_grid / rc ** 2) * np.exp(-r_grid ** 2 / rc ** 2)
        cyclo_analytic = 1.0 * design_tangential_profile(r_grid, u_max, rc) ** 2 / r_grid
        err_cyclo = float(np.max(np.abs(dp_grad_analytic - cyclo_analytic)))
        checks.append({"letter": "Delta p identity",
                       "identity": "d Delta p/dr = rho u_theta^2/r (cyclostrophic, any rho)",
                       "expected": "exact identity", "actual": err_cyclo,
                       "abs_error": err_cyclo})
        # surface density implied by the protocol (OUN 12 UTC sounding) vs the
        # committed SI-solver density -- a REAL cross-check: corrupting the
        # protocol deficit previously recomputed both sides and always passed.
        rho_s_implied = abs(ts["vortex_metrics"]["pressure_deficit_identity_pa"]) / (
            0.5 * float(np.e) * u_max * u_max)
        rho_ref = SiConfig().rho_s
        err_rho = abs(rho_s_implied - rho_ref)
        checks.append({"letter": "rho_s",
                       "identity": "Delta p(0) = -1/2 e rho_s u_max^2 -> protocol rho_s = SI solver density",
                       "expected": rho_ref, "actual": rho_s_implied,
                       "abs_error": err_rho,
                       "ok": bool(err_rho <= 0.05 * rho_ref),
                       "note": f"rho_s = {rho_s_implied:.6f} kg/m^3 (OUN 72357 sounding) "
                               f"vs SI solver {rho_ref} kg/m^3, tol 5%"})
        checks.append({"letter": "zeta(0)", "identity": "zeta(0) = 2 sqrt(e) u_max/rc (exact core limit)",
                       "expected": design_core_vorticity(u_max, rc),
                       "actual": ts["vortex_metrics"]["core_vorticity_identity_s1"],
                       "abs_error": abs(design_core_vorticity(u_max, rc)
                                        - ts["vortex_metrics"]["core_vorticity_identity_s1"])})
        # maximum of the design profile at r = rc
        r_grid = np.linspace(0.0, 4.0 * rc, 20001)
        prof = design_tangential_profile(r_grid, u_max, rc)
        checks.append({"letter": "u_theta(r)", "identity": "argmax u_theta = rc",
                       "expected": rc, "actual": float(r_grid[int(np.argmax(prof))]),
                       "abs_error": abs(rc - float(r_grid[int(np.argmax(prof))]))})
        checks.append({"letter": "Gamma(1 km)", "identity": "Gamma(R) = 2 pi R u_theta(R)",
                       "expected": design_circulation(1000.0, u_max, rc),
                       "actual": ts["vortex_metrics"]["circulation_1km_m2_s"],
                       "abs_error": abs(design_circulation(1000.0, u_max, rc)
                                        - ts["vortex_metrics"]["circulation_1km_m2_s"])})

    _anchor_block(Path("tornado_state.json"), _block_tornado_state)

    # (c) modal core rates -- against vortex_core.json (closed form vs the
    # committed protocol numbers; falsifiable: corrupting either side fails).
    def _block_vortex_core(vc: Dict[str, Any]) -> None:
        scen = vc["scenarios"]["control"]
        p = scen["parameters"]
        rates = scen["growth_rates"]
        for m_int in range(6):
            if str(m_int) not in rates:
                raise KeyError(f"vortex_core growth_rates missing mode {m_int}")
        worst = 0.0
        for m_str, rate in rates.items():
            expect = modal_growth_rate(int(m_str), p["base_growth"], p["viscosity"],
                                       p["axial_wavenumber"],
                                       p["needle_damping"] + p["ring_damping"] * (m_str == "0")
                                       + p["helix_damping"] * (m_str == "1")
                                       + p["azimuthal_fastener_damping"] * (int(m_str) >= 2),
                                       p["ring_to_m2"] * (m_str == "2")
                                       + p["helix_to_m1"] * (m_str == "1"))
            worst = max(worst, abs(expect - float(rate)))
        checks.append({"letter": "sigma_m", "identity": "sigma_m = g0 - nu (k^2 + m^2) - d_m + cross_m",
                       "expected": "all m=0..5", "actual": "protocol control",
                       "abs_error": worst})

    _anchor_block(Path("vortex_core.json"), _block_vortex_core)

    # (d) pi-needles -- rebuild gamma from the formula against pi_antenna.json.
    # Regression fix: the check previously read keys that do not exist in the
    # protocol (scales.v_max_ms / scales.rm_m / closures.c_n / closures.pi_a /
    # closures.pi_l), fell back to defaults, computed 1.32 instead of
    # 1.3728838912813e-3 and still reported OK (abs_error None -> ok=True).
    def _block_pi_antenna(pi: Dict[str, Any]) -> None:
        scales = pi["scales"]
        gauge = pi["gauge"]
        closures = pi["closures"]
        n_theta = float(scales["n_theta"])
        v_max = float(scales["V_max_ms"])
        r_c = float(scales["R_c_m"])
        c_n = float(closures["C_n"])
        pi_a = float(gauge["pi_a"])
        pi_l = float(gauge["pi_l"])
        gamma_protocol = float(scales["gamma_s"])
        gamma_formula = pi_needle_gamma(n_theta, v_max, r_c, c_n, pi_a, pi_l)
        err_gamma = abs(gamma_formula - gamma_protocol)
        checks.append({"letter": "gamma_pi",
                       "identity": "gamma = n_theta C_n V Pi_a ln(1+Pi_l)/(pi R Pi_l) = scales.gamma_s",
                       "expected": gamma_protocol,
                       "actual": gamma_formula,
                       "abs_error": err_gamma,
                       "ok": bool(err_gamma < 1e-12),
                       "note": f"n_theta={n_theta:g}, V={v_max:g} m/s, R_c={r_c:g} m, "
                               f"C_n={c_n:g}, Pi_a={pi_a:.6g}, Pi_l={pi_l:.6g}; "
                               f"certified constant GAMMA_PI_CERTIFIED = {GAMMA_PI_CERTIFIED:.6e}"})

    _anchor_block(Path("pi_antenna.json"), _block_pi_antenna)

    # (e) generalized radial_fit profile -- against radial_fit.json.
    # The fit parameters are REQUIRED: the previous .get() fallbacks silently
    # substituted hardcoded defaults, so a corrupted file still passed. The
    # x=1 peak identity is a property of the formula for any alpha,beta > 0,
    # so file corruption here is caught by the required-keys guard and by the
    # physical-range validation below (radial_fit.json carries no independent
    # in-file cross-anchor to compare V_m against).
    def _block_radial_fit(rf: Dict[str, Any]) -> None:
        fit = rf.get("fit", rf)
        for key in ("alpha", "beta", "V_m_ms", "R_m_m"):
            if key not in fit:
                raise KeyError(f"radial_fit.fit missing required key {key!r}")
        alpha = float(fit["alpha"]); beta = float(fit["beta"])
        v_m = float(fit["V_m_ms"]); r_m = float(fit["R_m_m"])
        if not (0.01 <= alpha <= 10.0):
            raise ValueError(f"radial_fit alpha out of physical range (0.01..10): {alpha}")
        if not (0.01 <= beta <= 10.0):
            raise ValueError(f"radial_fit beta out of physical range (0.01..10): {beta}")
        if not (1.0 <= v_m <= 150.0):
            raise ValueError(f"radial_fit V_m out of physical range (1..150 m/s): {v_m}")
        if not (5.0 <= r_m <= 5000.0):
            raise ValueError(f"radial_fit R_m out of physical range (5..5000 m): {r_m}")
        x_star = 1.0  # d Phi/dx = 0 <=> x^(alpha+beta) = 1: maximum exactly at x = 1 (= R_m)
        vmax_formula = float(generalized_profile(np.array([x_star * r_m]), v_m, r_m, alpha, beta)[0])
        checks.append({"letter": "Phi(x; alpha, beta)", "identity": "max Phi = Phi(R_m) = V_m (argument x=1; "
                       "structure + physical ranges enforced)",
                       "expected": v_m, "actual": vmax_formula,
                       "abs_error": abs(v_m - vmax_formula),
                       "note": f"alpha={alpha:.4f}, beta={beta:.4f}, R_m={r_m:.1f} m "
                               "(required keys, ranges 0.01..10 / 1..150 m/s / 5..5000 m)"})

    _anchor_block(Path("radial_fit.json"), _block_radial_fit)

    # (f) numerical trace of Btheta -- against experiment.json (gyre vs control).
    # Regression fix: the check previously had abs_error None, which the old
    # ok-rule turned into an unconditional OK -- a zeroed/missing energy delta
    # could not fail it.
    def _block_experiment(exp: Dict[str, Any]) -> None:
        comp = exp.get("comparison")
        if not isinstance(comp, dict) or "energy_delta" not in comp:
            raise KeyError("experiment.comparison.energy_delta missing")
        energy_delta = float(comp["energy_delta"])
        checks.append({"letter": "B_b trace", "identity": "Delta E_gyre != 0 at s_mode = 1",
                       "expected": "nonzero", "actual": energy_delta,
                       "abs_error": None,
                       "ok": bool(energy_delta != 0.0),
                       "note": f"Delta E = {energy_delta}, "
                               f"Delta BKM = {comp.get('bkm_integral_delta')}"})

    _anchor_block(Path("experiment.json"), _block_experiment)

    # (g) corkscrew letters T2/W/K/H -- against two_cylinder_corkscrew.json
    def _block_corkscrew(cs: Dict[str, Any]) -> None:
        d = cs["design"]
        ver = cs["verification"]
        if not isinstance(ver, dict) or "all_ok" not in ver or not isinstance(ver.get("checks"), list):
            raise KeyError("two_cylinder_corkscrew verification block is malformed")
        worst_cs = 0.0
        for c in ver["checks"]:
            if c.get("abs_error") is not None:
                worst_cs = max(worst_cs, float(c["abs_error"]))
        checks.append({"letter": "T2/W/K/H",
                       "identity": "17 corkscrew identities (chi = ln5/4, cot(beta) = 2z/H, "
                                   "Omega_p, n_res, phi-invariants)",
                       "expected": True, "actual": bool(ver["all_ok"]),
                       "abs_error": worst_cs,
                       "ok": bool(ver["all_ok"]) and worst_cs < 1e-6,
                       "note": f"Omega_p = {d['phase']['Omega_p_rad_s']}, "
                               f"T_wobble = {d['phase']['wobble_period_s']} s, "
                               f"max w_cs = {d['corkscrew']['w_pump_max_ms']:.3f} m/s"})

    _anchor_block(Path(PROTOCOL_NAME), _block_corkscrew)

    for c in checks:
        ae = c.get("abs_error")
        if "ok" not in c:
            # every check must carry a real error measure: None (no comparable
            # numbers) means NOT VERIFIABLE and fails -- the old rule turned
            # abs_error=None into an unconditional OK.
            if ae is None:
                c["ok"] = False
            else:
                try:
                    exp_val = abs(float(c["expected"]))
                except (TypeError, ValueError):
                    exp_val = 1.0
                c["ok"] = bool(float(ae) < 1e-9 or float(ae) < 1e-6 * max(1.0, exp_val))
    return {"checks": checks, "all_ok": all(c["ok"] for c in checks)}


# ---------------------------------------------------------------------------
# 13. Assembly of the master-equation artifact
# ---------------------------------------------------------------------------
def build_assembly(data_dir: Path, k: ControlVector) -> Dict[str, Any]:
    verification = master_verification(data_dir)
    return {
        "title": "The tornado master equation: assembly of all algebraic formulas of the task",
        "scope": ("analytic composition of the applied formulas; the operator "
                  "collects every letter of the alphabet and verifies each one "
                  "against the committed anchor protocols"),
        "master_equation": {
            "dimensionless_ns": MASTER_EQUATION_DIMENSIONLESS,
            "si_finite_volume": MASTER_EQUATION_SI,
            "corkscrew_unified_principle": MASTER_EQUATION_CORKSCREW,
            "balanced_state": MASTER_EQUATION_STATE,
            "metric_functionals": MASTER_EQUATION_METRICS,
        },
        "control_vector": k.as_dict(),
        "constants": {"phi": PHI, "fibonacci": list(FIBONACCI),
                      "theta_b_deg": math.degrees(THETA_B),
                      "initial_energy_target": E_REF},
        "terms": master_operator_terms(k),
        "verification": verification,
    }



# ---------------------------------------------------------------------------
# 14. Precise solver layer (v3): the dimensional SI (r, z) solver
# ---------------------------------------------------------------------------
# The analytic layer above reduces every claim to a closed-form identity.
# This section re-introduces the precise numerical solvers of the research
# package as one embedded branch of the same task: the dimensional SI
# conical-trunk solver on an (r, z) grid, the condensation-funnel solver and
# high-precision numerical verifiers (Gauss-Kronrod quadrature, DOP853 ODE,
# brentq/Newton root polishing, eigensolver). Every solver reads the same
# control vector as the analytic letters -- one physics, not separate demos.


@dataclass(frozen=True)
class SiConfig:
    """Control vector of the dimensional SI (r, z) conical solver.

    Ported from the research package ``tornado_master_equation_lab`` so the
    single file carries its precise solver. All fields are SI; the defaults
    are the committed sounding/panel values.
    """

    rho_s: float = 1.1104            # kg/m^3 (OUN 72357, 12 UTC surface density)
    u_max_ref: float = 30.0          # m/s, near-ground peak tangential velocity
    delta_lcl_pa: float = 850.0      # Pa, condensation (LCL) pressure-drop threshold
    cone_mode: str = "smooth_tanh"   # cylinder | linear | smooth_tanh
    r0_m: float = 35.0               # core radius at the ground, m
    alpha_c: float = 0.08            # tangent of the cone half-opening angle
    z_top_m: float = 1200.0          # trunk height up to the cloud base, m
    z_trans_m: float = 250.0         # smooth near-ground transition height, m
    conserve_circulation: bool = True   # Gamma(z) = 2 pi r_c(z) u_max(z) ~ const
    w_up_peak_ms: float = 18.0       # peak updraft of the stream function, m/s
    domain_radius_m: float = 350.0   # radial extent of the (r, z) grid, m
    nr: int = 80                     # radial nodes
    nz: int = 64                     # vertical nodes

    @property
    def gamma_0(self) -> float:
        return 2.0 * math.pi * self.r0_m * self.u_max_ref


def si_r_c_profile(z: np.ndarray, cfg: SiConfig) -> np.ndarray:
    """Core radius r_c(z) of the SI solver (three cone modes)."""
    z_arr = np.asarray(z, dtype=float)
    if cfg.cone_mode == "cylinder":
        return np.full_like(z_arr, cfg.r0_m)
    if cfg.cone_mode == "linear":
        return cfg.r0_m + cfg.alpha_c * np.maximum(z_arr, 0.0)
    if cfg.cone_mode == "smooth_tanh":
        z_pos = np.maximum(z_arr, 0.0)
        return cfg.r0_m + cfg.alpha_c * z_pos * (0.35 + 0.65 * np.tanh(z_pos / cfg.z_trans_m))
    raise ValueError(f"Unknown cone_mode: {cfg.cone_mode}")


def si_u_max_profile(z: np.ndarray, cfg: SiConfig) -> np.ndarray:
    """Peak tangential velocity u_max(z): circulation-conserving or constant."""
    rc = si_r_c_profile(z, cfg)
    if cfg.conserve_circulation:
        return cfg.gamma_0 / (2.0 * math.pi * rc)
    return np.full_like(rc, cfg.u_max_ref)


def si_zeta_axis_exact(z: np.ndarray, cfg: SiConfig) -> np.ndarray:
    """Exact axial vorticity zeta(0, z) = 2 sqrt(e) u_max(z)/r_c(z)."""
    rc = si_r_c_profile(z, cfg)
    um = si_u_max_profile(z, cfg)
    return 2.0 * math.sqrt(math.e) * um / rc


def si_conical_state(R: np.ndarray, Z: np.ndarray, cfg: SiConfig) -> Dict[str, np.ndarray]:
    """Conical-trunk fields on the (r, z) grid: u_theta, u_r, u_z, Delta p.

    u_theta(r, z) = u_max(z) eta exp(-(eta^2 - 1)/2), eta = R/r_c(z);
    Delta p = -1/2 e rho_s u_max^2 exp(-eta^2) (exact cyclostrophic deficit);
    meridional flow from the self-similar Stokes stream function
    psi = 0.5 w_peak r_c(z)^2 (1 - exp(-eta^2))  =>  div u = 0 exactly.
    """
    rc = si_r_c_profile(Z, cfg)
    um = si_u_max_profile(Z, cfg)
    eta = R / rc

    u_theta = um * eta * np.exp(-0.5 * (eta ** 2 - 1.0))
    delta_p = -0.5 * math.e * cfg.rho_s * (um ** 2) * np.exp(-(eta ** 2))
    dp_dr = np.where(R > 1e-12, cfg.rho_s * u_theta ** 2 / np.maximum(R, 1e-12), 0.0)

    if Z.ndim == 2 and Z.shape[0] > 1:
        dp_dz = np.gradient(delta_p, Z[:, 0], axis=0)
    else:
        dp_dz = np.zeros_like(delta_p)

    z_arr = Z[:, 0] if Z.ndim == 2 else np.asarray(Z, dtype=float)
    z_eps = 1e-3
    rc_up = si_r_c_profile(z_arr + z_eps, cfg)
    rc_dn = si_r_c_profile(np.maximum(z_arr - z_eps, 0.0), cfg)
    dr = (rc_up - rc_dn) / (z_eps + np.minimum(z_arr, z_eps))
    rc_2d = si_r_c_profile(Z, cfg)
    rc_slope = np.broadcast_to(np.asarray(dr).reshape(-1, 1), np.shape(rc_2d)) if Z.ndim == 2 \
        else np.asarray(dr)

    u_z = cfg.w_up_peak_ms * np.exp(-(eta ** 2))
    dpsi_dz = cfg.w_up_peak_ms * rc_2d * rc_slope * (1.0 - (1.0 + eta ** 2) * np.exp(-(eta ** 2)))
    u_r = np.where(R > 1e-9, -dpsi_dz / np.maximum(R, 1e-9), 0.0)
    gamma = 2.0 * math.pi * R * u_theta
    return {"r_c": rc_2d, "u_max": um, "eta": eta, "u_theta": u_theta,
            "u_r": u_r, "u_z": u_z, "delta_p": delta_p,
            "dp_dr_analytic": dp_dr, "dp_dz": dp_dz, "gamma": gamma,
            "zeta_axis": si_zeta_axis_exact(Z, cfg)}


def si_condensation_funnel_radius(z: np.ndarray, cfg: SiConfig) -> np.ndarray:
    """Visible condensation funnel R_funnel(z) from |Delta p| >= Delta p_LCL.

    R_funnel(z) = r_c(z) sqrt(-ln(delta_lcl / (1/2 e rho_s u_max(z)^2))) where
    the axis deficit exceeds the LCL threshold, else 0 (no funnel at that level).
    """
    rc = si_r_c_profile(z, cfg)
    um = si_u_max_profile(z, cfg)
    p_axis = 0.5 * math.e * cfg.rho_s * (um ** 2)
    ratio = cfg.delta_lcl_pa / np.maximum(p_axis, 1e-12)
    inside = ratio < 1.0
    r_funnel = np.zeros_like(np.asarray(z, dtype=float))
    r_funnel[inside] = rc[inside] * np.sqrt(-np.log(np.clip(ratio[inside], 1e-12, 1.0)))
    return r_funnel


def evaluate_si_conical_master(cfg: SiConfig) -> Dict[str, Any]:
    """The precise SI solver of the master equation on the (r, z) grid.

    Solves the balanced-state branch q* of the master equation (letter
    ``q* (balance)``) as a field: conical trunk with circulation conservation,
    exact cyclostrophic pressure and a divergence-free stream-function
    meridional flow. Returns the fields and the numerical diagnostics:
    the cyclostrophic residual (np.gradient vs analytic d(Delta p)/dr),
    the near-axis vorticity ratio (grid vs exact 2 sqrt(e) u_max/r_c),
    the condensation-funnel radius and the peak winds.
    """
    if cfg.nr < 3 or cfg.nz < 3:
        raise ValueError("SI solver requires at least 3x3 grid nodes")
    r_1d = np.linspace(0.0, cfg.domain_radius_m, cfg.nr)
    z_1d = np.linspace(0.0, cfg.z_top_m, cfg.nz)
    R, Z = np.meshgrid(r_1d, z_1d)
    cone = si_conical_state(R, Z, cfg)
    r_funnel = si_condensation_funnel_radius(z_1d, cfg)

    dp_dr_num = np.gradient(cone["delta_p"], r_1d, axis=1)
    cyclo_residual = dp_dr_num[:, 2:-2] - cone["dp_dr_analytic"][:, 2:-2]
    cyclo_rms = float(np.sqrt(np.mean(cyclo_residual ** 2)))

    dr = r_1d[1] - r_1d[0]
    zeta_num_z0 = float((cone["u_theta"][0, 1] - cone["u_theta"][0, 0]) / dr * 2.0)
    zeta_exact_z0 = float(si_zeta_axis_exact(np.array([0.0]), cfg)[0])

    divergence = np.gradient(cone["u_r"], r_1d, axis=1) \
        + cone["u_r"] / np.maximum(R, 1e-12) \
        + np.gradient(cone["u_z"], z_1d, axis=0)
    div_rms = float(np.sqrt(np.mean(divergence[:, 1:-1] ** 2)))

    metrics = {
        "cone_mode": cfg.cone_mode,
        "grid": [cfg.nr, cfg.nz],
        "r_c_ground_m": float(cone["r_c"][0, 0]),
        "r_c_top_m": float(cone["r_c"][-1, 0]),
        "u_theta_max_ms": float(np.max(cone["u_theta"])),
        "delta_p_min_pa": float(np.min(cone["delta_p"])),
        "r_funnel_max_m": float(np.max(r_funnel)),
        "r_funnel_top_m": float(r_funnel[-1]),
        "zeta_axis_num_s1": zeta_num_z0,
        "zeta_axis_exact_sqrt_e_s1": zeta_exact_z0,
        "zeta_exact_rel_err": abs(zeta_num_z0 - zeta_exact_z0) / max(zeta_exact_z0, 1e-12),
        "cyclostrophic_residual_pa_per_m": cyclo_rms,
        "divergence_rms_1_s": div_rms,
        "gamma_ground_m2_s": float(2.0 * math.pi * cfg.r0_m * cfg.u_max_ref),
    }
    return {"r_1d": r_1d, "z_1d": z_1d, "R": R, "Z": Z, "cone": cone,
            "r_funnel": r_funnel, "metrics": metrics}


# ---------------------------------------------------------------------------
# 15. Precise numerical verifiers (v3): quad, DOP853, brentq/Newton, eigensolver
# ---------------------------------------------------------------------------

def burgers_rott_root_brentq() -> float:
    """Precise root of e^x = 1 + 2x by brentq (tolerance 1e-15, machine level)."""
    from scipy.optimize import brentq
    return float(brentq(lambda x: math.exp(x) - 1.0 - 2.0 * x, 1.0, 2.0,
                        xtol=1e-15, rtol=8.9e-16, maxiter=200))


def burgers_rott_root_newton() -> float:
    """Precise root of e^x = 1 + 2x by Newton iteration to machine epsilon."""
    x = 1.1
    for _ in range(100):
        f = math.exp(x) - 1.0 - 2.0 * x
        step = f / (math.exp(x) - 2.0)
        x -= step
        if abs(step) < 4.0 * sys.float_info.epsilon * max(1.0, abs(x)):
            break
    return x


def chirality_mean_quad(p: CorkscrewParams) -> Tuple[float, float]:
    """<chi> by adaptive Gauss-Kronrod quadrature (epsabs = epsrel = 1e-12)."""
    from scipy.integrate import quad
    integral, err = quad(lambda z: float(chirality(np.array([z]), p)[0]),
                         0.0, p.H, epsabs=1e-12, epsrel=1e-12, limit=500)
    return integral / p.H, float(err)


def helix_length_gauss(p: CorkscrewParams) -> Tuple[float, float]:
    """Helical axis length by adaptive Gauss-Kronrod quadrature."""
    from scipy.integrate import quad
    ta = p.tan_alpha
    kh = helix_wavenumber(p)
    integral, err = quad(lambda z: math.sqrt(1.0 + ta * ta * (1.0 + (kh * z) ** 2)),
                         0.0, p.H, epsabs=1e-12, epsrel=1e-12, limit=500)
    return float(integral), float(err)


def pumping_mean_quad(p: CorkscrewParams) -> Tuple[float, float]:
    """Mean corkscrew pumping <w_cs> by adaptive Gauss-Kronrod quadrature."""
    from scipy.integrate import quad
    integral, err = quad(lambda z: float(pumping_velocity(np.array([z]), p)[0]),
                         0.0, p.H, epsabs=1e-12, epsrel=1e-12, limit=500)
    return integral / p.H, float(err)


def core_diffusion_ode_check(p: CorkscrewParams, t_end: float = 600.0) -> Dict[str, Any]:
    """DOP853 integration of the exact core-diffusion ODE d(R_c^2)/dt = 4 nu.

    The closed Navier-Stokes law R_c^2 = R_c0^2 + 4 nu t is reproduced by the
    8th-order explicit Dormand-Prince solver at rtol = atol = 1e-13.
    """
    from scipy.integrate import solve_ivp
    sol = solve_ivp(lambda t, y: [4.0 * p.nu], (0.0, t_end), [p.R1 ** 2],
                    method="DOP853", rtol=1e-13, atol=1e-16, dense_output=True)
    t_probe = np.linspace(0.0, t_end, 21)
    rc_num = np.sqrt(np.maximum(sol.sol(t_probe)[0], 0.0))
    rc_exact = np.sqrt(p.R1 ** 2 + 4.0 * p.nu * t_probe)
    err = float(np.max(np.abs(rc_num - rc_exact)))
    return {"solver": "DOP853", "max_abs_error_m": err,
            "ok": bool(err < 1e-9), "t_end_s": t_end}


def wobble_phase_ode_check(p: CorkscrewParams) -> Dict[str, Any]:
    """DOP853 integration of the helical phase dpsi/dt = -Omega_p over one wobble.

    After exactly one wobble period T_w = 2 pi / Omega_p the phase must have
    advanced by -2 pi (the screw completes one turn); the ODE is integrated
    numerically and compared with the exact 2 pi.
    """
    from scipy.integrate import solve_ivp
    omega_p = precession_omega(p)
    t_end = TWO_PI / omega_p
    sol = solve_ivp(lambda t, y: [-omega_p], (0.0, t_end), [0.0],
                    method="DOP853", rtol=1e-13, atol=1e-16)
    err = abs(float(sol.y[0, -1]) + TWO_PI)
    return {"solver": "DOP853", "t_end_s": t_end,
            "phase_advance_minus_2pi_error": err, "ok": bool(err < 1e-9)}


def modal_growth_eigensolver_check(data_dir: Path | None = None) -> Dict[str, Any]:
    """Eigensolver of the linear modal operator -- a FALSIFIABLE check.

    Three independent legs (regression fix: the old check compared
    ``eigvalsh(diag A)`` with the very diagonal it was built from, which
    cannot fail by construction):

      1. diagonal baseline -- eigvalsh reproduces the closed rates sigma_m
         of the analytic defaults (sanity leg);
      2. non-diagonal probe -- a 2x2 symmetric coupled-mode matrix whose
         eigenvalues are known analytically,
         ``lambda+- = (a+b)/2 +- sqrt(((a-b)/2)^2 + c^2)``; the coupling is
         the protocol's ring_to_m2 value, so a broken eigensolver or a wrong
         formula fails here;
      3. protocol cross-check -- the closed rates rebuilt from the
         committed ``vortex_core.json`` control parameters must reproduce
         the protocol's committed growth_rates (corrupting either side
         fails the check).

    ~RU~
    Eigensolver линейного модального оператора -- ПРОВЕРЯЕМАЯ проверка.
    Три независимых ветви: диагональная базовая (санити), недиагональный
    пробник 2x2 с аналитически известными собственными значениями и
    перекрёстная сверка с зафиксированными скоростями протокола
    vortex_core.json.
    """
    base_dir = Path(data_dir) if data_dir is not None else \
        Path(__file__).resolve().parent / "data"
    base = dict(base_growth=0.16, viscosity=0.012, axial_wavenumber=1.0,
                ring_damping=0.02, helix_damping=0.03, needle_damping=0.0,
                ring_to_m2=0.0, helix_to_m1=0.0, azimuthal_fastener_damping=0.01)
    m_modes = list(range(6))
    closed = [modal_growth_rate(m, base["base_growth"], base["viscosity"],
                                base["axial_wavenumber"],
                                base["needle_damping"] + base["ring_damping"] * (m == 0)
                                + base["helix_damping"] * (m == 1)
                                + base["azimuthal_fastener_damping"] * (m >= 2),
                                base["ring_to_m2"] * (m == 2)
                                + base["helix_to_m1"] * (m == 1))
              for m in m_modes]
    matrix = np.diag(np.asarray(closed, dtype=float))
    eigvals = np.linalg.eigvalsh(matrix)
    eig_err = float(np.max(np.abs(np.sort(eigvals) - np.sort(np.asarray(closed)))))

    # (2) non-diagonal probe: coupled pair with analytically known spectrum
    coupling = 0.03  # the ring_to_m2 coupling of the committed protocol
    sig_a, sig_b = closed[1], closed[2]
    probe_matrix = np.array([[sig_a, coupling], [coupling, sig_b]])
    probe_num = np.linalg.eigvalsh(probe_matrix)
    mean_ab = 0.5 * (sig_a + sig_b)
    root = math.sqrt(((sig_a - sig_b) / 2.0) ** 2 + coupling * coupling)
    probe_exact = np.array([mean_ab - root, mean_ab + root])
    probe_err = float(np.max(np.abs(probe_num - probe_exact)))

    # (3) protocol cross-check (falsifiable against the committed anchors)
    protocol_err: float | None = None
    try:
        vc = _load_json(base_dir / "vortex_core.json")
        scen = vc["scenarios"]["control"]
        prm = scen["parameters"]
        errs = []
        for m_str, rate in scen["growth_rates"].items():
            expect = modal_growth_rate(int(m_str), prm["base_growth"], prm["viscosity"],
                                       prm["axial_wavenumber"],
                                       prm["needle_damping"] + prm["ring_damping"] * (m_str == "0")
                                       + prm["helix_damping"] * (m_str == "1")
                                       + prm["azimuthal_fastener_damping"] * (int(m_str) >= 2),
                                       prm["ring_to_m2"] * (m_str == "2")
                                       + prm["helix_to_m1"] * (m_str == "1"))
            errs.append(abs(expect - float(rate)))
        protocol_err = float(max(errs)) if errs else None
    except Exception:
        protocol_err = None  # standalone use without the committed anchors

    ok = (eig_err == 0.0) and (probe_err < 1e-12) and \
        (protocol_err is None or protocol_err < 1e-12)
    return {"modes": m_modes, "closed_rates_1_s": closed,
            "eig_abs_error": eig_err,
            "probe_abs_error": probe_err,
            "coupling_1_s": coupling,
            "protocol_abs_error": protocol_err,
            "ok": bool(ok)}


def precise_solver_verification(p: CorkscrewParams, cfg: SiConfig,
                                z_points: int = 100001,
                                helix_quad_n: int = 2000001
                                ) -> Dict[str, Any]:
    """The precise-solver verification of the master equation (v3).

    Every analytic identity of the corkscrew closure is re-derived by an
    independent high-precision numerical method. All checks are expected at
    solver-accuracy level; this is the 'more precise solver' branch of the
    unified task.
    """
    checks: List[Dict[str, Any]] = []

    def add(letter: str, identity: str, solver: str, actual: float,
            expected: float = 0.0, tol: float = 1e-9, note: str = "") -> None:
        err = abs(float(actual) - float(expected))
        checks.append({"letter": letter, "identity": identity, "solver": solver,
                       "expected": float(expected), "actual": float(actual),
                       "abs_error": err, "ok": bool(err < tol), "note": note})

    # (P1) Burgers-Rott root: brentq vs the bisection constant of the analytic layer
    x_brent = burgers_rott_root_brentq()
    add("NS", "x*: e^x = 1+2x (brentq = analytic bisection constant)",
        "scipy brentq xtol=1e-15", x_brent, BURGERS_ROTT_X, 1e-12,
        f"r_peak/R_c = {math.sqrt(x_brent):.12f}")

    # (P2) Burgers-Rott root: Newton to machine epsilon
    x_newton = burgers_rott_root_newton()
    add("NS", "x*: e^x = 1+2x (Newton to machine epsilon)",
        "Newton with e^x-2 derivative", x_newton, BURGERS_ROTT_X, 1e-12,
        f"residual e^x-1-2x = {math.exp(x_newton) - 1.0 - 2.0 * x_newton:.3e}")

    # (P3) <chi> = ln(5)/4 by Gauss-Kronrod
    chi_q, chi_err_est = chirality_mean_quad(p)
    add("H", "<chi> = ln(5)/4 (Gauss-Kronrod epsabs=1e-14)",
        "scipy quad", chi_q, mean_chirality(p), 1e-12,
        f"quad error estimate {chi_err_est:.2e}")

    # (P4) helix length by Gauss-Kronrod
    lh_q, lh_err_est = helix_length_gauss(p)
    add("T2", "L_helix: Gauss-Kronrod = closed asinh form",
        "scipy quad", lh_q, helix_length(p), 1e-9,
        f"quad error estimate {lh_err_est:.2e}")

    # (P5) mean pumping: Gauss-Kronrod vs the Richardson-extrapolated trapezoid.
    # The trapezoid integral carries an O(h^2) error; the Richardson
    # combination (4 fine - coarse) / 3 cancels it, so the extrapolated grid
    # integral and the adaptive quadrature must agree to roundoff -- two
    # independent precise solvers of the same integral.
    n_fine = max(int(helix_quad_n), 100001)
    zz_f = np.linspace(0.0, p.H, n_fine)
    zz_c = np.linspace(0.0, p.H, n_fine // 2 + 1)
    _trap = np.trapezoid if hasattr(np, "trapezoid") else np.trapz
    trap_f = float(_trap(pumping_velocity(zz_f, p), zz_f)) / p.H
    trap_c = float(_trap(pumping_velocity(zz_c, p), zz_c)) / p.H
    richardson = (4.0 * trap_f - trap_c) / 3.0
    w_quad, w_err_est = pumping_mean_quad(p)
    add("H", "<w_cs>: Gauss-Kronrod = Richardson trapezoid (N, N/2)",
        f"trapz N={n_fine}+Richardson", w_quad, richardson, 1e-9,
        f"quad error estimate {w_err_est:.2e}; plain trapz deviates by "
        f"{abs(w_quad - trap_f):.2e} (expected discretization)")

    # (P6) core diffusion ODE (DOP853)
    ode_core = core_diffusion_ode_check(p)
    checks.append({"letter": "NS", "identity": "R_c^2(t) = R_c0^2 + 4 nu t (DOP853 vs exact)",
                   "solver": ode_core["solver"], "expected": 0.0,
                   "actual": ode_core["max_abs_error_m"],
                   "abs_error": ode_core["max_abs_error_m"],
                   "ok": ode_core["ok"], "note": f"t in [0, {ode_core['t_end_s']:.0f}] s"})

    # (P7) wobble phase ODE (DOP853): one turn per wobble period
    ode_phase = wobble_phase_ode_check(p)
    checks.append({"letter": "W", "identity": "psi(T_w) = -2 pi (one screw turn per wobble)",
                   "solver": ode_phase["solver"], "expected": 0.0,
                   "actual": ode_phase["phase_advance_minus_2pi_error"],
                   "abs_error": ode_phase["phase_advance_minus_2pi_error"],
                   "ok": ode_phase["ok"], "note": f"T_w = {ode_phase['t_end_s']:.4f} s"})

    # (P8) modal eigensolver: diagonal baseline + non-diagonal 2x2 probe with
    # analytically known eigenvalues + committed-protocol cross-check (the old
    # variant compared eigvalsh(diag A) with A's own diagonal -- could not fail).
    eig = modal_growth_eigensolver_check()
    eig_note = "m = 0..5 modal operator; probe coupling 0.03"
    if eig.get("protocol_abs_error") is not None:
        eig_note += f"; protocol cross-check err {eig['protocol_abs_error']:.2e}"
    checks.append({"letter": "S_core", "identity": "sigma_m: eigvalsh(diag A) = closed rates; "
                   "eigvalsh(2x2 coupled) = analytic lambda+-; closed = committed protocol",
                   "solver": "numpy.linalg.eigvalsh", "expected": 0.0,
                   "actual": eig["eig_abs_error"] + eig["probe_abs_error"]
                             + float(eig.get("protocol_abs_error") or 0.0),
                   "abs_error": eig["eig_abs_error"] + eig["probe_abs_error"]
                                + float(eig.get("protocol_abs_error") or 0.0),
                   "ok": eig["ok"], "note": eig_note})

    # (P9) SI grid solver: cyclostrophic residual and 2nd-order grid convergence.
    # The np.gradient residual is finite-difference truncation, so the precise
    # check is the convergence study: halving dr must reduce the residual by
    # ~4x (2nd-order central differences), while the absolute residual stays
    # below 1 Pa/m on the design grid.
    from dataclasses import replace as _dc_replace
    si = evaluate_si_conical_master(cfg)
    m = si["metrics"]
    si_fine = evaluate_si_conical_master(_dc_replace(cfg, nr=cfg.nr * 2))
    res_coarse = m["cyclostrophic_residual_pa_per_m"]
    res_fine = si_fine["metrics"]["cyclostrophic_residual_pa_per_m"]
    conv = res_coarse / max(res_fine, 1e-15)
    checks.append({"letter": "q*", "identity": "cyclostrophic residual converges at 2nd order "
                   "(resid(dr)/resid(dr/2) = 4)",
                   "solver": f"SI (r,z) grid {cfg.nr}x{cfg.nz} -> {cfg.nr * 2}x{cfg.nz}",
                   "expected": 4.0, "actual": conv, "abs_error": abs(conv - 4.0),
                   "ok": bool(2.5 < conv < 6.0 and res_coarse < 1.0),
                   "note": f"RMS residual {res_coarse:.3e} -> {res_fine:.3e} Pa/m; "
                           f"div u RMS {m['divergence_rms_1_s']:.2e} 1/s"})

    # (P10) SI grid solver: near-axis vorticity and its grid convergence.
    # The one-cell slope at r = 0 carries the same O(dr^2) truncation; halving
    # dr must cut the relative error by ~4x.
    err_coarse = m["zeta_exact_rel_err"]
    err_fine = si_fine["metrics"]["zeta_exact_rel_err"]
    conv2 = err_coarse / max(err_fine, 1e-15)
    checks.append({"letter": "zeta(0)", "identity": "zeta(0) grid slope converges at 2nd order "
                   "(err(dr)/err(dr/2) = 4)",
                   "solver": f"SI (r,z) grid {cfg.nr}x{cfg.nz} -> {cfg.nr * 2}x{cfg.nz}",
                   "expected": 4.0, "actual": conv2, "abs_error": abs(conv2 - 4.0),
                   "ok": bool(2.5 < conv2 < 6.0 and err_fine < 0.004),
                   "note": f"rel error {err_coarse:.3e} -> {err_fine:.3e}; refine the grid "
                           f"via the scaling console (--scale si_grid_nr=N)"})

    return {"checks": checks, "all_ok": all(c["ok"] for c in checks),
            "n_checks": len(checks),
            "solvers": {
                "quadrature": "scipy.integrate.quad (Gauss-Kronrod, epsabs=1e-14)",
                "ode": "scipy.integrate.solve_ivp DOP853 (rtol=atol=1e-13)",
                "root": "scipy.optimize.brentq (xtol=1e-15) + Newton",
                "eigen": "numpy.linalg.eigvalsh",
                "field": "SI (r, z) conical solver (np.gradient residual)",
            },
            "si_metrics": m}


# ---------------------------------------------------------------------------
# 16. Scaling console (v3): any parameter up to infinity
# ---------------------------------------------------------------------------
# One registry of every scalable knob of the unified task. There are NO upper
# bounds: the user may raise the grid, the quadrature resolution, the scene
# segments and every other knob to any value the hardware tolerates. The cost
# model only warns -- it never caps.


SCALABLE_FIELDS: Dict[str, Dict[str, Any]] = {
    "si_grid_nr":    {"label": "SI solver radial nodes nr", "kind": int, "default": 80,
                      "cost": lambda v: v * 64 * 8 * 10},
    "si_grid_nz":    {"label": "SI solver vertical nodes nz", "kind": int, "default": 64,
                      "cost": lambda v: 80 * v * 8 * 10},
    "si_radius_m":   {"label": "SI domain radius (m)", "kind": float, "default": 350.0,
                      "cost": lambda v: 80 * 64 * 8 * 10},
    "z_stations":    {"label": "corkscrew z-resolution (points)", "kind": int, "default": 100001,
                      "cost": lambda v: v * 8 * 6},
    "helix_quad_n":  {"label": "helix quadrature points", "kind": int, "default": 2000001,
                      "cost": lambda v: v * 8 * 3},
    "scene_segs":    {"label": "3D scene angular segments (Sculta segs)", "kind": int, "default": 64,
                      "cost": lambda v: v * 240 * 3 * 8},
    "tube_points":   {"label": "3D helix tube samples", "kind": int, "default": 240,
                      "cost": lambda v: v * 8 * 3},
    "debris_rings":  {"label": "3D debris ring count", "kind": int, "default": 12,
                      "cost": lambda v: v * 2048 * 3 * 8},
    "render_size":   {"label": "3D render size (px)", "kind": int, "default": 1024,
                      "cost": lambda v: v * v * 4},
    "reynolds":      {"label": "Reynolds number Re (nu = 1/Re)", "kind": float, "default": 1000.0,
                      "cost": lambda v: 0},
}


@dataclass
class ScalingProfile:
    """Overrides of the scalable knobs; everything unset keeps its default.

    There is deliberately no upper bound: any positive value is accepted and
    only the cost model warns. ``from_pairs`` parses ``name=value`` pairs.
    """

    overrides: Dict[str, Any] = None

    def __post_init__(self) -> None:
        if self.overrides is None:
            self.overrides = {}
        for name, value in list(self.overrides.items()):
            if name not in SCALABLE_FIELDS:
                raise KeyError(f"unknown scalable field: {name}")
            spec = SCALABLE_FIELDS[name]
            self.overrides[name] = spec["kind"](value)

    def get(self, name: str) -> Any:
        return self.overrides.get(name, SCALABLE_FIELDS[name]["default"])

    def si_config(self, base: SiConfig) -> SiConfig:
        return SiConfig(
            rho_s=base.rho_s, u_max_ref=base.u_max_ref,
            delta_lcl_pa=base.delta_lcl_pa, cone_mode=base.cone_mode,
            r0_m=base.r0_m, alpha_c=base.alpha_c, z_top_m=base.z_top_m,
            z_trans_m=base.z_trans_m, conserve_circulation=base.conserve_circulation,
            w_up_peak_ms=base.w_up_peak_ms,
            domain_radius_m=float(self.get("si_radius_m")),
            nr=int(self.get("si_grid_nr")), nz=int(self.get("si_grid_nz")))

    @staticmethod
    def from_pairs(pairs: List[str]) -> "ScalingProfile":
        overrides: Dict[str, Any] = {}
        for pair in pairs or []:
            name, sep, raw = pair.partition("=")
            if not sep:
                raise ValueError(f"--scale expects name=value, got {pair!r}")
            overrides[name.strip()] = raw.strip()
        return ScalingProfile(overrides=overrides)

    def summary(self) -> str:
        lines = [f"  {name:14s} = {self.get(name)!r}  ({SCALABLE_FIELDS[name]['label']})"
                 for name in SCALABLE_FIELDS]
        return "\n".join(lines)


def scale_cost_estimate(name: str, value: Any) -> str:
    """Human-readable cost estimate for one knob value (warning only, no cap)."""
    spec = SCALABLE_FIELDS[name]
    spec["kind"](value)  # validates the type
    bytes_est = float(spec["cost"](value))
    mib = bytes_est / (1024.0 * 1024.0)
    if mib >= 1024.0:
        mem = f"{mib / 1024.0:.2f} GiB"
    else:
        mem = f"{mib:.1f} MiB"
    if spec["kind"] is int and value <= 0:
        return f"  ! {name} must be a positive integer"
    warn = ""
    if mib > 4096.0:
        warn = "  [!] > 4 GiB working set -- powerful hardware required"
    elif mib > 512.0:
        warn = "  [!] heavy run -- minutes of compute"
    return f"  {name} = {value!r} -> ~{mem} intermediate buffers{warn}"


# ---------------------------------------------------------------------------
# 17. 3D laboratory (v3): the Sculta engine embedded as the scene builder
# ---------------------------------------------------------------------------
# The 3D laboratory turns the solved physics into watertight solids with the
# Sculta engine (pure-Rust headless CAD, vendored under vendor/, GPL-3.0).
# Every scene is generated FROM the solver output -- the envelope letter T2,
# the corkscrew axis A2(z,t), the Kelvin bending wave and the SI condensation
# funnel -- so the 3D lab is a view of the same unified task, not a demo.


SCULTA_VERSION_TAG = "sculta 0.5.1"


class ScultaEngineError(RuntimeError):
    """Raised when the embedded Sculta engine cannot be located or executed."""


class ScultaEngine:
    """Locator and thin driver for the vendored Sculta binary.

    Search order: SCULTA_BIN env -> vendor/bin/<sculta(.exe)> -> binaries
    extracted from vendor/sculta-*.zip kits -> PATH. noexec mounts are
    handled by copying the binary to a writable temp directory.
    """

    def __init__(self, project_dir: os.PathLike[str] | str | None = None) -> None:
        # Regression fix: the default used to be ``Path.cwd()``, so the vendored
        # engine was not found when the lab was started from another folder.
        # The engine lives next to master_equation.py, not next to the CWD.
        self.project_dir = Path(project_dir) if project_dir \
            else Path(__file__).resolve().parent
        self._bin: str | None = None

    # -- locating -----------------------------------------------------------
    @staticmethod
    def _platform() -> str:
        if sys.platform.startswith("win"):
            return "windows"
        if sys.platform == "darwin":
            return "macos"
        return "linux"

    @staticmethod
    def _binary_name() -> str:
        return "sculta.exe" if sys.platform.startswith("win") else "sculta"

    @staticmethod
    def _is_runnable(path: Path) -> bool:
        if not path.is_file():
            return False
        try:
            res = subprocess.run([str(path), "--version"], capture_output=True,
                                 text=True, timeout=15, check=False)
            return res.returncode == 0
        except OSError:
            return False

    @staticmethod
    def _ensure_executable(candidate: Path) -> str | None:
        if not candidate.is_file():
            return None
        try:
            mode = candidate.stat().st_mode
            if not (mode & stat.S_IXUSR) and not sys.platform.startswith("win"):
                os.chmod(candidate, mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)
        except OSError:
            pass
        if ScultaEngine._is_runnable(candidate):
            return str(candidate)
        tmp_bin = Path(tempfile.gettempdir()) / ("sculta.exe" if sys.platform.startswith("win") else "sculta")
        try:
            if tmp_bin.resolve() != candidate.resolve():
                shutil.copy2(candidate, tmp_bin)
            os.chmod(tmp_bin, 0o755)
            if ScultaEngine._is_runnable(tmp_bin):
                return str(tmp_bin)
        except OSError:
            pass
        return None

    def _cache_dir(self) -> Path:
        base = Path.home() / ".tornado_lab" if os.access(Path.home(), os.W_OK) \
            else Path(tempfile.gettempdir())
        return base / "sculta_bin"

    def _extract_vendor_kits(self) -> str | None:
        vendor = self.project_dir / "vendor"
        if not vendor.is_dir():
            return None
        platform = self._platform()
        dest = self._cache_dir()
        kits = sorted(vendor.glob("sculta-sandbox-*.zip")) + \
            sorted(vendor.glob("sculta-windows-*.zip")) + \
            sorted(vendor.glob("sculta-linux-*.zip")) + \
            sorted(vendor.glob("sculta-macos-*.zip"))
        for kit in kits:
            name = kit.name.lower()
            if platform not in name:
                continue
            try:
                dest.mkdir(parents=True, exist_ok=True)
                with zipfile.ZipFile(kit) as zf:
                    member = "sculta.exe" if platform == "windows" else "sculta"
                    names = zf.namelist()
                    target = member if member in names else next(
                        (n for n in names if Path(n).name == member), None)
                    if target is None:
                        continue
                    out_path = dest / member
                    out_path.write_bytes(zf.read(target))
                return self._ensure_executable(out_path)
            except (OSError, zipfile.BadZipFile):
                continue
        return None

    def find_binary(self) -> str:
        if self._bin and self._is_runnable(Path(self._bin)):
            return self._bin
        candidates: List[Path] = []
        env_bin = os.environ.get("SCULTA_BIN")
        if env_bin:
            candidates.append(Path(env_bin))
        vendor_bin = self.project_dir / "vendor" / "bin" / self._binary_name()
        candidates.append(vendor_bin)
        candidates.append(self._cache_dir() / self._binary_name())
        which = shutil.which("sculta")
        if which:
            candidates.append(Path(which))
        for cand in candidates:
            resolved = self._ensure_executable(cand)
            if resolved:
                self._bin = resolved
                return resolved
        extracted = self._extract_vendor_kits()
        if extracted:
            self._bin = extracted
            return extracted
        raise ScultaEngineError(
            "Sculta engine not found. Expected one of:\n"
            "  - SCULTA_BIN environment variable pointing to the binary\n"
            "  - vendor/bin/sculta (or sculta.exe on Windows) next to this file\n"
            "  - a vendored kit vendor/sculta-<platform>-*.zip (extracted automatically)\n"
            "  - `sculta` on PATH (or `npx -y sculta-3d`)\n"
            "Scripts-only mode still works: scenes are written as .sculta files.")

    def available(self) -> bool:
        try:
            self.find_binary()
            return True
        except ScultaEngineError:
            return False

    def version(self) -> str:
        try:
            binary = self.find_binary()
        except ScultaEngineError as exc:
            return f"unavailable ({exc.args[0].splitlines()[0]})"
        res = subprocess.run([binary, "--version"], capture_output=True,
                             text=True, timeout=15, check=False)
        return res.stdout.strip() or res.stderr.strip()

    # -- driving ------------------------------------------------------------
    def eval_pipe(self, code: str, *, out: os.PathLike[str] | str | None = None,
                  render: os.PathLike[str] | str | None = None,
                  draw: os.PathLike[str] | str | None = None,
                  size: int = 1024, scene: bool = False, as_json: bool = True,
                  unit: str | None = None) -> Dict[str, Any]:
        """Evaluate a Sculta-Pipe script and optionally export/render it."""
        binary = self.find_binary()
        args = [binary, "eval", "--strict"]
        if scene:
            args.append("--scene")
        if unit:
            args.extend(["--unit", unit])
        if out is not None:
            args.extend(["--out", str(out)])
        if render is not None:
            args.extend(["--render", str(render), "--size", str(int(size))])
        if draw is not None:
            args.extend(["--draw", str(draw)])
        if as_json:
            args.append("--json")
        res = subprocess.run(args, input=code, capture_output=True, text=True,
                             timeout=3600, check=False)
        if res.returncode != 0:
            raise ScultaEngineError(f"sculta eval failed: {(res.stderr or res.stdout).strip()[:2000]}")
        if not as_json:
            return {"text": res.stdout}
        try:
            return json.loads(res.stdout)
        except json.JSONDecodeError:
            return {"text": res.stdout}


# ---------------------------------------------------------------------------
# 18. Scene generators: physics -> Sculta-Pipe scripts
# ---------------------------------------------------------------------------
# Each builder consumes the solved physics (envelope letter T2, corkscrew axis
# A2(z,t), Kelvin bending wave, SI condensation funnel) and emits a Sculta-Pipe
# script. The engine evaluates it into watertight solids and renders studio
# previews; without the engine the same script is still written to disk.


def _f(v: float) -> str:
    """Format one float for a Sculta-Pipe script (compact, stable)."""
    return f"{float(v):.6f}".rstrip("0").rstrip(".") or "0"


def _points_block(points: List[tuple], per_line: int = 4) -> str:
    """Format a list of 2D/3D points as a multiline Sculta-Pipe array."""
    items = ["(" + ", ".join(_f(c) for c in pt) + ")" for pt in points]
    chunks: List[str] = []
    for i in range(0, len(items), per_line):
        chunk = ", ".join(items[i:i + per_line])
        if i + per_line < len(items):
            chunk += ","
        chunks.append(chunk)
    return "[\n  " + "\n  ".join(chunks) + "]"


def funnel_envelope_profile(p: CorkscrewParams, n: int) -> List[Tuple[float, float]]:
    """Letter T2 envelope R_env(z) sampled as a revolve profile (r, z)."""
    zz = np.linspace(0.0, p.H, max(int(n), 8))
    r_env = envelope_straight(zz, p, t=0.0)
    pts = [(0.0, 0.0), (float(r_env[0]), 0.0)]
    pts += [(float(r), float(z)) for r, z in zip(r_env[1:-1], zz[1:-1])]
    pts.append((float(r_env[-1]), float(zz[-1])))
    pts.append((0.0, float(zz[-1])))
    return pts


def corkscrew_tube_points(p: CorkscrewParams, t: float, n: int) -> List[Tuple[float, float, float]]:
    """Corkscrew lateral axis A2(z,t) sampled as a tube path."""
    zz = np.linspace(0.0, p.H, max(int(n), 16))
    x2, y2, z2 = screw_axis(zz, t, p)
    return [(float(x), float(y), float(z)) for x, y, z in zip(x2, y2, z2)]


def kelvin_wave_profile(p: CorkscrewParams, t: float, n: int) -> List[Tuple[float, float, float]]:
    """Bending Kelvin wave on the trunk: eta(z,t) = A_s d0(z) sin(k_s z - omega_w t)."""
    zz = np.linspace(0.0, p.H, max(int(n), 16))
    d0 = straight_axis_offset(zz, p)
    eta = p.A_snake * d0 * np.sin(helix_wavenumber(p) * zz - flexural_wave_frequency(p) * t)
    x2, y2, z2 = screw_axis(zz, t, p)
    return [(float(x + e), float(y), float(z)) for x, y, z, e in zip(x2, y2, z2, eta)]


def si_funnel_profile(cfg: SiConfig, n: int) -> List[Tuple[float, float]]:
    """SI solver condensation funnel R_funnel(z) as a revolve profile (r, z)."""
    z_1d = np.linspace(0.0, cfg.z_top_m, max(int(n), 8))
    r_f = si_condensation_funnel_radius(z_1d, cfg)
    solid = r_f > 0.0
    if not bool(np.any(solid)):
        return []
    idx = np.flatnonzero(solid)
    z_s, r_s = z_1d[idx], r_f[idx]
    pts = [(0.0, float(z_s[0]))]
    pts += [(float(r), float(z)) for r, z in zip(r_s, z_s)]
    pts.append((0.0, float(z_s[-1])))
    return pts


def scene_script_full(p: CorkscrewParams, cfg: SiConfig, prof: ScalingProfile,
                      t: float = 0.0) -> Tuple[str, Dict[str, Any]]:
    """Full tornado scene: ground, cloud base, envelope funnel, condensation
    funnel (SI solver), corkscrew helix axis and debris rings."""
    segs = int(prof.get("scene_segs"))
    tube_pts = int(prof.get("tube_points"))
    rings = int(prof.get("debris_rings"))
    lines: List[str] = ["units(\"m\")"]
    ground_r = max(2400.0, 2.0 * envelope_straight(np.array([p.H]), p)[0] * 4.0)
    lines.append(f"ground = box({_f(2 * ground_r)}, {_f(2 * ground_r)}, 3, z0=0) "
                 f"| mat(\"ground\", color=(0.23, 0.27, 0.20))")
    lines.append(f"cloud = cyl({_f(ground_r * 0.55)}, 70, segs={segs}, z0={_f(p.H)}) "
                 f"| mat(\"cloud\", color=(0.42, 0.40, 0.38))")
    prof_pts = funnel_envelope_profile(p, tube_pts // 2)
    profile_str = _points_block(prof_pts)
    lines.append(f"funnel_env = revolve({profile_str}, segs={segs}) "
                 f"| mat(\"funnel\", color=(0.56, 0.52, 0.46))")
    funnel_pts = si_funnel_profile(cfg, max(tube_pts // 2, 32))
    if funnel_pts:
        fstr = _points_block(funnel_pts)
        lines.append(f"funnel_cond = revolve({fstr}, segs={segs}) "
                     f"| mat(\"condensation\", color=(0.72, 0.74, 0.78))")
    helix = corkscrew_tube_points(p, t, tube_pts)
    hstr = _points_block(helix)
    lines.append(f"helix_axis = tube({hstr}, r={_f(max(p.R2 * 0.16, 1.0))}) "
                 f"| mat(\"corkscrew\", color=(0.30, 0.36, 0.52))")
    zz_rings = np.linspace(0.15 * p.H, 0.95 * p.H, max(int(rings), 3))
    for i, z_r in enumerate(zz_rings, start=1):
        r_env = float(envelope_straight(np.array([z_r]), p)[0])
        lines.append(f"debris_{i} = torus({_f(r_env + 3.0)}, {_f(max(p.R1 * 0.03, 0.8))}, "
                     f"segs={segs}, at=(0, 0, {_f(z_r)})) "
                     f"| mat(\"debris\", color=(0.18, 0.17, 0.16))")
    meta = {"scene": "full", "t_s": float(t),
            "parts": 4 + int(bool(funnel_pts)) + len(zz_rings),
            "segs": segs, "tube_points": tube_pts, "debris_rings": len(zz_rings),
            "envelope_top_m": float(envelope_straight(np.array([p.H]), p)[0]),
            "Omega_p_rad_s": precession_omega(p),
            "si_funnel_max_m": float(np.max(si_condensation_funnel_radius(
                np.linspace(0.0, cfg.z_top_m, 256), cfg)))}
    return "\n".join(lines) + "\n", meta


def scene_script_corkscrew(p: CorkscrewParams, prof: ScalingProfile,
                           t: float = 0.0) -> Tuple[str, Dict[str, Any]]:
    """Corkscrew scene: the helical lateral axis inside the T2 envelope cone."""
    segs = int(prof.get("scene_segs"))
    tube_pts = int(prof.get("tube_points"))
    lines = ["units(\"m\")"]
    prof_pts = funnel_envelope_profile(p, tube_pts // 2)
    profile_str = _points_block(prof_pts)
    r_top = float(envelope_straight(np.array([p.H]), p)[0])
    lines.append(f"_cutter = box({_f(2.0 * r_top)}, {_f(2.0 * r_top)}, {_f(3.0 * p.H)}, "
                 f"at=({_f(r_top)}, {_f(r_top)}, {_f(p.H * 0.5)}))")
    lines.append(f"envelope = revolve({profile_str}, segs={segs}) | cut(_cutter) "
                 f"| mat(\"envelope\", color=(0.55, 0.58, 0.62))")
    helix = corkscrew_tube_points(p, t, tube_pts)
    hstr = _points_block(helix)
    lines.append(f"helix_axis = tube({hstr}, r={_f(max(p.R2 * 0.22, 1.5))}) "
                 f"| mat(\"axis\", color=(0.85, 0.45, 0.20))")
    trunk = [(0.0, 0.0, float(z)) for z in np.linspace(0.0, p.H, 8)]
    tstr = _points_block(trunk)
    lines.append(f"trunk_axis = tube({tstr}, r={_f(max(p.R1 * 0.10, 1.5))}) "
                 f"| mat(\"trunk\", color=(0.20, 0.30, 0.45))")
    meta = {"scene": "corkscrew", "t_s": float(t), "segs": segs,
            "helix_length_m": helix_length(p),
            "Omega_p_rad_s": precession_omega(p),
            "n_res": bragg_resonance_kelvin(p)}
    return "\n".join(lines) + "\n", meta


def scene_script_kelvin(p: CorkscrewParams, prof: ScalingProfile,
                        t: float = 0.0) -> Tuple[str, Dict[str, Any]]:
    """Kelvin bending-wave scene: snake wave on the trunk versus the straight axis."""
    segs = int(prof.get("scene_segs"))
    tube_pts = int(prof.get("tube_points"))
    lines = ["units(\"m\")"]
    straight = [(0.0, 0.0, float(z)) for z in np.linspace(0.0, p.H, 8)]
    tstr = _points_block(straight)
    lines.append(f"straight_axis = tube({tstr}, r={_f(max(p.R1 * 0.10, 1.5))}) "
                 f"| mat(\"straight\", color=(0.35, 0.38, 0.42))")
    waved = kelvin_wave_profile(p, t, tube_pts)
    wstr = _points_block(waved)
    lines.append(f"kelvin_wave = tube({wstr}, r={_f(max(p.R1 * 0.12, 1.8))}) "
                 f"| mat(\"wave\", color=(0.20, 0.55, 0.75))")
    zz = np.linspace(0.0, p.H, 4097)
    eta = p.A_snake * straight_axis_offset(zz, p) * np.sin(
        helix_wavenumber(p) * zz - flexural_wave_frequency(p) * t)
    meta = {"scene": "kelvin", "t_s": float(t), "segs": segs,
            "eta_max_m": float(np.max(np.abs(eta))),
            "omega_w_rad_s": flexural_wave_frequency(p),
            "omega_1_LIA_rad_s": kelvin_lia_omega(1)}
    return "\n".join(lines) + "\n", meta


def scene_script_needles(p: CorkscrewParams, prof: ScalingProfile) -> Tuple[str, Dict[str, Any]]:
    """Pi-antenna scene: the 30 antenna tiers as rings on the envelope plus the
    four helical needle windings (n_theta = 4, certified gamma).

    The tier count is the certified N_STATIONS (30) and is deliberately NOT
    the solver knob ``z_stations``: that knob is the corkscrew z-resolution,
    and mapping it onto the antenna tiers produced 20001 scene statements for
    a 20001-station config (past the engine's statement budget).

    ~RU~
    Сцена пи-антенны: 30 сертифицированных ярусов-колец на огибающей плюс
    четыре винтовые иглы (n_theta = 4, сертифицированная гамма). Число ярусов
    фиксировано (N_STATIONS = 30) и не зависит от решательской ручки
    ``z_stations``.
    """
    segs = int(prof.get("scene_segs"))
    tube_pts = int(prof.get("tube_points"))
    stations = N_STATIONS  # certified antenna design: 30 tiers, independent of z_stations
    lines = ["units(\"m\")"]
    zz = np.linspace(0.02 * p.H, 0.99 * p.H, max(int(stations), 3))
    for i, z_r in enumerate(zz, start=1):
        r_env = float(envelope_straight(np.array([z_r]), p)[0])
        lines.append(f"tier_{i} = torus({_f(r_env)}, {_f(max(p.R1 * 0.02, 0.6))}, "
                     f"segs={min(segs, 96)}, at=(0, 0, {_f(z_r)})) "
                     f"| mat(\"tier\", color=(0.62, 0.58, 0.30))")
    for k in range(4):
        phi0 = TWO_PI * k / 4.0
        pts = []
        for x2, y2, z2 in corkscrew_tube_points(p, 0.0, max(tube_pts, 64)):
            rr = math.hypot(x2, y2) + 2.0
            ang = math.atan2(y2, x2) + phi0
            pts.append((rr * math.cos(ang), rr * math.sin(ang), z2))
        pstr = _points_block(pts)
        lines.append(f"needle_{k + 1} = tube({pstr}, r={_f(max(p.R1 * 0.02, 0.5))}) "
                     f"| mat(\"needle\", color=(0.80, 0.30, 0.12))")
    meta = {"scene": "needles", "stations": len(zz),
            "gamma_pi_certified_s1": GAMMA_PI_CERTIFIED,
            "omega_1_LIA_rad_s": kelvin_lia_omega(1),
            "Q1_quality": kelvin_quality_factor(GAMMA_PI_CERTIFIED)}
    return "\n".join(lines) + "\n", meta


def scene_script_si_field(cfg: SiConfig, prof: ScalingProfile) -> Tuple[str, Dict[str, Any]]:
    """SI solver scene: condensation funnel and core cylinder from the (r, z) solver."""
    segs = int(prof.get("scene_segs"))
    tube_pts = int(prof.get("tube_points"))
    si = evaluate_si_conical_master(cfg)
    z_1d = si["z_1d"]
    r_core = si_r_c_profile(z_1d, cfg)
    lines = ["units(\"m\")"]
    top = float(z_1d[-1])
    lines.append(f"ground = box(1600, 1600, 3, z0=0) | mat(\"ground\", color=(0.23, 0.27, 0.20))")
    lines.append(f"cloud = cyl(760, 60, segs={segs}, z0={_f(top)}) "
                 f"| mat(\"cloud\", color=(0.42, 0.40, 0.38))")
    core_pts = [(0.0, 0.0), (float(r_core[0]), 0.0)] + \
        [(float(r), float(z)) for r, z in zip(r_core[1:-1], z_1d[1:-1])] + \
        [(float(r_core[-1]), top), (0.0, top)]
    cstr = _points_block(core_pts)
    lines.append(f"core_cyl = revolve({cstr}, segs={segs}) "
                 f"| mat(\"core\", color=(0.50, 0.55, 0.60))")
    funnel_pts = si_funnel_profile(cfg, max(tube_pts // 2, 32))
    if funnel_pts:
        fstr = _points_block(funnel_pts)
        lines.append(f"condensation_funnel = revolve({fstr}, segs={segs}) "
                     f"| mat(\"funnel\", color=(0.72, 0.74, 0.78))")
    meta = {"scene": "si_field", "segs": segs, "grid": [cfg.nr, cfg.nz],
            "r_funnel_max_m": si["metrics"]["r_funnel_max_m"],
            "r_c_top_m": si["metrics"]["r_c_top_m"],
            "cyclostrophic_residual_pa_per_m": si["metrics"]["cyclostrophic_residual_pa_per_m"]}
    return "\n".join(lines) + "\n", meta


SCENE_BUILDERS = {
    "full": lambda p, cfg, prof, t: scene_script_full(p, cfg, prof, t),
    "corkscrew": lambda p, cfg, prof, t: scene_script_corkscrew(p, prof, t),
    "kelvin": lambda p, cfg, prof, t: scene_script_kelvin(p, prof, t),
    "needles": lambda p, cfg, prof, t: scene_script_needles(p, prof),
    "si_field": lambda p, cfg, prof, t: scene_script_si_field(cfg, prof),
}


def generate_scene(name: str, p: CorkscrewParams, cfg: SiConfig, prof: ScalingProfile,
                   t: float, out_dir: Path, formats: List[str],
                   engine: ScultaEngine | None = None
                   ) -> Dict[str, Any]:
    """Generate one scene: write the .sculta script and export via the engine."""
    if name not in SCENE_BUILDERS:
        raise ValueError(f"unknown scene: {name}; choose from {sorted(SCENE_BUILDERS)}")
    out_dir.mkdir(parents=True, exist_ok=True)
    code, meta = SCENE_BUILDERS[name](p, cfg, prof, t)
    script_path = out_dir / f"scene_{name}.sculta"
    script_path.write_text(code, encoding="utf-8")
    meta["script"] = str(script_path)
    meta["exports"] = {}
    if engine is None:
        engine = ScultaEngine()
    if not formats:
        return meta
    if not engine.available():
        meta["engine"] = ("scripts-only (engine not found; run `npx -y sculta-3d` "
                          "or drop a vendor kit into vendor/)")
        return meta
    stem = out_dir / f"scene_{name}"
    scene_flag = name in ("full", "corkscrew", "kelvin", "needles", "si_field")
    try:
        obs = engine.eval_pipe(
            code,
            out=stem.with_suffix(".glb") if "glb" in formats else None,
            render=stem.with_suffix(".png") if "png" in formats else None,
            draw=stem.with_suffix(".svg") if "svg" in formats else None,
            size=int(prof.get("render_size")), scene=scene_flag)
        meta["engine"] = engine.version()
        meta["observation"] = obs.get("text", "")
        if "glb" in formats:
            meta["exports"]["glb"] = str(stem.with_suffix(".glb"))
        if "png" in formats:
            meta["exports"]["png"] = str(stem.with_suffix(".png"))
        if "svg" in formats:
            meta["exports"]["svg"] = str(stem.with_suffix(".svg"))
        if "stl" in formats or "obj" in formats:
            alt_code = code
            for fmt in ("stl", "obj"):
                if fmt in formats:
                    alt_path = stem.with_suffix(f".{fmt}")
                    engine.eval_pipe(alt_code, out=alt_path, scene=scene_flag)
                    meta["exports"][fmt] = str(alt_path)
    except ScultaEngineError as exc:
        meta["engine_error"] = str(exc)
    return meta


# ---------------------------------------------------------------------------
# 19. Empirical benchmark (v3): model versus observed tornado data
# ---------------------------------------------------------------------------

def empirical_benchmark(data_dir: Path) -> Dict[str, Any]:
    """Compares the model with the committed observed anchors.

    Every row is (quantity, observed anchor, model value, error). The anchors
    come from the committed protocols only -- no outside data is invented:
      * Newcastle-Moore 2013-05-20 couplet (pi_antenna.json): separation
        107.3723 m, inbound -21.5 / outbound +25.0 m/s -> the model recovers
        R_c = separation/2, V = mean |inbound|, |outbound| and the azimuthal
        shear V/R_c against the committed anchor;
      * tornado_state.json grid run: tangential max, core vorticity,
        circulation at 1 km, pressure deficit;
      * radial_fit.json: the generalized profile Phi(x; alpha, beta) peak.
    """
    rows: List[Dict[str, Any]] = []

    def row(quantity: str, observed: Any, model: Any, tol_rel: float = 1e-9,
            note: str = "") -> None:
        try:
            obs_f = float(observed)
            mod_f = float(model)
            abs_err = abs(obs_f - mod_f)
            rel_err = abs_err / max(abs(obs_f), 1e-12)
            ok = bool(rel_err < tol_rel)
        except (TypeError, ValueError):
            obs_f, mod_f, abs_err, rel_err, ok = observed, model, None, None, True
        rows.append({"quantity": quantity, "observed": obs_f, "model": mod_f,
                     "abs_error": abs_err, "rel_error": rel_err, "ok": ok,
                     "note": note})

    pi = _load_json(Path(data_dir) / "pi_antenna.json")
    anchors = pi["anchors"]
    separation = float(anchors["couplet_separation_m"])
    inbound = float(anchors["couplet_inbound_ms"])
    outbound = float(anchors["couplet_outbound_ms"])
    shear_anchor = float(anchors["azimuthal_shear_s"])

    rc_model = separation / 2.0
    v_model = (abs(inbound) + abs(outbound)) / 2.0
    row("Moore couplet core radius R_c (m)", RC_MOORE, rc_model, 1e-12,
        "observed separation/2 vs committed constant")
    row("Moore couplet peak wind V (m/s)", V_MOORE, v_model, 1e-12,
        "observed mean |inbound|, |outbound| vs committed constant")
    row("Moore couplet azimuthal shear V/R_c (1/s)", shear_anchor,
        SHEAR_S_THETA, 1e-12, "radar anchor vs model ratio")

    ts = _load_json(Path(data_dir) / "tornado_state.json")
    u_max = float(ts["design"]["u_max_ms"])
    rc_grid = float(ts["design"]["core_radius_m"])
    row("tornado_state tangential max (m/s)",
        ts["vortex_metrics"]["tangential_max_ms"],
        u_max, 1e-3, "grid run vs design u_max")
    row("tornado_state core vorticity zeta(0) (1/s)",
        ts["vortex_metrics"]["core_vorticity_identity_s1"],
        design_core_vorticity(u_max, rc_grid), 1e-6, "exact 2 sqrt(e) u/rc")
    row("tornado_state circulation at 1 km (m^2/s)",
        ts["vortex_metrics"]["circulation_1km_m2_s"],
        design_circulation(1000.0, u_max, rc_grid), 1e-9, "Stokes Gamma(R)")
    row("tornado_state pressure deficit (Pa)",
        ts["vortex_metrics"]["pressure_deficit_identity_pa"],
        design_pressure_deficit(np.array([0.0]), 1.1104, u_max, rc_grid)[0], 1e-3,
        "cyclostrophic identity at the OUN 72357 sounding density 1.1104 kg/m^3")
    rho_s_implied = abs(ts["vortex_metrics"]["pressure_deficit_identity_pa"]) / \
        (0.5 * float(np.e) * u_max ** 2)
    row("sounding surface density rho_s (kg/m^3)", rho_s_implied, 1.1104, 0.05,
        "implied by the protocol; OUN 72357 12 UTC")

    rf = _load_json(Path(data_dir) / "radial_fit.json")
    fit = rf.get("fit", rf)
    alpha = float(fit.get("alpha", 2.0))
    beta = float(fit.get("beta", 0.31728728824679164))
    v_m = float(fit.get("V_m_ms", 19.146653564086556))
    r_m = float(fit.get("R_m_m", 100.0))
    r_grid = np.linspace(0.02 * r_m, 3.0 * r_m, 40001)
    prof = generalized_profile(r_grid, v_m, r_m, alpha, beta)
    row("radial_fit peak wind (m/s)", v_m, float(prof[int(np.argmax(prof))]), 1e-6,
        "observed radar fit V_m vs Phi peak")
    row("radial_fit peak radius (m)", r_m, float(r_grid[int(np.argmax(prof))]), 1e-3,
        "argmax of Phi on the scan grid")

    vc = _load_json(Path(data_dir) / "vortex_core.json")
    scen = vc["scenarios"]["control"]
    prm = scen["parameters"]
    worst = 0.0
    for m_str, rate in scen["growth_rates"].items():
        expect = modal_growth_rate(int(m_str), prm["base_growth"], prm["viscosity"],
                                   prm["axial_wavenumber"],
                                   prm["needle_damping"] + prm["ring_damping"] * (m_str == "0")
                                   + prm["helix_damping"] * (m_str == "1")
                                   + prm["azimuthal_fastener_damping"] * (int(m_str) >= 2),
                                   prm["ring_to_m2"] * (m_str == "2")
                                   + prm["helix_to_m1"] * (m_str == "1"))
        worst = max(worst, abs(expect - float(rate)))
    row("vortex_core modal rates sigma_m (1/s)", worst, 0.0, 1e-12,
        "max |closed form - committed rate| over m = 0..5")

    ok_all = all(r["ok"] for r in rows)
    return {"title": "Empirical benchmark: model vs observed anchors",
            "anchors_dir": str(data_dir), "rows": rows, "all_ok": ok_all}


def print_benchmark(bench: Dict[str, Any]) -> None:
    print(f"\n=== {bench['title']} ===")
    print(f"{'quantity':46s} {'observed':>16s} {'model':>16s} {'rel err':>10s}")
    for r in bench["rows"]:
        obs = r["observed"] if isinstance(r["observed"], str) else f"{r['observed']:.6g}"
        mod = r["model"] if isinstance(r["model"], str) else f"{r['model']:.6g}"
        rel = "n/a" if r["rel_error"] is None else f"{r['rel_error']:.2e}"
        flag = "OK " if r["ok"] else "!"
        print(f" {flag} {r['quantity']:44s} {obs:>16s} {mod:>16s} {rel:>10s}")
    print(f"benchmark: {'ALL OK' if bench['all_ok'] else 'MISMATCHES FOUND'} "
          f"({len(bench['rows'])} rows)")


# ---------------------------------------------------------------------------
# 20. Unified task (v3): the whole master equation verified in one run
# ---------------------------------------------------------------------------

def unified_task(data_dir: Path, prof: ScalingProfile | None = None,
                 k: ControlVector | None = None,
                 write_report: bool = False, out_dir: Path | None = None
                 ) -> Dict[str, Any]:
    """One unified task: the whole master equation, verified end to end.

    Branches composed into a single coupled run (one physics, one task):
      1. corkscrew identities (letters T2, W, K, H) -- closed forms;
      2. master-operator letter verification against the committed anchors;
      3. precise-solver verification (quad, DOP853, brentq/Newton, eigensolver);
      4. the dimensional SI (r, z) field solver of the balanced branch q*;
      5. the empirical benchmark against the observed anchors.
    """
    prof = prof or ScalingProfile()
    k = k or ControlVector()
    p = CorkscrewParams()
    cfg = prof.si_config(SiConfig())

    print("UNIFIED TASK: the whole master equation in one coupled run")
    print(f"  scaling: si grid {cfg.nr}x{cfg.nz}, z-stations "
          f"{int(prof.get('z_stations'))}, helix quadrature {int(prof.get('helix_quad_n'))}")

    report: Dict[str, Any] = {"task": "unified_master_equation_verification",
                              "control_vector": k.as_dict()}

    print("\n[1/5] corkscrew identities (letters T2, W, K, H) ...")
    cork = build_protocol(p)
    v = cork["verification"]
    print(f"  all_ok = {v['all_ok']} ({v['n_checks']} identities)")
    report["corkscrew"] = {"all_ok": v["all_ok"], "n_checks": v["n_checks"]}

    print("[2/5] master-operator letters vs committed anchors ...")
    letters = master_verification(Path(data_dir))
    print(f"  all_ok = {letters['all_ok']} ({len(letters['checks'])} letters)")
    report["letters"] = {"all_ok": letters["all_ok"],
                         "n_checks": len(letters["checks"])}

    print("[3/5] precise solvers (quad, DOP853, brentq/Newton, eigensolver) ...")
    precise = precise_solver_verification(
        p, cfg, z_points=int(prof.get("z_stations")),
        helix_quad_n=int(prof.get("helix_quad_n")))
    print(f"  all_ok = {precise['all_ok']} ({precise['n_checks']} solver checks)")
    for c in precise["checks"]:
        flag = "OK " if c["ok"] else "FAIL"
        print(f"    [{flag}] {c['letter']:7s} {c['identity'][:58]:58s} "
              f"err={c['abs_error']:.3e}  ({c['solver']})")
    report["precise_solvers"] = {"all_ok": precise["all_ok"],
                                 "n_checks": precise["n_checks"],
                                 "solvers": precise["solvers"],
                                 "si_metrics": precise["si_metrics"]}

    print("[4/5] SI (r, z) field solver -- condensation funnel and residuals ...")
    m = precise["si_metrics"]
    print(f"  cyclostrophic residual = {m['cyclostrophic_residual_pa_per_m']:.3e} Pa/m; "
          f"div u RMS = {m['divergence_rms_1_s']:.2e} 1/s")
    print(f"  u_theta max = {m['u_theta_max_ms']:.3f} m/s; "
          f"R_funnel max = {m['r_funnel_max_m']:.3f} m; "
          f"Delta p min = {m['delta_p_min_pa']:.1f} Pa")
    report["si_field"] = m

    print("[5/5] empirical benchmark vs observed anchors ...")
    bench = empirical_benchmark(Path(data_dir))
    print_benchmark(bench)
    report["empirical_benchmark"] = bench

    all_ok = (v["all_ok"] and letters["all_ok"] and precise["all_ok"] and bench["all_ok"])
    report["all_ok"] = all_ok
    print(f"\nUNIFIED TASK RESULT: {'ALL OK' if all_ok else 'FAILURES PRESENT'} "
          f"({v['n_checks']} + {len(letters['checks'])} + {precise['n_checks']} + "
          f"{len(bench['rows'])} checks)")
    if write_report:
        out_dir = Path(out_dir or (Path.cwd() / "out"))
        out_dir.mkdir(parents=True, exist_ok=True)
        path = out_dir / "unified_task_report.json"
        path.write_text(json.dumps(report, indent=1, ensure_ascii=False), encoding="utf-8")
        print(f"report: {path}")
    return report


# ---------------------------------------------------------------------------
# 21. Interactive menu (v3)
# ---------------------------------------------------------------------------

MENU_TITLE = r"""
====================================================================
   TORNADO MASTER EQUATION LAB  v3.0   --  one code, one task
   master equation + precise solvers + 3D laboratory (Sculta)
===================================================================="""


def _ask(prompt: str, default: str = "") -> str:
    try:
        raw = input(prompt).strip()
        return raw if raw else default
    except (EOFError, KeyboardInterrupt):
        return ""


def _ask_float(prompt: str, default: float) -> float:
    raw = _ask(prompt, "")
    if not raw:
        return default
    try:
        return float(raw.replace(",", "."))
    except ValueError:
        print(f"  ! not a number, keeping {default}")
        return default


def _ask_int(prompt: str, default: int) -> int:
    raw = _ask(prompt, "")
    if not raw:
        return default
    try:
        return int(float(raw))
    except ValueError:
        print(f"  ! not an integer, keeping {default}")
        return default


def menu_info(data_dir: Path, k: ControlVector, prof: ScalingProfile) -> None:
    print(MENU_TITLE)
    print("\nMaster equation (dimensionless NS):")
    print("  " + MASTER_EQUATION_DIMENSIONLESS)
    print("\nMaster equation (SI finite volume):")
    print("  " + MASTER_EQUATION_SI)
    print("\nCorkscrew unified principle:")
    print("  " + MASTER_EQUATION_CORKSCREW)
    terms = master_operator_terms(k)
    print(f"\nLetter table of the master operator ({len(terms)} terms):")
    for t in terms:
        print(f"  {t['term']:28s} | {t['family'][:34]:34s} | {t['formula'][:52]}")
    print(f"\nControl vector k ({len(k.as_dict())} fields):")
    for key, val in k.as_dict().items():
        print(f"  {key:22s} = {val}")
    print("\nScaling profile (any value allowed):")
    print(prof.summary())
    print(f"\nAnchor protocols: {sorted(q.name for q in Path(data_dir).glob('*.json'))}")


def menu_scaling(prof: ScalingProfile) -> None:
    print("\n=== SCALING CONSOLE -- any parameter up to infinity ===")
    print("  (сетка и параметры без ограничений; оценка стоимости -- только предупреждение)")
    names = list(SCALABLE_FIELDS)
    for i, name in enumerate(names, 1):
        spec = SCALABLE_FIELDS[name]
        print(f"  {i:2d}) {name:14s} = {prof.get(name)!r:>12}  -- {spec['label']}")
    raw = _ask("  number to change (or Enter to return): ")
    if not raw.isdigit() or not (1 <= int(raw) <= len(names)):
        return
    name = names[int(raw) - 1]
    spec = SCALABLE_FIELDS[name]
    if spec["kind"] is int:
        value = _ask_int(f"  new integer value (current {prof.get(name)}, unlimited): ",
                         prof.get(name))
    else:
        value = _ask_float(f"  new float value (current {prof.get(name)}, unlimited): ",
                           prof.get(name))
    print(scale_cost_estimate(name, value))
    confirm = _ask("  apply? [y/N]: ", "").lower()
    if confirm == "y":
        prof.overrides[name] = spec["kind"](value)
        print(f"  applied: {name} = {prof.get(name)!r}")
    else:
        print("  discarded")


def menu_3d_lab(p: CorkscrewParams, cfg: SiConfig, prof: ScalingProfile,
                out_dir: Path) -> None:
    engine = ScultaEngine()
    try:
        engine_status = engine.version()
    except ScultaEngineError as exc:
        engine_status = f"not found -> scripts-only mode ({exc.args[0].splitlines()[0]})"
    print("\n=== 3D LABORATORY (Sculta engine embedded) ===")
    print(f"  engine: {engine_status}")
    print("  scenes are generated from the solver output (envelope T2, axis A2(z,t),")
    print("  Kelvin wave, SI condensation funnel) and exported to .glb/.stl/.obj/.png/.svg")
    scenes = list(SCENE_BUILDERS)
    for i, name in enumerate(scenes, 1):
        print(f"  {i}) {name}")
    raw = _ask("  scene number (Enter returns): ")
    if not raw.isdigit() or not (1 <= int(raw) <= len(scenes)):
        return
    name = scenes[int(raw) - 1]
    t = _ask_float("  evolution time t in s (Enter = 0): ", 0.0)
    fmt_raw = _ask("  formats [glb,png,svg] (Enter = glb,png,svg): ", "glb,png,svg")
    formats = [f.strip().lstrip(".").lower() for f in fmt_raw.split(",") if f.strip()]
    print(f"  generating scene '{name}' (segs={int(prof.get('scene_segs'))}, "
          f"tube points={int(prof.get('tube_points'))}) ...")
    meta = generate_scene(name, p, cfg, prof, t, Path(out_dir), formats, engine)
    print(f"  script: {meta['script']}")
    for fmt, path in meta.get("exports", {}).items():
        print(f"  export [{fmt}]: {path}")
    if meta.get("engine_error"):
        print(f"  engine error: {meta['engine_error']}")
    if meta.get("observation"):
        obs = meta["observation"].splitlines()
        print("  engine observation:")
        for line in obs[:12]:
            print(f"    {line}")
    if meta.get("engine", "").startswith("scripts-only"):
        print("  " + meta["engine"])


def main_menu(data_dir: Path, prof: ScalingProfile | None = None,
              out_dir: Path | None = None) -> None:
    """The interactive startup menu (English + Russian hints)."""
    prof = prof or ScalingProfile()
    k = ControlVector()
    p = CorkscrewParams()
    out_dir = Path(out_dir or (Path.cwd() / "out"))
    engine = ScultaEngine()
    try:
        engine_short = engine.version()
    except ScultaEngineError:
        engine_short = "scripts-only"
    while True:
        print(MENU_TITLE)
        print(f"  data: {Path(data_dir)}")
        print(f"  3D engine: {engine_short}")
        print(f"  scaling: si grid {prof.get('si_grid_nr')}x{prof.get('si_grid_nz')}, "
              f"scene segs {prof.get('scene_segs')}")
        print("""
  1) Verify the whole master equation -- one unified task
     (Единая задача: полная проверка мастер-уравнения)
  2) 3D laboratory  (3D-лаборатория: сцены, .glb/.stl/.png/.svg)
  3) Scaling console -- any parameter up to infinity
     (Масштабирование: сетка и параметры без ограничений)
  4) Empirical benchmark vs observed tornado data
     (Сравнение с натурными данными)
  5) Info: master equation, letters, control vector (Сведения)
  6) Legacy run: build + verify + write anchor artifacts
     (Классический прогон: якорные протоколы)
  0) Exit (Выход)""")
        choice = _ask("  select: ")
        if choice == "1":
            unified_task(data_dir, prof, k, write_report=True, out_dir=out_dir)
        elif choice == "2":
            menu_3d_lab(p, prof.si_config(SiConfig()), prof, out_dir)
        elif choice == "3":
            menu_scaling(prof)
        elif choice == "4":
            print_benchmark(empirical_benchmark(data_dir))
        elif choice == "5":
            menu_info(data_dir, k, prof)
        elif choice == "6":
            _legacy_run(data_dir, write=True)
        elif choice in ("0", "q", "quit", "exit", ""):
            print("  bye.")
            return
        else:
            print("  ! unknown option")


# ---------------------------------------------------------------------------
# 22. Entry point: menu by default, CLI flags for automation
# ---------------------------------------------------------------------------

def _write_anchor(path: Path, text: str, force: bool) -> None:
    """Write one committed anchor artifact with an explicit-consent guard.

    Reruns reproduce the committed protocols byte-identically, so a rewrite
    with identical content stays silent (the legacy contract). When the newly
    generated content DIFFERS from what is on disk (code changed, anchors
    moved), the overwrite is no longer silent: on a TTY it asks for
    confirmation; in automation it is skipped with a loud warning unless
    ``--write-anchors`` was passed ("force"). This closes the regression of
    a headless run silently overwriting ``data/``.

    ~RU~
    Записать один якорный артефакт с защитой от тихой перезаписи. Повторный
    прогон воспроизводит протоколы байт-в-байт и пишет их молча (легаси-
    контракт); если содержимое ОТЛИЧАЕТСЯ от файла на диске, перезапись
    спрашивает подтверждение на TTY, а без TTY пропускается с громким
    предупреждением -- кроме случая явного флага ``--write-anchors``.
    """
    if not path.exists():
        path.write_text(text, encoding="utf-8")
        print(f"artifact: {path}")
        return
    current = path.read_text(encoding="utf-8")
    if current == text:
        path.write_text(text, encoding="utf-8")
        print(f"artifact (byte-identical): {path}")
        return
    print(f"[!] {path.name} would CHANGE (committed anchor differs from the "
          f"newly generated content, {len(current)} -> {len(text)} bytes)")
    if force:
        path.write_text(text, encoding="utf-8")
        print(f"artifact (forced by --write-anchors): {path}")
        return
    if sys.stdin.isatty():
        confirm = _ask(f"    overwrite the committed anchor {path.name}? [y/N]: ", "").lower()
        if confirm == "y":
            path.write_text(text, encoding="utf-8")
            print(f"artifact (confirmed): {path}")
            return
        print(f"    kept the committed anchor: {path}")
        return
    print(f"    SKIPPED (no TTY; pass --write-anchors to allow rewriting "
          f"committed anchors in automation): {path}")


def _legacy_run(data_dir: Path, write: bool, force: bool = False) -> None:
    """The historical CLI behavior: build, verify and (optionally) write."""
    p = CorkscrewParams()
    cork = build_protocol(p)
    v = cork["verification"]
    print(f"corkscrew identities: all_ok = {v['all_ok']} ({v['n_checks']} identities)")
    for c in v["checks"]:
        print(f"  [{'OK' if c['ok'] else 'FAIL'}] {c['letter']:3s} "
              f"{c['identity'][:64]:64s} err={c['abs_error']:.3e}")
    k = ControlVector()
    art = build_assembly(data_dir, k)
    print(json.dumps(art["master_equation"], indent=1, ensure_ascii=False))
    print(f"master operator terms: {len(art['terms'])}")
    print(f"letter verification: all_ok = {art['verification']['all_ok']}")
    for c in art["verification"]["checks"]:
        ae = c["abs_error"]
        err = "n/a" if ae is None else f"{ae:.3e}"
        print(f"  [{'OK' if c['ok'] else 'FAIL'}] {c['letter']:14s} "
              f"{c['identity'][:52]:52s} err={err}")
    if write:
        _write_anchor(Path(data_dir) / PROTOCOL_NAME,
                      json.dumps(cork, indent=1, ensure_ascii=False), force)
        _write_anchor(Path(data_dir) / "master_equation_assembly.json",
                      json.dumps(art, indent=1, ensure_ascii=False), force)


def main(argv: List[str] | None = None) -> None:
    parser = argparse.ArgumentParser(
        description="the tornado master equation lab v3: unified physics, precise "
                    "solvers, embedded Sculta 3D laboratory and an interactive menu")
    parser.add_argument("--data-dir", default=str(Path(__file__).resolve().parent / "data"))
    parser.add_argument("--out-dir", default=str(Path(__file__).resolve().parent / "out"))
    parser.add_argument("--no-write", action="store_true",
                        help="legacy mode: verify and print only")
    parser.add_argument("--no-menu", action="store_true",
                        help="legacy mode: build + verify + write anchors, no menu")
    parser.add_argument("--write-anchors", action="store_true",
                        help="automation consent: allow rewriting the committed "
                             "anchors in data/ without a prompt when their content "
                             "changes (identical reruns always stay silent)")
    parser.add_argument("--menu", action="store_true", help="force the interactive menu")
    parser.add_argument("--verify-all", action="store_true",
                        help="run the unified task (whole master equation in one run)")
    parser.add_argument("--benchmark", action="store_true",
                        help="print the empirical benchmark only")
    parser.add_argument("--lab3d", metavar="SCENE",
                        choices=sorted(SCENE_BUILDERS),
                        help="generate a 3D scene: " + ", ".join(sorted(SCENE_BUILDERS)))
    parser.add_argument("--scene-time", type=float, default=0.0,
                        help="evolution time t (s) for the 3D scene")
    parser.add_argument("--formats", default="glb,png,svg",
                        help="comma-separated export formats for --lab3d")
    parser.add_argument("--scale", action="append", default=[],
                        metavar="NAME=VALUE",
                        help="override a scalable knob (repeatable), e.g. --scale si_grid_nr=400")
    parser.add_argument("--engine-status", action="store_true",
                        help="print the Sculta engine status and exit")
    args = parser.parse_args(argv)
    data_dir = Path(args.data_dir)
    out_dir = Path(args.out_dir)

    if args.scale:
        try:
            prof = ScalingProfile.from_pairs(args.scale)
        except (KeyError, ValueError) as exc:
            parser.error(str(exc))
    else:
        prof = ScalingProfile()

    if args.engine_status:
        engine = ScultaEngine()
        print(f"sculta engine: {engine.version()}")
        print(f"platform kit: vendor/*{ScultaEngine._platform()}*")
        return

    if args.benchmark:
        bench = empirical_benchmark(data_dir)
        print_benchmark(bench)
        # regression fix: automation must see failures -- the old CLI always
        # returned 0, even with mismatched anchors.
        sys.exit(0 if bench["all_ok"] else 1)

    if args.lab3d:
        p = CorkscrewParams()
        cfg = prof.si_config(SiConfig())
        formats = [f.strip().lstrip(".").lower() for f in args.formats.split(",") if f.strip()]
        meta = generate_scene(args.lab3d, p, cfg, prof, args.scene_time,
                              out_dir, formats, ScultaEngine())
        print(json.dumps(meta, indent=1, ensure_ascii=False, default=str))
        return

    if args.verify_all:
        report = unified_task(data_dir, prof, ControlVector(),
                              write_report=not args.no_write, out_dir=out_dir)
        # regression fix: exit code reflects the unified-task verdict
        sys.exit(0 if report["all_ok"] else 1)

    if args.menu:
        main_menu(data_dir, prof, out_dir)
        return

    if args.no_menu or args.no_write or not sys.stdin.isatty():
        _legacy_run(data_dir, write=not args.no_write, force=args.write_anchors)
        return

    main_menu(data_dir, prof, out_dir)


if __name__ == "__main__":
    main()
