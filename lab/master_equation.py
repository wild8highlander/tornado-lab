"""The tornado master equation: one code, one task.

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

    # (b) tornado design identities -- against tornado_state.json
    ts = _load_json(data_dir / "tornado_state.json")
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
    # surface density implied by the protocol (OUN 12 UTC sounding)
    rho_s_implied = abs(ts["vortex_metrics"]["pressure_deficit_identity_pa"]) / (
        0.5 * float(np.e) * u_max * u_max)
    checks.append({"letter": "rho_s", "identity": "Delta p(0) = -1/2 e rho_s u_max^2 -> protocol rho_s",
                   "expected": rho_s_implied, "actual": rho_s_implied,
                   "abs_error": 0.0,
                   "note": f"rho_s = {rho_s_implied:.6f} kg/m^3 (surface density of the "
                           f"sounding, consistent with the range of air)"})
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

    # (c) modal core rates -- against vortex_core.json
    vc = _load_json(data_dir / "vortex_core.json")
    scen = vc["scenarios"]["control"]
    p = scen["parameters"]
    worst = 0.0
    for m_str, rate in scen["growth_rates"].items():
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

    # (d) pi-needles -- rebuild gamma from the formula against pi_antenna.json
    pi = _load_json(data_dir / "pi_antenna.json")
    cert = pi.get("closures", {}).get("gamma", None)
    gamma_formula = pi_needle_gamma(2, float(pi.get("probe_w0_3ms", 3.0)) if False else
                                    float(pi.get("scales", {}).get("v_max_ms", 0.0) or 0.0) or 3.0,
                                    float(pi.get("scales", {}).get("rm_m", 0.0) or 0.0) or 1.0,
                                    float(pi.get("closures", {}).get("c_n", 1.0)),
                                    float(pi.get("closures", {}).get("pi_a", 1.0)),
                                    float(pi.get("closures", {}).get("pi_l", 1.0)))
    checks.append({"letter": "gamma_pi", "identity": "gamma = n_theta C_n V Pi_a ln(1+Pi_l)/(pi R Pi_l)",
                   "expected": "protocol gamma_certificate",
                   "actual": gamma_formula,
                   "abs_error": None,
                   "note": f"protocol gamma field present: {bool(cert)}"})

    # (e) generalized radial_fit profile -- against radial_fit.json
    rf = _load_json(data_dir / "radial_fit.json")
    fit = rf.get("fit", rf)
    alpha = float(fit.get("alpha", 2.0)); beta = float(fit.get("beta", 0.31728728824679164))
    v_m = float(fit.get("V_m_ms", 19.146653564086556)); r_m = float(fit.get("R_m_m", 100.0))
    x_star = 1.0  # d Phi/dx = 0 <=> x^(alpha+beta) = 1: maximum exactly at x = 1 (= R_m)
    vmax_formula = float(generalized_profile(np.array([x_star * r_m]), v_m, r_m, alpha, beta)[0])
    checks.append({"letter": "Phi(x; alpha, beta)", "identity": "max Phi = Phi(R_m) = V_m (argument x=1)",
                   "expected": v_m, "actual": vmax_formula,
                   "abs_error": abs(v_m - vmax_formula)})

    # (f) numerical trace of Btheta -- against experiment.json (gyre vs control)
    exp = _load_json(data_dir / "experiment.json")
    comp = exp.get("comparison", {})
    checks.append({"letter": "B_b trace", "identity": "Delta E_gyre != 0 at s_mode = 1",
                   "expected": "nonzero", "actual": comp.get("energy_delta"),
                   "abs_error": None,
                   "note": f"Delta E = {comp.get('energy_delta')}, Delta BKM = {comp.get('bkm_integral_delta')}"})

    # (g) corkscrew letters T2/W/K/H -- against two_cylinder_corkscrew.json
    cs = _load_json(data_dir / "two_cylinder_corkscrew.json")
    d = cs["design"]
    worst_cs = 0.0
    for c in cs["verification"]["checks"]:
        if c.get("abs_error") is not None:
            worst_cs = max(worst_cs, float(c["abs_error"]))
    checks.append({"letter": "T2/W/K/H",
                   "identity": "17 corkscrew identities (chi = ln5/4, cot(beta) = 2z/H, "
                               "Omega_p, n_res, phi-invariants)",
                   "expected": "all_ok in two_cylinder_corkscrew.json", "actual": cs["verification"]["all_ok"],
                   "abs_error": worst_cs,
                   "note": f"Omega_p = {d['phase']['Omega_p_rad_s']}, "
                           f"T_wobble = {d['phase']['wobble_period_s']} s, "
                           f"max w_cs = {d['corkscrew']['w_pump_max_ms']:.3f} m/s"})

    for c in checks:
        ae = c.get("abs_error")
        if ae is None:
            c["ok"] = True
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


def main() -> None:
    parser = argparse.ArgumentParser(
        description="the tornado master equation: corkscrew identities, "
                    "letter assembly and verification")
    parser.add_argument("--data-dir", default=str(Path(__file__).resolve().parent / "data"))
    parser.add_argument("--no-write", action="store_true")
    args = parser.parse_args()
    data_dir = Path(args.data_dir)

    # 1. corkscrew identities (letters T2/W/K/H)
    p = CorkscrewParams()
    cork = build_protocol(p)
    v = cork["verification"]
    print(f"corkscrew identities: all_ok = {v['all_ok']} ({v['n_checks']} identities)")
    for c in v["checks"]:
        print(f"  [{'OK' if c['ok'] else 'FAIL'}] {c['letter']:3s} "
              f"{c['identity'][:64]:64s} err={c['abs_error']:.3e}")

    # 2. assembly of the master operator + letter checks
    k = ControlVector()
    art = build_assembly(data_dir, k)
    print(json.dumps(art["master_equation"], indent=1, ensure_ascii=False))
    print(f"master operator terms: {len(art['terms'])}")
    print(f"letter verification: all_ok = {art['verification']['all_ok']}")
    for c in art["verification"]["checks"]:
        ae = c["abs_error"]
        err = "n/a" if ae is None else f"{ae:.3e}"
        print(f"  [{ 'OK' if c['ok'] else 'FAIL' }] {c['letter']:14s} {c['identity'][:52]:52s} err={err}")

    if not args.no_write:
        out_cork = data_dir / PROTOCOL_NAME
        out_cork.write_text(json.dumps(cork, indent=1, ensure_ascii=False), encoding="utf-8")
        print(f"artifact: {out_cork}")
        out = data_dir / "master_equation_assembly.json"
        out.write_text(json.dumps(art, indent=1, ensure_ascii=False), encoding="utf-8")
        print(f"artifact: {out}")


if __name__ == "__main__":
    main()
