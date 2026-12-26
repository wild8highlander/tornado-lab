"""Tests of the tornado master equation: one code, one task.

Covers the closed-form letter formulas, the two-cylinder corkscrew
identities and the committed anchor protocols. Every check is a closed
analytic identity; the numbers come from the design constants and from the
committed protocol ``lab/data/two_cylinder_corkscrew.json``.
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
import pytest

from master_equation import (
    ALPHA_DEG,
    BURGERS_ROTT_RPEAK_OVER_RC,
    BURGERS_ROTT_X,
    ControlVector,
    CorkscrewParams,
    GAMMA_PI_CERTIFIED,
    PHI,
    PROTOCOL_NAME,
    THETA_B,
    btheta_correction,
    bragg_resonance_kelvin,
    build_assembly,
    chirality,
    core_radius,
    design_circulation,
    design_core_vorticity,
    design_pressure_deficit,
    design_tangential_profile,
    envelope_slope_straight,
    flexural_wave_frequency,
    frenet_serret_conical_helix,
    frenet_serret_numeric,
    generalized_profile,
    helix_length,
    helix_length_quadrature,
    helix_phase,
    helix_wavenumber,
    kelvin_lia_omega,
    kelvin_quality_factor,
    lamb_oseen,
    lamb_oseen_angular_velocity,
    lamb_oseen_peak,
    local_pitch_tan_beta,
    master_operator_terms,
    mean_chirality,
    modal_growth_rate,
    mode_switch,
    pi_needle_gamma,
    pi_needle_gamma_certified,
    precession_omega,
    pumping_velocity,
    scale_params,
    screw_axis,
    smagorinsky_eddy_viscosity,
    straight_axis_offset,
    thrust_ratio,
    tremble_frequency,
)

DATA = Path(__file__).resolve().parent.parent / "data"


# ---------------------------------------------------------------------------
# Letter formulas
# ---------------------------------------------------------------------------
def test_phi_and_theta_b_constants():
    assert abs(PHI - (1 + math.sqrt(5)) / 2) < 1e-15
    expected_theta = math.asin(1.0 / (4 * math.pi + 2 * math.sqrt(3)))
    assert abs(THETA_B - expected_theta) < 1e-15


def test_design_profile_peak_at_rc():
    r = np.linspace(0.0, 4.0, 40001)
    prof = design_tangential_profile(r, 30.0, 1.0)
    assert abs(r[int(np.argmax(prof))] - 1.0) < 1e-4


def test_cyclostrophic_identity_exact():
    """d(Delta p)/dr = rho u_theta^2/r -- both sides analytic, no FD."""
    u_max, rc, rho = 30.0, 1875.0, 1.1104
    r = np.linspace(0.05 * rc, 4.0 * rc, 2000)
    grad = float(np.e) * rho * u_max ** 2 * (r / rc ** 2) * np.exp(-r ** 2 / rc ** 2)
    cyclo = rho * design_tangential_profile(r, u_max, rc) ** 2 / r
    assert np.max(np.abs(grad - cyclo)) < 1e-10


def test_pressure_deficit_matches_protocol_scale():
    ts = json.loads((DATA / "tornado_state.json").read_text(encoding="utf-8"))
    identity = abs(ts["vortex_metrics"]["pressure_deficit_identity_pa"])
    u_max = ts["design"]["u_max_ms"]
    rho_s = identity / (0.5 * math.e * u_max ** 2)
    assert 0.9 < rho_s < 1.3  # surface density of the sounding


def test_design_core_vorticity_exact_sqrt_e():
    """Exact zeta(0) = 2 sqrt(e) u_max/rc."""
    u_max, rc = 30.0, 1875.0
    exact = 2 * math.sqrt(math.e) * u_max / rc
    assert design_core_vorticity(u_max, rc) == pytest.approx(exact, rel=1e-15)


def test_generalized_profile_max_at_rm():
    v_m, r_m, alpha, beta = 19.146653564086556, 100.0, 2.0, 0.31728728824679164
    value = generalized_profile(np.array([r_m]), v_m, r_m, alpha, beta)[0]
    assert abs(value - v_m) < 1e-9


def test_modal_growth_rate_formula():
    rate = modal_growth_rate(3, 0.16, 0.012, 1.0, 0.0, 0.0)
    assert abs(rate - (0.16 - 0.012 * (1 + 9))) < 1e-12


def test_mode_switch_buttons():
    k_gyre = ControlVector(mode="gyre")
    k_control = ControlVector(mode="control")
    k_pulsed = ControlVector(mode="pulsed")
    assert mode_switch(0.0, k_gyre) == 1.0
    assert mode_switch(0.0, k_control) == 0.0
    assert mode_switch(1.0, k_pulsed) == 1.0
    assert mode_switch(3.0, k_pulsed) == 0.0


def test_btheta_gate_and_angle():
    k = ControlVector(mode="gyre")
    theta_eff, info = btheta_correction(np.array([0.0, 0.5, 2.0]), 1.0, k)
    assert theta_eff[0] == 0.0  # below the gate threshold
    assert 0.0 < info["theta_eff_max"] <= k.theta * k.gain


def test_pi_needle_gamma_positive():
    g = pi_needle_gamma(4, 20.0, 100.0, 1.0, 1.0, 1.0)
    assert g > 0.0 and math.isfinite(g)


def test_smagorinsky_scaling():
    rho = np.ones((2, 2))
    s = np.full((2, 2), 0.25)
    mu = smagorinsky_eddy_viscosity(rho, s, 1.0, 1.0, 1.0, 0.12)
    # |S| = sqrt(2*s_dev_sq) = sqrt(0.5); mu = rho*(Cs*Delta)^2*|S|
    expected = 0.12 ** 2 * math.sqrt(0.5)
    assert abs(mu[0, 0] - expected) < 1e-12


def test_assembly_verification_all_ok():
    art = build_assembly(DATA, ControlVector())
    assert art["verification"]["all_ok"]
    assert len(art["terms"]) >= 14


def test_terms_cover_all_families():
    terms = master_operator_terms(ControlVector())
    families = {t["family"] for t in terms}
    assert len(families) >= 9  # letters are tied to the families of the task
    assert all(t.get("modules") and "formula" in t for t in terms)
    assert any("b-correction" in t["term"] for t in terms)


# ---------------------------------------------------------------------------
# Corkscrew primitives
# ---------------------------------------------------------------------------
def _params() -> CorkscrewParams:
    return CorkscrewParams()


def test_burgers_rott_peak_constant():
    """Lamb-Oseen peak: r_peak/Rc = sqrt(x*), x*: e^x = 1+2x (1.1209 R0)."""
    x = BURGERS_ROTT_X
    assert math.exp(x) - (1.0 + 2.0 * x) < 1e-12  # root of the equation
    assert BURGERS_ROTT_RPEAK_OVER_RC == pytest.approx(1.1209064227785341, rel=1e-12)


def test_lamb_oseen_peak_matches_design():
    """V_peak1 = 83.7939 m/s -- the design constant."""
    p = _params()
    r_pk, v_pk = lamb_oseen_peak(p.Gamma1, p.R1)
    assert r_pk == pytest.approx(1.1209064227785341 * p.R1, rel=1e-12)
    assert v_pk == pytest.approx(83.79387850108918, rel=1e-12)


def test_core_diffusion_exact_ns_law():
    """Exact Navier-Stokes core-diffusion law R_c^2(t) = R_c0^2 + 4 nu t."""
    p = _params()
    t = 137.5
    assert core_radius(p.R1, p.nu, t) ** 2 == pytest.approx(
        p.R1 ** 2 + 4.0 * p.nu * t, rel=1e-14)


def test_phi_circulation_ratio():
    """Golden-ratio relation: Gamma2/Gamma1 = 1/phi."""
    p = _params()
    assert p.Gamma2 / p.Gamma1 == pytest.approx(1.0 / PHI, rel=1e-15)


def test_precession_matches_design_constant():
    """Omega_p = kappa_w Gamma1/(2 pi R1^2) = 0.2626056561016273 rad/s."""
    p = _params()
    assert precession_omega(p) == pytest.approx(0.2626056561016273, rel=1e-15)
    assert 2 * math.pi / precession_omega(p) == pytest.approx(23.926313699610567, rel=1e-12)
    assert tremble_frequency(p) == pytest.approx(6.0 * precession_omega(p))
    assert flexural_wave_frequency(p) == pytest.approx(0.8 * precession_omega(p))


def test_chirality_max_at_midheight_45deg():
    """chi(H/2) = 1/2 exactly; beta(H/2) = 45 deg (the chirality optimum)."""
    p = _params()
    chi = chirality(np.array([p.H / 2.0]), p)
    assert float(chi[0]) == pytest.approx(0.5, abs=1e-15)
    beta_mid = math.atan(float(local_pitch_tan_beta(np.array([p.H / 2.0]), p)[0]))
    assert math.degrees(beta_mid) == pytest.approx(45.0, abs=1e-12)


def test_chirality_closed_form_along_cone():
    """chi(z) = sin(beta) cos(beta) = 2Hz/(4z^2+H^2) over the full height (no fitting)."""
    p = _params()
    zz = np.linspace(1e-6, p.H, 50001)
    beta = np.arctan(local_pitch_tan_beta(zz, p))
    assert np.max(np.abs(chirality(zz, p) - np.sin(beta) * np.cos(beta))) < 1e-12


def test_mean_chirality_ln5_over_4():
    """<chi> = ln(5)/4 -- exact antiderivative of (1/H) integral 2Hz/(4z^2+H^2) dz."""
    p = _params()
    assert mean_chirality(p) == pytest.approx(math.log(5.0) / 4.0, rel=1e-15)
    from scipy.integrate import quad
    integral, _ = quad(lambda z: float(chirality(np.array([z]), p)[0]), 0.0, p.H)
    assert integral / p.H == pytest.approx(math.log(5.0) / 4.0, rel=1e-10)


def test_thrust_ratio_linear_and_parity():
    """cot(beta)(z) = 2z/H: 0 at the ground, 1 at mid-height (force parity), 2 at the cloud."""
    p = _params()
    vals = thrust_ratio(np.array([0.0, p.H / 2.0, p.H]), p)
    assert float(vals[0]) == 0.0
    assert float(vals[1]) == pytest.approx(1.0, abs=1e-15)
    assert float(vals[2]) == pytest.approx(2.0, abs=1e-15)


def test_envelope_invariant_under_winding():
    """The winding does not change the envelope: |A2(z,t)| = z tan(alpha) for any t."""
    p = _params()
    zz = np.linspace(0.0, p.H, 2001)
    for t in (0.0, 61.0, 137.5):
        x2, y2, _ = screw_axis(zz, t, p)
        assert np.max(np.abs(np.hypot(x2, y2) - straight_axis_offset(zz, p))) < 1e-10
    assert envelope_slope_straight(p) == pytest.approx(math.tan(math.radians(ALPHA_DEG)))


def test_helix_phase_transport():
    """Phase psi = k_h z - sigma Omega_p t; k_h H = 2/tan(alpha); phase speed Omega_p/k_h."""
    p = _params()
    kh = helix_wavenumber(p)
    assert kh * p.H == pytest.approx(2.0 / p.tan_alpha, rel=1e-15)
    psi = helix_phase(np.array([p.H]), 10.0, p)
    assert float(psi[0]) == pytest.approx(kh * p.H - 10.0 * precession_omega(p), rel=1e-15)


def test_frenet_serret_closed_vs_numeric():
    """Curvature/torsion of the conical helix: closed forms = FD geometry."""
    p = _params()
    theta_mid = helix_wavenumber(p) * p.H / 2.0
    k_c, t_c = frenet_serret_conical_helix(theta_mid, p)
    k_n, t_n = frenet_serret_numeric(theta_mid, p)
    assert k_c == pytest.approx(k_n, rel=1e-5)
    assert t_c == pytest.approx(t_n, rel=1e-5)


def test_helix_length_closed_vs_quadrature():
    """L_helix: closed form (asinh) = independent quadrature."""
    p = _params()
    assert helix_length(p) == pytest.approx(helix_length_quadrature(p), rel=1e-10)
    assert helix_length(p) > p.H / math.cos(math.radians(ALPHA_DEG))  # the helix is longer than the straight axis


def test_phi_ladder_self_similarity():
    """Phi-ladder: chi, cot(beta), k_h H, tan(alpha), Gamma2/Gamma1, n_res are invariant; period x phi."""
    p = _params()
    for s in (PHI, PHI * PHI):
        pp = scale_params(p, s)
        assert float(chirality(np.array([pp.H / 2.0]), pp)[0]) == pytest.approx(0.5, abs=1e-15)
        assert float(thrust_ratio(np.array([pp.H / 2.0]), pp)[0]) == pytest.approx(1.0, abs=1e-15)
        assert helix_wavenumber(pp) * pp.H == pytest.approx(helix_wavenumber(p) * p.H, rel=1e-12)
        assert envelope_slope_straight(pp) == pytest.approx(envelope_slope_straight(p), rel=1e-15)
        assert pp.Gamma2 / pp.Gamma1 == pytest.approx(p.Gamma2 / p.Gamma1, rel=1e-15)
        # the wobble period grows as x S
        assert 2 * math.pi / precession_omega(pp) == pytest.approx(
            2 * math.pi / precession_omega(p) * s, rel=1e-12)
    # winds are preserved on the ladder (V_peak = 83.8 m/s on every rung)
    for s in (PHI, PHI * PHI):
        pp = scale_params(p, s)
        assert lamb_oseen_peak(pp.Gamma1, pp.R1)[1] == pytest.approx(83.79387850108918, rel=1e-10)


def test_kelvin_lia_spectrum_and_gamma_certificate():
    """Kelvin LIA spectrum and the pi-antenna certificate: omega_1 = 1.2862070 rad/s, Q1 = 936.87."""
    assert kelvin_lia_omega(1) == pytest.approx(1.2862070369784493, rel=1e-9)
    assert kelvin_lia_omega(0) == 0.0
    assert pi_needle_gamma_certified() == pytest.approx(GAMMA_PI_CERTIFIED, rel=1e-15)
    assert kelvin_quality_factor(GAMMA_PI_CERTIFIED) == pytest.approx(936.8651239530855, rel=1e-9)


def test_bragg_synchronism_between_modes_3_and_4():
    """n_res = 2/(pi tan(alpha)) = 3.6105 -- between Kelvin modes 3 and 4, outside n = 1."""
    p = _params()
    n_res = bragg_resonance_kelvin(p)
    assert n_res == pytest.approx(2.0 / (math.pi * p.tan_alpha), rel=1e-15)
    assert 3.0 < n_res < 4.0


def test_pumping_positive_and_bounded():
    """Corkscrew pumping: 0 < w_cs <= (1/2) u_theta2(0); maximum in the lower half of the cone."""
    p = _params()
    zz = np.linspace(1e-6, p.H, 20001)
    w = pumping_velocity(zz, p)
    u_th2_ground = lamb_oseen_peak(p.Gamma2, p.R2)[1]
    assert float(np.min(w)) >= 0.0
    assert float(np.max(w)) <= 0.5 * u_th2_ground
    assert zz[int(np.argmax(w))] < p.H / 2.0  # below mid-height (chi decays upward)


def test_differential_rotation_winds_screw():
    """Winding mechanism: Omega_1(r) is differential -- the top of the spiral
    outruns the base (the tilt winds up, it is not carried rigidly)."""
    p = _params()
    rr = np.array([p.R1, 2.0 * p.R1, 4.0 * p.R1])
    omega = lamb_oseen_angular_velocity(rr, p.Gamma1, p.R1)
    assert omega[0] > omega[1] > omega[2] > 0.0  # monotone decay
    r = np.linspace(1e-3, 200.0, 20000)
    u_t = lamb_oseen(r, p.Gamma1, p.R1)
    # Stokes circulation of the Lamb-Oseen field:
    assert u_t * r == pytest.approx(
        p.Gamma1 / (2.0 * math.pi) * (1.0 - np.exp(-r ** 2 / p.R1 ** 2)), rel=1e-12)


# ---------------------------------------------------------------------------
# Committed protocols and the assembly
# ---------------------------------------------------------------------------
def test_corkscrew_protocol_all_ok():
    """The corkscrew protocol is committed and all 17 identities in it are OK."""
    art = json.loads((DATA / PROTOCOL_NAME).read_text(encoding="utf-8"))
    assert art["verification"]["all_ok"] is True
    assert art["verification"]["n_checks"] == 17
    for c in art["verification"]["checks"]:
        assert c["ok"] is True, c["identity"]


def test_master_equation_carries_corkscrew_letters():
    """The master equation carries the corkscrew letters and the assembly is all_ok."""
    import master_equation as me
    terms = me.master_operator_terms(me.ControlVector())
    fams = [t["term"] for t in terms]
    assert any("T2" in t for t in fams)
    assert any("W" in t for t in fams)
    assert any("K" in t for t in fams)
    assert any("H" in t for t in fams)
    assert len(terms) >= 20
    art = me.build_assembly(DATA, me.ControlVector())
    assert art["verification"]["all_ok"]
    assert "corkscrew_unified_principle" in art["master_equation"]
