"""Тесты мастер-уравнения: композиция не вносит новых замыканий."""
from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
import pytest

from master_equation import (
    PHI,
    THETA_B,
    ControlVector,
    btheta_correction,
    build_assembly,
    design_circulation,
    design_core_vorticity,
    design_core_vorticity_legacy,
    design_pressure_deficit,
    design_tangential_profile,
    generalized_profile,
    master_operator_terms,
    modal_growth_rate,
    mode_switch,
    pi_needle_gamma,
    smagorinsky_eddy_viscosity,
)


DATA = Path(__file__).resolve().parent.parent / "data"


def test_phi_and_theta_b_constants():
    assert abs(PHI - (1 + math.sqrt(5)) / 2) < 1e-15
    expected_theta = math.asin(1.0 / (4 * math.pi + 2 * math.sqrt(3)))
    assert abs(THETA_B - expected_theta) < 1e-15


def test_design_profile_peak_at_rc():
    r = np.linspace(0.0, 4.0, 40001)
    prof = design_tangential_profile(r, 30.0, 1.0)
    assert abs(r[int(np.argmax(prof))] - 1.0) < 1e-4


def test_cyclostrophic_identity_exact():
    """dΔp/dr = ρ u_θ²/r — обе стороны аналитические, без FD."""
    u_max, rc, rho = 30.0, 1875.0, 1.1104
    r = np.linspace(0.05 * rc, 4.0 * rc, 2000)
    grad = float(np.e) * rho * u_max ** 2 * (r / rc ** 2) * np.exp(-r ** 2 / rc ** 2)
    cyclo = rho * design_tangential_profile(r, u_max, rc) ** 2 / r
    assert np.max(np.abs(grad - cyclo)) < 1e-10


def test_pressure_deficit_matches_protocol_scale():
    ts = json.loads((DATA / "stage11_tornado_state.json").read_text(encoding="utf-8"))
    identity = abs(ts["vortex_metrics"]["pressure_deficit_identity_pa"])
    u_max = ts["design"]["u_max_ms"]
    rho_s = identity / (0.5 * math.e * u_max ** 2)
    assert 0.9 < rho_s < 1.3  # поверхностная плотность зондирования


def test_design_core_vorticity_exact_sqrt_e():
    """Точная ζ(0) = 2√e·u_max/rc; старая формула PDF — только для сравнения."""
    u_max, rc = 30.0, 1875.0
    exact = 2 * math.sqrt(math.e) * u_max / rc
    assert design_core_vorticity(u_max, rc) == pytest.approx(exact, rel=1e-15)
    assert design_core_vorticity_legacy(u_max, rc) == pytest.approx(2 * u_max / rc)
    assert design_core_vorticity_legacy(u_max, rc) / design_core_vorticity(u_max, rc) == pytest.approx(
        1 / math.sqrt(math.e), rel=1e-15)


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
    assert theta_eff[0] == 0.0  # гейт ниже порога
    assert 0.0 < info["theta_eff_max"] <= k.theta * k.gain


def test_pi_needle_gamma_positive():
    g = pi_needle_gamma(4, 20.0, 100.0, 1.0, 1.0, 1.0)
    assert g > 0.0 and math.isfinite(g)


def test_smagorinsky_scaling():
    rho = np.ones((2, 2))
    s = np.full((2, 2), 0.25)
    mu = smagorinsky_eddy_viscosity(rho, s, 1.0, 1.0, 1.0, 0.12)
    # |S| = sqrt(2*s_dev_sq) = sqrt(0.5); mu = rho*(Cs*Δ)^2*|S|
    expected = 0.12 ** 2 * math.sqrt(0.5)
    assert abs(mu[0, 0] - expected) < 1e-12


def test_terms_cover_all_families():
    terms = master_operator_terms(ControlVector())
    families = {t["family"] for t in terms}
    assert len(families) >= 9  # буквы привязаны к семействам единой задачи
    assert all(t.get("modules") and "formula" in t for t in terms)
    assert any("поправка b" in t["term"] for t in terms)


def test_assembly_verification_all_ok():
    art = build_assembly(DATA, ControlVector())
    assert art["verification"]["all_ok"]
    assert len(art["terms"]) >= 14
