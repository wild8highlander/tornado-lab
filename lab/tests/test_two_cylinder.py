"""Тесты двухцилиндрового штопора: углубление двухцилиндровой системы.

Все проверки — замкнутые аналитические тождества (частицы/RK4 родительского
research-пакета не воспроизводятся). Числа — из протокола
`lab/data/stage13_two_cylinder_corkscrew.json` и дизайна
`research/two_cylinder_tornado/results/results.json`.
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
import pytest

from two_cylinder import (
    ALPHA_DEG,
    BURGERS_ROTT_RPEAK_OVER_RC,
    BURGERS_ROTT_X,
    CorkscrewParams,
    GAMMA_PI_CERTIFIED,
    PHI,
    PROTOCOL_NAME,
    bragg_resonance_kelvin,
    chirality,
    core_radius,
    envelope_slope_straight,
    flexural_wave_frequency,
    frenet_serret_conical_helix,
    frenet_serret_numeric,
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
    mean_chirality,
    pi_needle_gamma_certified,
    precession_omega,
    pumping_velocity,
    scale_params,
    screw_axis,
    straight_axis_offset,
    thrust_ratio,
    tremble_frequency,
)

DATA = Path(__file__).resolve().parent.parent / "data"


def _params() -> CorkscrewParams:
    return CorkscrewParams()


def test_burgers_rott_peak_constant():
    """Пик Лэмба–Озеена: r_peak/Rc = √x*, x*: e^x = 1+2x (репо: 1.1209·R0)."""
    x = BURGERS_ROTT_X
    assert math.exp(x) - (1.0 + 2.0 * x) < 1e-12  # корень уравнения
    assert BURGERS_ROTT_RPEAK_OVER_RC == pytest.approx(1.1209064227785341, rel=1e-12)


def test_lamb_oseen_peak_matches_parent_design():
    """V_peak1 = 83.7939 м/с — дизайн-константа родителя (results.json)."""
    p = _params()
    r_pk, v_pk = lamb_oseen_peak(p.Gamma1, p.R1)
    assert r_pk == pytest.approx(1.1209064227785341 * p.R1, rel=1e-12)
    assert v_pk == pytest.approx(83.79387850108918, rel=1e-12)


def test_core_diffusion_exact_ns_law():
    """Точный НС-закон диффузии ядра R_c²(t) = R_c0² + 4νt."""
    p = _params()
    t = 137.5
    assert core_radius(p.R1, p.nu, t) ** 2 == pytest.approx(
        p.R1 ** 2 + 4.0 * p.nu * t, rel=1e-14)


def test_phi_circulation_ratio():
    """φ-связь родителя: Γ₂/Γ₁ = 1/φ."""
    p = _params()
    assert p.Gamma2 / p.Gamma1 == pytest.approx(1.0 / PHI, rel=1e-15)


def test_precession_matches_parent_anchor():
    """Ω_p = κ_w·Γ₁/(2πR₁²) = 0.2626056561016273 рад/с — якорь родителя."""
    p = _params()
    assert precession_omega(p) == pytest.approx(0.2626056561016273, rel=1e-15)
    assert 2 * math.pi / precession_omega(p) == pytest.approx(23.926313699610567, rel=1e-12)
    assert tremble_frequency(p) == pytest.approx(6.0 * precession_omega(p))
    assert flexural_wave_frequency(p) == pytest.approx(0.8 * precession_omega(p))


def test_chirality_max_at_midheight_45deg():
    """χ(H/2) = 1/2 ровно; β(H/2) = 45° (оптимум SCREW_THREAD_THEORY §5)."""
    p = _params()
    chi = chirality(np.array([p.H / 2.0]), p)
    assert float(chi[0]) == pytest.approx(0.5, abs=1e-15)
    beta_mid = math.atan(float(local_pitch_tan_beta(np.array([p.H / 2.0]), p)[0]))
    assert math.degrees(beta_mid) == pytest.approx(45.0, abs=1e-12)


def test_chirality_closed_form_along_cone():
    """χ(z) = sinβ·cosβ ≡ 2Hz/(4z²+H²) на всей высоте (без подгонки)."""
    p = _params()
    zz = np.linspace(1e-6, p.H, 50001)
    beta = np.arctan(local_pitch_tan_beta(zz, p))
    assert np.max(np.abs(chirality(zz, p) - np.sin(beta) * np.cos(beta))) < 1e-12


def test_mean_chirality_ln5_over_4():
    """⟨χ⟩ = ln(5)/4 — точная первообразная (1/H)∫ 2Hz/(4z²+H²) dz."""
    p = _params()
    assert mean_chirality(p) == pytest.approx(math.log(5.0) / 4.0, rel=1e-15)
    from scipy.integrate import quad
    integral, _ = quad(lambda z: float(chirality(np.array([z]), p)[0]), 0.0, p.H)
    assert integral / p.H == pytest.approx(math.log(5.0) / 4.0, rel=1e-10)


def test_thrust_ratio_linear_and_parity():
    """cotβ(z) = 2z/H: 0 у земли, 1 в середине (паритет сил), 2 на облаке."""
    p = _params()
    vals = thrust_ratio(np.array([0.0, p.H / 2.0, p.H]), p)
    assert float(vals[0]) == 0.0
    assert float(vals[1]) == pytest.approx(1.0, abs=1e-15)
    assert float(vals[2]) == pytest.approx(2.0, abs=1e-15)


def test_envelope_invariant_under_winding():
    """Намотка не меняет огибающую: |A₂(z,t)| = z·tanα при любом t."""
    p = _params()
    zz = np.linspace(0.0, p.H, 2001)
    for t in (0.0, 61.0, 137.5):
        x2, y2, _ = screw_axis(zz, t, p)
        assert np.max(np.abs(np.hypot(x2, y2) - straight_axis_offset(zz, p))) < 1e-10
    assert envelope_slope_straight(p) == pytest.approx(math.tan(math.radians(ALPHA_DEG)))


def test_helix_phase_transport():
    """Фаза ψ = k_h·z − σ·Ω_p·t; k_h·H = 2/tanα; фазовая скорость Ω_p/k_h."""
    p = _params()
    kh = helix_wavenumber(p)
    assert kh * p.H == pytest.approx(2.0 / p.tan_alpha, rel=1e-15)
    psi = helix_phase(np.array([p.H]), 10.0, p)
    assert float(psi[0]) == pytest.approx(kh * p.H - 10.0 * precession_omega(p), rel=1e-15)


def test_frenet_serret_closed_vs_numeric():
    """Кривизна/кручение конической спирали: закрытые формы = FD-геометрия."""
    p = _params()
    theta_mid = helix_wavenumber(p) * p.H / 2.0
    k_c, t_c = frenet_serret_conical_helix(theta_mid, p)
    k_n, t_n = frenet_serret_numeric(theta_mid, p)
    assert k_c == pytest.approx(k_n, rel=1e-5)
    assert t_c == pytest.approx(t_n, rel=1e-5)


def test_helix_length_closed_vs_quadrature():
    """L_helix: замкнутая форма (asinh) = независимая квадратура."""
    p = _params()
    assert helix_length(p) == pytest.approx(helix_length_quadrature(p), rel=1e-10)
    assert helix_length(p) > p.H / math.cos(math.radians(ALPHA_DEG))  # спираль длиннее прямой


def test_phi_ladder_self_similarity():
    """φ-лестница: χ, cotβ, k_h·H, tanα, Γ₂/Γ₁, n_res инвариантны; период ×φ."""
    p = _params()
    for s in (PHI, PHI * PHI):
        pp = scale_params(p, s)
        assert float(chirality(np.array([pp.H / 2.0]), pp)[0]) == pytest.approx(0.5, abs=1e-15)
        assert float(thrust_ratio(np.array([pp.H / 2.0]), pp)[0]) == pytest.approx(1.0, abs=1e-15)
        assert helix_wavenumber(pp) * pp.H == pytest.approx(helix_wavenumber(p) * p.H, rel=1e-12)
        assert envelope_slope_straight(pp) == pytest.approx(envelope_slope_straight(p), rel=1e-15)
        assert pp.Gamma2 / pp.Gamma1 == pytest.approx(p.Gamma2 / p.Gamma1, rel=1e-15)
        # период болтанки растёт ×S (как измерено в родителе: 23.93→38.71→62.64)
        assert 2 * math.pi / precession_omega(pp) == pytest.approx(
            2 * math.pi / precession_omega(p) * s, rel=1e-12)
    # ветра сохраняются на лестнице (родитель: V_peak = 83.8 м/с на всех ступенях)
    for s in (PHI, PHI * PHI):
        pp = scale_params(p, s)
        assert lamb_oseen_peak(pp.Gamma1, pp.R1)[1] == pytest.approx(83.79387850108918, rel=1e-10)


def test_kelvin_lia_spectrum_and_gamma_certificate():
    """Спектр Кельвина LIA и сертификат Π-антенны: ω₁ = 1.2862070 рад/с, Q₁ = 936.87."""
    assert kelvin_lia_omega(1) == pytest.approx(1.2862070369784493, rel=1e-9)
    assert kelvin_lia_omega(0) == 0.0
    assert pi_needle_gamma_certified() == pytest.approx(GAMMA_PI_CERTIFIED, rel=1e-15)
    assert kelvin_quality_factor(GAMMA_PI_CERTIFIED) == pytest.approx(936.8651239530855, rel=1e-9)


def test_bragg_synchronism_between_modes_3_and_4():
    """n_res = 2/(π·tanα) = 3.6105 — между модами Кельвина 3 и 4, вне n = 1."""
    p = _params()
    n_res = bragg_resonance_kelvin(p)
    assert n_res == pytest.approx(2.0 / (math.pi * p.tan_alpha), rel=1e-15)
    assert 3.0 < n_res < 4.0


def test_pumping_positive_and_bounded():
    """Подкачка штопора: 0 < w_cs ≤ ½·u_θ2(0); максимум в нижней половине конуса."""
    p = _params()
    zz = np.linspace(1e-6, p.H, 20001)
    w = pumping_velocity(zz, p)
    u_th2_ground = lamb_oseen_peak(p.Gamma2, p.R2)[1]
    assert float(np.min(w)) >= 0.0
    assert float(np.max(w)) <= 0.5 * u_th2_ground
    assert zz[int(np.argmax(w))] < p.H / 2.0  # ниже середины (χ падает кверху)


def test_differential_rotation_winds_screw():
    """Механизм намотки: Ω₁(r) дифференциальна — вершина спирали обгоняет
    основание (наклон наматывается, а не переносится твёрдо)."""
    p = _params()
    rr = np.array([p.R1, 2.0 * p.R1, 4.0 * p.R1])
    omega = lamb_oseen_angular_velocity(rr, p.Gamma1, p.R1)
    assert omega[0] > omega[1] > omega[2] > 0.0  # монотонное убывание
    # поле Лэмба–Озеена бездивергентно в θ-плоскости (проверка формы)
    r = np.linspace(1e-3, 200.0, 20000)
    u_t = lamb_oseen(r, p.Gamma1, p.R1)
    # u_θ·r = Γ/(2π)·(1−e^{−r²/Rc²}) → d(u_θ·r)/dr·... циркуляция Стокса:
    assert u_t * r == pytest.approx(
        p.Gamma1 / (2.0 * math.pi) * (1.0 - np.exp(-r ** 2 / p.R1 ** 2)), rel=1e-12)


def test_stage13_protocol_all_ok():
    """Протокол stage13 закоммичен и все 17 тождеств в нём OK."""
    art = json.loads((DATA / PROTOCOL_NAME).read_text(encoding="utf-8"))
    assert art["verification"]["all_ok"] is True
    assert art["verification"]["n_checks"] == 17
    for c in art["verification"]["checks"]:
        assert c["ok"] is True, c["identity"]


def test_master_equation_carries_corkscrew_letters():
    """Мастер-уравнение несёт штопорные буквы и сборка all_ok."""
    import master_equation as me
    terms = me.master_operator_terms(me.ControlVector())
    fams = [t["term"] for t in terms]
    assert any("𝓣₂" in t for t in fams)
    assert any("𝓦" in t for t in fams)
    assert any("𝓚" in t for t in fams)
    assert any("𝓗" in t for t in fams)
    assert len(terms) >= 20
    art = me.build_assembly(DATA, me.ControlVector())
    assert art["verification"]["all_ok"]
    assert "corkscrew_unified_principle" in art["master_equation"]
