"""Exact identities of the Π-needle antenna (section 2.7). No solver."""
from __future__ import annotations

import math

import numpy as np

from pi_needles import (  # noqa: E402
    ASPECT,
    AZIMUTHAL_SHEAR_S1,
    COLLAR,
    COUPLET_SEPARATION_M,
    DURATION_S,
    GOLDEN_COLLAR_STEP,
    N_STATIONS,
    PI_A,
    PI_L,
    anisotropy,
    antenna_tensor,
    build_report,
    core_radius_m,
    director_sum,
    gamma_rate,
    golden_collar_step,
    laplacian_eigenpairs,
    lia_beta_matrix,
    needle_mu,
    neumann_laplacian,
    nonlinear_cancellation,
    physical_scales,
    ridge_index,
    spectral_certificate,
    station_angles,
    station_force,
    station_force_linear,
    structure_tensor,
    swirl_integrals,
    trajectory,
    trunk_matrix,
    vmax_consistent_ms,
)


def test_gauge_is_exact():
    assert PI_L / PI_A == ASPECT
    assert abs(PI_A - math.pi / 1200) == 0.0
    assert abs(PI_L - math.pi / 30) == 0.0
    assert abs(2 * math.pi / (2 * PI_A) - COLLAR) < 1e-9
    assert N_STATIONS == int(round(math.pi / PI_L))
    assert golden_collar_step() == GOLDEN_COLLAR_STEP == 458


def test_couplet_defines_rankine_speed():
    # shear * separation is exactly the committed inbound/outbound gap.
    gap = AZIMUTHAL_SHEAR_S1 * COUPLET_SEPARATION_M
    assert abs(gap - (25.0 - (-21.5))) < 1e-9
    assert abs(vmax_consistent_ms() - 23.25) < 1e-9
    assert abs(vmax_consistent_ms() / core_radius_m() - AZIMUTHAL_SHEAR_S1) < 1e-12


def test_antenna_is_isotropic():
    for n in (3, 4, 5, 6, 8, 12):
        for theta0 in (0.0, 0.17, 1.1, -2.4):
            angles = theta0 + 2 * math.pi * np.arange(n) / n
            tensor = antenna_tensor(angles)
            assert np.allclose(tensor, (n / 2) * np.eye(2), atol=1e-12)
            assert np.linalg.norm(director_sum(angles)) < 1e-12


def test_structure_orthogonal_and_round():
    angles = station_angles(4, helix=True, theta0=0.3)
    length = PI_L * core_radius_m()
    gram = structure_tensor(angles, length)
    assert abs(gram[2, 2]) < 1e-12
    assert abs(gram[0, 2]) < 1e-12 and abs(gram[1, 2]) < 1e-12
    assert anisotropy(gram) < 1e-9
    # every needle perpendicular to the trunk: ê_r · ê_z = 0 by construction
    assert gram[2, 2] == 0.0


def test_helix_kills_ridges():
    stacked = ridge_index(station_angles(4, helix=False), 4)
    twisted = ridge_index(station_angles(4, helix=True), 4)
    assert abs(stacked - 1.0) < 1e-12
    assert twisted < 0.05


def test_swirl_integrals_match_quadrature():
    radius = core_radius_m()
    speed = vmax_consistent_ms()
    exact = swirl_integrals(speed, radius)
    s = np.linspace(0.0, exact["length_m"], 20001)
    q = speed * radius / (radius + s)
    trap = getattr(np, "trapezoid", None) or getattr(np, "trapz")
    assert abs(trap(q, s) - exact["I1"]) / exact["I1"] < 1e-8
    assert abs(trap(q * q, s) - exact["I2"]) / exact["I2"] < 1e-8


def test_mu_matches_finite_difference():
    radius = core_radius_m()
    speed = vmax_consistent_ms()
    mu = needle_mu(speed, radius)
    eps = 1e-2
    # A single needle already feels the swirl at W = 0, so the derivative
    # is a centered difference, not F(ε)/ε.
    plus = station_force(speed, radius, np.array([0.0, eps]), n_theta=1, theta0=0.0, samples=4000)
    minus = station_force(speed, radius, np.array([0.0, -eps]), n_theta=1, theta0=0.0, samples=4000)
    deriv = (plus - minus) / (2 * eps)
    assert abs(deriv[1] - (-mu)) / mu < 2e-3
    assert abs(deriv[0]) < 1e-2 * mu
    # and the ring cancels that swirl force exactly in the linear law
    assert np.linalg.norm(station_force_linear(speed, radius, np.zeros(2), 4)) == 0.0



def test_net_force_exact_for_four_not_for_three():
    surface = math.hypot(-10.339166538283665, 0.5937473675008453)
    four = nonlinear_cancellation(4, surface)
    three = nonlinear_cancellation(3, surface)
    assert four["no_reversal"]
    assert four["relative_error"] < 1e-3
    assert three["relative_error"] > 1e-3


def test_gamma_is_drag_over_mass():
    scales = physical_scales(4)
    gamma = scales["trunk_drag_N_per_ms"] / scales["column_mass_kg"]
    assert abs(gamma - scales["gamma_s"]) / scales["gamma_s"] < 1e-12
    assert abs(gamma_rate(4, scales["V_max_ms"], scales["R_c_m"]) - scales["gamma_s"]) < 1e-15
    # density cancels: doubling the mass formula's rho and the force's rho
    # is already implied by gamma_rate not taking rho. Guard the published rate.
    assert 1e-4 < scales["gamma_s"] < 1e-2
    assert scales["e_folds_over_moore"] > 2.5
    assert scales["survival_over_moore"] < 0.1
    assert scales["volume_fraction"] < 1e-4
    assert scales["subgrid_ratio"] < 0.05
    assert abs(scales["gamma_s"] * DURATION_S - scales["e_folds_over_moore"]) < 1e-12


def test_laplacian_closed_form():
    n = N_STATIONS
    lap = neumann_laplacian(n)
    mu, vectors = laplacian_eigenpairs(n)
    assert abs(mu[0]) < 1e-15
    assert np.allclose(lap @ np.ones(n), 0.0, atol=1e-12)
    for k in range(n):
        v = vectors[:, k]
        assert np.linalg.norm(lap @ v - mu[k] * v) < 1e-8
        expect = -4.0 * math.sin(math.pi * k / (2 * n)) ** 2
        assert abs(mu[k] - expect) < 1e-12


def test_spectrum_shifts_uniformly():
    scales = physical_scales(4)
    cert = spectral_certificate(N_STATIONS, scales["gamma_s"], scales["beta_matrix_s"])
    assert cert["basis_error"] < 1e-8
    assert cert["subspace_residual"] < 1e-8
    assert abs(cert["omega_translate"]) < 1e-8
    assert cert["omega_first_bend"] > 10 * scales["gamma_s"]
    # γ = 0 keeps the Kelvin block skew: a real quadratic form vanishes.
    pure = trunk_matrix(N_STATIONS, 0.0, lia_beta_matrix(scales["V_max_ms"], scales["R_c_m"]))
    rng = np.random.default_rng(9)
    x = rng.normal(size=pure.shape[0])
    assert abs(x @ pure @ x) < 1e-8 * (x @ x)


def test_trajectory_bounds_the_ghost():
    gamma = physical_scales(4)["gamma_s"]
    w0 = 3.0
    out = trajectory(gamma, w0, np.array([0.0, DURATION_S]))
    assert abs(out["live_offset"][0]) < 1e-9
    assert abs(out["ghost_offset"][0]) < 1e-9
    assert out["live_offset"][-1] < out["ghost_offset"][-1]
    assert abs(out["live_speed"][-1] - w0 * math.exp(-gamma * DURATION_S)) < 1e-9
    # integrated live offset equals (w0/γ)(1-e^{−γT})
    expect = (w0 / gamma) * (1 - math.exp(-gamma * DURATION_S))
    assert abs(out["live_offset"][-1] - expect) < 1e-6


def test_report_is_deterministic():
    a = build_report()
    b = build_report()
    assert a["scales"]["gamma_s"] == b["scales"]["gamma_s"]
    assert a["gauge"]["golden_collar_step"] == 458
    assert a["identities"]["anisotropy"] < 1e-9
    # linear law agrees with a direct call at a second wind angle
    wind = np.array([-2.0, 1.5])
    radius = core_radius_m()
    speed = vmax_consistent_ms()
    got = station_force(speed, radius, wind, 4, theta0=1.2, samples=800)
    lin = station_force_linear(speed, radius, wind, 4)
    assert np.linalg.norm(got - lin) / np.linalg.norm(lin) < 2e-3
