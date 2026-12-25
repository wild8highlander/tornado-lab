"""Tornado construction set tests.

The brick constructs balanced tornado states on the repository lattice: the
closed-form cyclostrophic deficit, the discrete pressure-response operator,
the exact holding force and the linear spectrum through the repaired 2.2
matrix.  The surface-heat-flux mixin (2.6b) is pinned by the exact energy
injection rate and the F = 0 bit parity.
"""
import math
import sys
from pathlib import Path

import numpy as np
import pytest

_LAB = Path(__file__).resolve().parents[1]
_REPO = _LAB.parent
for _path in (str(_LAB), str(_LAB / "unified")):
    if _path not in sys.path:
        sys.path.insert(0, _path)

from atmospheric_fv import AtmosphericFiniteVolume  # noqa: E402
from moisture import MoistAtmosphericFiniteVolume  # noqa: E402
from tornado_state import (  # noqa: E402
    SurfaceHeatedAtmosphere, azimuthal_velocity, build_tornado_state,
    circulation_at, core_vorticity, core_vorticity_legacy, holding_force,
    holding_force_tracer, build_warm_core_state, warm_core_comparison,
    linear_growth_bound, pressure_deficit_profile, pressure_response_operator,
    residual_decomposition, step_held, tangential_profile)

SOUNDING_CSV = _REPO / "empirical" / "data" / "curated" / "moore_soundings.csv"
UTC_12 = "2013-05-20T12:00:00Z"


def dry_sim(**extra):
    cfg = {"nx": 8, "ny": 8, "nz": 8, "moisture": False, "ambient_wind": False,
           "periodic_horizontal": True, "top_boundary": "moving_wall",
           "characteristic_boundaries": False, "les_enabled": False,
           "dynamic_viscosity_pa_s": 1e-30}
    cfg.update(extra)
    return AtmosphericFiniteVolume(cfg)


def moist_sim(**extra):
    cfg = {"nx": 8, "ny": 8, "nz": 8,
           "sounding_csv": str(SOUNDING_CSV), "sounding_utc": UTC_12,
           "moisture": True, "ambient_wind": False,
           "periodic_horizontal": True, "top_boundary": "moving_wall",
           "characteristic_boundaries": False, "les_enabled": False}
    cfg.update(extra)
    return MoistAtmosphericFiniteVolume(cfg)


def rest_state(sim):
    """The exact resting atmosphere (no seed): the discrete equilibrium."""
    return sim._conservative(np.array(sim.rho_bg3, copy=True),
                             np.zeros((3,) + sim.rho_bg3.shape),
                             np.array(sim.p_bg3, copy=True))


def test_profile_identities():
    """dp/dr = rho u_theta^2/r holds in closed form; core vorticity identity."""
    r = np.linspace(50.0, 3000.0, 200)
    u_max, rc, rho = 30.0, 1000.0, 1.1
    u = tangential_profile(r, u_max, rc)
    h = 1e-3
    dpdr = (pressure_deficit_profile(r + h, rho, u_max, rc)
            - pressure_deficit_profile(r - h, rho, u_max, rc)) / (2 * h)
    assert np.max(np.abs(dpdr - rho * u ** 2 / r)) < 1e-7 * np.max(np.abs(dpdr))
    # exact solid-body limit of the shifted profile; legacy PDF value kept only
    # for comparison (differs by 1/sqrt(e))
    exact = 2 * math.sqrt(math.e) * u_max / rc
    assert core_vorticity(u_max, rc) == pytest.approx(exact, rel=1e-15)
    assert core_vorticity_legacy(u_max, rc) == pytest.approx(2 * u_max / rc)
    assert core_vorticity(u_max, rc) / math.sqrt(math.e) == pytest.approx(
        2 * u_max / rc, rel=1e-15)
    # finite-difference vorticity of the design profile at small radius
    eps = 1e-4 * rc
    u_eps = tangential_profile(np.array([eps]), u_max, rc)[0]
    assert (2.0 * u_eps / eps) == pytest.approx(exact, rel=1e-3)
    # the far-field pressure returns to the reference
    far = pressure_deficit_profile(np.array([20.0 * rc]), rho, u_max, rc)[0]
    assert abs(far) < 1e-12 * abs(pressure_deficit_profile(
        np.array([0.0]), rho, u_max, rc)[0])


def test_circulation_is_stokes_identity():
    u_max, rc = 30.0, 600.0
    for radius in (100.0, rc, 1000.0, 3000.0):
        u_t = tangential_profile(np.array([radius]), u_max, rc)[0]
        assert circulation_at(radius, u_max, rc) == pytest.approx(
            2 * np.pi * radius * u_t, rel=1e-14)
    assert circulation_at(0.0, u_max, rc) == 0.0


def test_pressure_response_operator_matches_finite_difference():
    """d(rhs_m)/dp is the derived centred/wall response operator."""
    sim = dry_sim()
    vel, rr = azimuthal_velocity(sim, 30.0, 2000.0)
    rho0 = np.array(sim.rho_bg3, copy=True)
    p0 = np.array(sim.p_bg3, copy=True)
    rng = np.random.default_rng(3)
    # smooth depth-uniform pressure perturbation (1 Pa scale)
    delta = rng.standard_normal(rr[:, :, 0].shape) * 1.0
    delta = np.broadcast_to(delta[:, :, None], rr.shape).copy()
    q_plus = sim._conservative(rho0, vel, p0 + delta)
    q_minus = sim._conservative(rho0, vel, p0 - delta)
    fd = ((sim.rhs(q_plus) - sim.rhs(q_minus)) / 2.0)[1:4]
    pred = (pressure_response_operator(sim) @ delta.ravel()).reshape(3, 8, 8, 8)
    rel = np.linalg.norm(pred - fd) / max(np.linalg.norm(fd), 1e-30)
    assert rel < 0.05, f"pressure response relative error {rel:.3e}"


def test_balanced_state_w_momentum_is_exact():
    """A depth-uniform deficit leaves the well-balanced z rows untouched."""
    sim = moist_sim()
    q, meta = build_tornado_state(sim, u_max=30.0, rc=2000.0, corrections=2)
    assert meta["residual_after"]["w_momentum_rms"] < 1e-9


def test_residual_pieces_and_deficit_identity():
    """The two face-flux pieces are O(1) and largely cancel at a resolved
    vortex (the scheme's numerical viscosity); the closed-form deficit stays
    near its identity after the discrete corrections."""
    sim = moist_sim()
    q, meta = build_tornado_state(sim, u_max=30.0, rc=2000.0, corrections=2)
    dec = residual_decomposition(sim, q)
    pieces = dec["central_momentum_rms"] + dec["dissipation_momentum_rms"]
    assert dec["full_momentum_rms"] < 0.25 * pieces
    # the physical centripetal forcing scale
    forcing = float(np.mean(sim.rho_bg3[:, :, 0])) * meta["u_max_design_ms"] ** 2 \
        / meta["core_radius_design_m"]
    assert dec["full_momentum_rms"] < 2.0 * forcing
    assert abs(meta["pressure_deficit_center_pa"]
               - meta["pressure_deficit_identity_pa"]) \
        < 0.15 * abs(meta["pressure_deficit_identity_pa"])


def test_holding_force_makes_exact_fixed_point():
    sim = moist_sim()
    q, meta = build_tornado_state(sim, u_max=30.0, rc=2000.0, corrections=1)
    force = holding_force(sim, q)
    force_t = holding_force_tracer(sim, q)
    r = sim.rhs(q) + force
    assert float(np.max(np.abs(r))) < 1e-10
    rho, u, p, T = sim.primitive(q)
    assert float(np.max(np.abs(sim._tracer_rhs(u) + force_t))) < 1e-10
    # the held system keeps the state bit-for-bit put (Heun on a fixed point)
    w0 = np.array(sim.w_v, dtype=float)
    qn, wvn = q.copy(), w0.copy()
    dt = 0.05
    for _ in range(3):
        qn, wvn = step_held(sim, qn, wvn, force, force_t, dt)
    assert float(np.max(np.abs(qn - q))) == 0.0
    assert wvn is not None and float(np.max(np.abs(wvn - w0))) == 0.0


def test_growth_rates_are_finite_and_small():
    sim = moist_sim()
    q, meta = build_tornado_state(sim, u_max=30.0, rc=2000.0, corrections=1)
    gb = linear_growth_bound(sim, q, k=4)
    tops = gb["growth_rates_top"]
    assert all(np.isfinite(tops))
    assert all(abs(v) < 10.0 for v in tops)
    assert gb["growth_rate_max_s1"] == pytest.approx(max(tops))


def test_surface_heat_flux_exact_injection():
    class Heated(SurfaceHeatedAtmosphere, MoistAtmosphericFiniteVolume):
        pass

    base = {"nx": 8, "ny": 8, "nz": 8,
            "sounding_csv": str(SOUNDING_CSV), "sounding_utc": UTC_12,
            "moisture": True, "ambient_wind": False,
            "periodic_horizontal": True, "top_boundary": "moving_wall",
            "characteristic_boundaries": False, "les_enabled": False}
    flux = 600.0
    heated = Heated(dict(base))
    heated.surface_heat_flux_w_m2 = flux
    plain = moist_sim()
    q_rest = rest_state(plain)
    heated.q = np.array(q_rest, copy=True)
    plain.q = np.array(q_rest, copy=True)
    r_heated = heated.rhs(heated.q)
    r_plain = plain.rhs(plain.q)
    delta = r_heated[4] - r_plain[4]
    # the flux enters only the bottom cells, at exactly F/dz
    assert np.max(np.abs(delta[:, :, 1:])) == 0.0
    assert np.max(np.abs(delta[:, :, 0] - flux / heated.dz)) < 1e-9
    # the rest state heats at dT/dt = F / (rho cv dz)
    rho0 = float(plain.rho_bg3[:, :, 0].mean())
    dT_dt = delta[0, 0, 0] / (rho0 * plain.cv)
    assert dT_dt == pytest.approx(flux / (rho0 * plain.cv * plain.dz), rel=1e-12)


def test_surface_heat_flux_zero_is_bit_for_bit_parent():
    class Heated(SurfaceHeatedAtmosphere, MoistAtmosphericFiniteVolume):
        pass

    base = {"nx": 8, "ny": 8, "nz": 8,
            "sounding_csv": str(SOUNDING_CSV), "sounding_utc": UTC_12,
            "moisture": False, "ambient_wind": False,
            "periodic_horizontal": True, "top_boundary": "moving_wall",
            "characteristic_boundaries": False, "les_enabled": False}
    heated = Heated(dict(base))
    plain = AtmosphericFiniteVolume(dict(base))
    assert heated.surface_heat_flux_w_m2 == 0.0
    assert np.array_equal(heated.rhs(heated.q), plain.rhs(plain.q))
    assert np.array_equal(heated._conduction_divergence(
        plain.T_bg3, plain.config["dynamic_viscosity_pa_s"]
        * plain.cp / plain.config["prandtl"]),
        plain._conduction_divergence(
            plain.T_bg3, plain.config["dynamic_viscosity_pa_s"]
            * plain.cp / plain.config["prandtl"]))

@pytest.mark.parametrize("factory", [dry_sim, moist_sim])
def test_warm_core_hydrostatic_closure(factory):
    sim = factory()
    q = build_warm_core_state(sim, 30., 1200.)
    rho, u, p, temp = sim.primitive(q)
    assert np.all(temp > 0)
    assert np.all(u[2] == 0)
    assert np.min(rho - sim.rho_bg3) < 0
    dp = p - sim.p_bg3
    padded = np.pad(dp, ((0, 0), (0, 0), (1, 1)), mode="edge")
    dzp = (padded[..., 2:] - padded[..., :-2]) / (2 * sim.dz)
    np.testing.assert_allclose(dzp + sim.config["gravity_m_s2"] * (rho - sim.rho_bg3),
                               0, atol=1e-12)
    assert np.max(np.abs(sim.rhs(q)[3])) < 1e-9
    with pytest.raises(ValueError, match="decay_m"):
        build_warm_core_state(sim, decay_m=0)


def test_warm_core_moore_radial_balance():
    sim = moist_sim(nx=32, ny=32)
    result = warm_core_comparison(sim, 30., 900.)
    control, warm = result["barotropic"], result["warm_core"]
    np.testing.assert_allclose(control["radial_relative_l2"],
                               abs(sim.rho_bg[0] / sim.rho_bg - 1), atol=1e-12)
    assert min(warm["core_delta_T_K"]) > 0
    for state in (control, warm):
        assert state["w_momentum_max_abs_n_m3"] < 1e-9
    for metric in ("radial_relative_l2", "radial_centred_relative_l2"):
        assert max(warm[metric]) < 0.03
        assert warm[metric][-1] < 0.1 * control[metric][-1]
