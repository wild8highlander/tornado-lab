import numpy as np
from core.atmospheric_fv import AtmosphericFiniteVolume


def small():
    return AtmosphericFiniteVolume({'nx':10,'ny':10,'nz':10})


def test_hydrostatic_background_is_discrete_equilibrium():
    s=small(); s.q=s.q_ambient.copy(); r=s.rhs(s.q)
    assert np.max(np.abs(r)) < 1e-12


def test_ideal_gas_state_positive_and_temperature_reference():
    s=small(); rho,u,p,T=s.primitive()
    assert np.all(rho>0) and np.all(p>0) and np.all(T>0)
    assert np.max(np.abs(T-s.config['temperature_k'])) < 1e-9


def test_phi_seed_is_embedded_in_physical_domain():
    s=small(); rho,u,p,T=s.primitive()
    assert np.max(np.abs(u)) > 1.0
    assert np.isclose(s.x[0],-s.config['lx_m']/2+s.dx/2)
    assert np.isclose(s.z[-1],s.config['lz_m']-s.dz/2)


def test_stable_timestep_respects_cfl_target():
    s=small(); dt=s.stable_dt()
    assert dt>0
    assert s.cfl_number(dt) <= s.config['cfl_target'] + 1e-12


def test_one_step_keeps_thermodynamic_state_positive():
    s=small(); d=s.step_once()
    assert d['rho_min_kg_m3']>0
    assert d['pressure_min_pa']>0
    assert d['temperature_min_k']>0
    assert d['cfl_estimate'] <= s.config['cfl_target'] + 0.01


def test_dns_les_share_identical_initial_state():
    a=AtmosphericFiniteVolume({'nx':10,'ny':10,'nz':10,'les_enabled':False})
    b=AtmosphericFiniteVolume({'nx':10,'ny':10,'nz':10,'les_enabled':True})
    assert np.array_equal(a.q,b.q)


def test_hydrostatic_pressure_decreases_with_height():
    s=small()
    assert np.all(np.diff(s.p_bg)<0)
    assert np.all(np.diff(s.rho_bg)<0)


def test_characteristic_boundary_preserves_ambient_equilibrium():
    s = small()
    for axis in (0, 1, 2):
        for side in ("low", "high"):
            face = np.take(s.q_ambient, 0 if side == "low" else -1, axis=axis+1)
            ghost = s._characteristic_ghost(face, axis, side)
            assert np.max(np.abs(ghost-face)) < 1e-12


def test_characteristic_ghost_sets_incoming_acoustic_characteristic_to_ambient():
    s = small()
    axis, side = 0, "high"
    face = np.take(s.q, -1, axis=axis+1).copy()
    rho, u, p, _ = s.primitive(face)
    amb = np.take(s.q_ambient, -1, axis=axis+1)
    rho0, u0, p0, _ = s.primitive(amb)
    # Add a small outward acoustic perturbation to the adjacent boundary cell.
    c0 = np.sqrt(s.gamma*p0/rho0)
    u[axis] += 0.4
    p += 0.4*rho0*c0
    face = s._conservative(rho, u, p)
    ghost = s._characteristic_ghost(face, axis, side)
    rg, ug, pg, _ = s.primitive(ghost)
    incoming = ug[axis] - (pg-p0)/(rho0*c0)
    assert np.max(np.abs(incoming)) < 1e-10
    assert np.max(ug[axis]) > 0


def test_characteristic_boundaries_keep_full_rhs_finite():
    s = small()
    assert np.all(np.isfinite(s.rhs(s.q)))


def test_no_slip_wall_generates_tangential_viscous_stress():
    s = small()
    rho = s.rho_bg3.copy()
    velocity = np.zeros((3, *rho.shape))
    velocity[0] = 1.0
    s.q = s._conservative(rho, velocity, s.p_bg3)
    r = s.rhs(s.q)
    # The first cell feels the explicitly imposed wall-face shear stress.
    assert np.mean(r[1, :, :, 0]) < 0.0
    assert np.max(np.abs(r[1, :, :, 0])) > 0.0


def test_stage5_dynamics_diagnostics_are_finite():
    s = small()
    d = s.diagnostics()
    for key in ("radial_velocity_mean_ms", "vertical_vorticity_stretching_mean_s2",
                "vertical_velocity_temperature_covariance_k_ms", "temperature_anomaly_rms_k"):
        assert np.isfinite(d[key])


def test_stage5_couette_wall_stress_matches_analytic_profile():
    from validation.run_stage5_validation import wall_couette_check
    result = wall_couette_check()
    assert result['relative_wall_shear_error'] < 1e-12


def test_stage5_zero_initial_radial_velocity_can_evolve():
    from validation.run_stage5_validation import neutral_radial_seed_experiment
    result = neutral_radial_seed_experiment()
    assert result['initial_radial_velocity_max_abs_ms'] < 1e-12
    assert result['final_radial_velocity_annulus_mean_ms'] < 0.0


def test_stage5_acoustic_validation_json_has_both_boundaries():
    import json
    from pathlib import Path
    path = Path(__file__).resolve().parents[1] / 'data' / 'stage5_validation.json'
    result = json.loads(path.read_text(encoding='utf-8'))
    cases = result['acoustic_pulse_comparison']
    assert {c['boundary'] for c in cases} == {'fixed_ambient_reservoir', 'linearized_characteristic'}
    assert all(np.isfinite(c['reflection_amplitude_ratio']) for c in cases)


def test_moving_lid_wall_ghost_reflects_velocity_about_wall_speed():
    s = AtmosphericFiniteVolume({'nx': 8, 'ny': 8, 'nz': 8, 'lx_m': 100., 'ly_m': 100., 'lz_m': 1.,
        'p_surface_pa': 1., 'characteristic_boundaries': False, 'periodic_horizontal': True,
        'top_boundary': 'moving_wall', 'top_wall_velocity_ms': 0.01})
    face = np.take(s.q_ambient, -1, axis=3).copy()
    rho, u, p, _ = s.primitive(face)
    u[0] = 0.003
    qface = s._conservative(rho, u, p)
    ghost = s._wall_ghost(qface, (0.01, 0., 0.))
    _, ug, _, _ = s.primitive(ghost)
    assert np.allclose(ug[0], 0.017)
    assert np.allclose(ug[2], -u[2])


def test_steady_couette_profile_is_discrete_momentum_equilibrium():
    s = AtmosphericFiniteVolume({'nx': 8, 'ny': 8, 'nz': 16, 'lx_m': 100., 'ly_m': 100., 'lz_m': 1.,
        'p_surface_pa': 1., 'dynamic_viscosity_pa_s': 1.81e-5, 'characteristic_boundaries': False,
        'periodic_horizontal': True, 'top_boundary': 'moving_wall', 'top_wall_velocity_ms': 0.01})
    u = np.zeros((3, *s.rho_bg3.shape)); u[0] = 0.01 * s.Z
    s.q = s._conservative(s.rho_bg3.copy(), u, s.p_bg3.copy())
    assert np.max(np.abs(s.rhs(s.q)[1])) < 1e-15


def test_stage5_validation2_couette_converges_with_grid_refinement():
    import json
    from pathlib import Path
    root = Path(__file__).resolve().parents[1] / 'data'
    a = json.loads((root / 'couette_n16.json').read_text())
    b = json.loads((root / 'couette_n32.json').read_text())
    assert b['profile_relative_l2_error'] < a['profile_relative_l2_error']
    assert b['bottom_wall_shear_relative_error'] < a['bottom_wall_shear_relative_error']
    assert b['top_wall_shear_relative_error'] < a['top_wall_shear_relative_error']


def test_stage5_validation2_radial_controls_have_distinct_responses():
    import json
    from pathlib import Path
    rows = json.loads((Path(__file__).resolve().parents[1] / 'data' / 'stage5_validation2_radial.json').read_text())
    d = {r['case']: r for r in rows}
    assert d['vortex_only']['initial_radial_velocity_max_abs_ms'] < 1e-12
    assert d['pressure_only']['initial_radial_velocity_max_abs_ms'] < 1e-12
    assert d['vortex_plus_pressure']['initial_radial_velocity_max_abs_ms'] < 1e-12
    assert d['vortex_only']['final_annular_mean_radial_velocity_ms'] > 0
    assert d['pressure_only']['final_annular_mean_radial_velocity_ms'] < 0
    assert d['vortex_plus_pressure']['final_annular_mean_radial_velocity_ms'] < 0


def test_moving_lid_mechanical_work_enters_total_energy_budget():
    s = AtmosphericFiniteVolume({'nx': 8, 'ny': 8, 'nz': 8, 'lx_m': 100., 'ly_m': 100., 'lz_m': 1.,
        'p_surface_pa': 1., 'dynamic_viscosity_pa_s': 1.81e-5, 'characteristic_boundaries': False,
        'periodic_horizontal': True, 'top_boundary': 'moving_wall', 'top_wall_velocity_ms': 0.01})
    s.q = s.q_ambient.copy()
    rate = s.rhs(s.q)
    integrated_energy_rate = float(np.sum(rate[4]) * s.dx * s.dy * s.dz)
    tau_top = 2.0 * s.config['dynamic_viscosity_pa_s'] * s.config['top_wall_velocity_ms'] / s.dz
    wall_power = s.config['lx_m'] * s.config['ly_m'] * s.config['top_wall_velocity_ms'] * tau_top
    assert np.isclose(integrated_energy_rate, wall_power, rtol=1e-9, atol=1e-12)


def test_stage5_validation2_acoustic_sweep_has_paired_cases():
    import json
    from pathlib import Path
    result = json.loads((Path(__file__).resolve().parents[1] / 'data' / 'stage5_validation2.json').read_text())
    pairs = result['acoustic_sweep']['paired_comparisons']
    assert len(pairs) == 8
    assert all(np.isfinite(p['reservoir_ratio']) and np.isfinite(p['characteristic_ratio']) for p in pairs)
