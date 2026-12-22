import numpy as np
from core.compressible import CompressibleTornadoSimulation, run_dns_les_pair


def test_conservative_state_positive_and_variable_density():
    s=CompressibleTornadoSimulation({"grid":8,"dt":1e-5,"steps":1})
    rho,u,p,T=s.primitive()
    assert np.min(rho)>0 and np.min(p)>0 and np.min(T)>0
    assert np.ptp(rho)>0
    assert np.all(np.isfinite(s.q))


def test_periodic_mass_and_total_energy_conservation_no_gravity():
    s=CompressibleTornadoSimulation({"grid":8,"dt":2e-6,"steps":5,"gravity_z":0.0})
    d0=s.diagnostics(); s.step(5); d1=s.diagnostics()
    assert abs(d1["mass_mean"]-d0["mass_mean"])<2e-12
    assert abs(d1["total_energy_mean"]-d0["total_energy_mean"])<2e-10


def test_dns_les_pair_same_initial_mass():
    pair=run_dns_les_pair({"grid":8,"dt":1e-6},final_time=2e-6)
    assert abs(pair["dns"]["final"]["mass_mean"]-pair["les"]["final"]["mass_mean"])<1e-12
    assert pair["dns"]["config"]["les_enabled"] is False
    assert pair["les"]["config"]["les_enabled"] is True


def test_rejects_nonphysical_density_perturbation():
    try:
        CompressibleTornadoSimulation({"rho_stratification":0.8})
    except ValueError:
        return
    assert False, "expected invalid density stratification to be rejected"


def test_initial_ideal_gas_pressure_is_uniform():
    s=CompressibleTornadoSimulation({"grid":8,"dt":1e-6})
    _,_,p,_=s.primitive()
    assert np.max(np.abs(p-1.0))<1e-12


def test_ideal_gas_constants_must_be_thermodynamically_consistent():
    try:
        CompressibleTornadoSimulation({"gamma":1.4,"gas_constant":1.0,"cv":3.0})
    except ValueError as exc:
        assert "cv" in str(exc)
        return
    assert False, "expected inconsistent ideal-gas constants to be rejected"


def test_density_field_evolves_under_conservative_dynamics():
    s=CompressibleTornadoSimulation({"grid":8,"dt":1e-5,"steps":1})
    before=s.q[0].copy()
    s.step(2)
    assert np.max(np.abs(s.q[0]-before))>0.0
