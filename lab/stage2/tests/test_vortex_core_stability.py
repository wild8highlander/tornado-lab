import numpy as np

from stage2.vortex_core_stability import *  # noqa: F401,F403

def test_rankine_velocity_and_vorticity():
    p=VortexProfile("rankine")
    assert np.allclose(p.velocity([0,0.5,1,2]),[0,0.5,1,0.5])
    assert np.allclose(p.axial_vorticity([0,0.5,1.5]),[2,2,0])

def test_lamb_oseen_finite_at_axis_and_positive_rayleigh():
    p=VortexProfile("lamb_oseen")
    assert np.isfinite(p.velocity([0,1,3])).all()
    assert p.velocity(0)==0
    assert np.isclose(p.velocity(1.0),1.0)
    assert np.all(p.rayleigh_discriminant(np.linspace(0.001,5,100))>=0)

def test_fourier_shape_reconstruction():
    th=np.linspace(0,2*np.pi,128,endpoint=False)
    zz=np.linspace(0,2*np.pi,64,endpoint=False)
    T,Z=np.meshgrid(th,zz,indexing="ij")
    a=0.04
    R=core_boundary(T,Z,1.0,[(2,1.0,a,0.0)])
    assert np.max(np.abs(R-(1+a*np.cos(2*T+Z))))<1e-12

def test_modal_damping_is_explicit_and_mode_selective():
    p=ModalParameters(viscosity=0,base_growth=0.1,needle_damping=0.2,
                      ring_damping=0.03,azimuthal_fastener_damping=0.04)
    s=modal_growth_rates([0,1,2],p)
    assert np.isclose(s[0],0.07)
    assert np.isclose(s[1],-0.1)
    assert np.isclose(s[2],0.06)

def test_exact_evolution_matches_exponential():
    times=np.array([0,1,2])
    out=evolve_modes({2:1+0j},{2:-0.5},times)[2]
    assert np.allclose(out,np.exp(-0.5*times))

def test_invalid_negative_viscosity_rejected():
    try: modal_growth_rates([0],ModalParameters(viscosity=-1))
    except ValueError: pass
    else: raise AssertionError("negative viscosity accepted")

def test_uniform_modal_growth_classification():
    assert classify_modes({0:0,1:1,2:-1})=={0:"neutral",1:"growing",2:"decaying"}
