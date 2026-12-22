"""Tests for the discrete vector-potential coupling (no full FV checkout needed)."""
import sys
from pathlib import Path
import numpy as np

HERE=Path(__file__).resolve()
LAB=HERE.parents[2]
sys.path.insert(0,str(LAB))
from stage2.needle_coupling import CouplingConfig, build_divergence_free_perturbation, inject_perturbation

class FakeAtmosphere:
    def __init__(self,n=20):
        self.config={"nx":n,"ny":n,"nz":n,"lx_m":6000.,"ly_m":6000.,"lz_m":3000.}
        self.spacing=(6000./n,6000./n,3000./n)
        self.x=(np.arange(n)+.5)*self.spacing[0]-3000.
        self.y=(np.arange(n)+.5)*self.spacing[1]-3000.
        self.z=(np.arange(n)+.5)*self.spacing[2]
        shape=(n,n,n)
        rho=np.ones(shape)
        u=np.zeros((3,*shape))
        p=np.full(shape,1e5)
        self.q=self._conservative(rho,u,p)
    def _conservative(self,rho,u,p):
        q=np.empty((5,*rho.shape)); q[0]=rho; q[1:4]=rho[None]*u
        q[4]=p/0.4+0.5*rho*np.sum(u*u,axis=0); return q
    def primitive(self,q=None):
        q=self.q if q is None else q
        rho=q[0]; u=q[1:4]/rho[None]
        p=.4*(q[4]-.5*rho*np.sum(u*u,axis=0))
        return rho,u,p,p/(rho*287.)


def test_perturbation_is_finite_and_nearly_solenoidal():
    sim=FakeAtmosphere()
    du,report=build_divergence_free_perturbation(sim)
    assert du.shape==(3,20,20,20)
    assert np.all(np.isfinite(du))
    assert np.isclose(np.max(np.linalg.norm(du,axis=0)),.25,rtol=1e-12)
    assert report["all_three_classes_present"]
    assert report["nominal_geometry_resolved"] is False
    assert report["divergence_to_gradient_ratio"] < 1e-10


def test_mixes_keep_all_classes_and_change_field():
    a=FakeAtmosphere(); b=FakeAtmosphere()
    da,_=build_divergence_free_perturbation(a,CouplingConfig())
    db,_=build_divergence_free_perturbation(b,CouplingConfig(mix=(("filament",1.8),("subvortex",.8),("kelvin",.7))))
    assert np.all(np.isfinite(db))
    assert not np.allclose(da,db)


def test_injection_preserves_density_and_pressure():
    sim=FakeAtmosphere()
    du,_=build_divergence_free_perturbation(sim)
    rho0,u0,p0,_=sim.primitive()
    stats=inject_perturbation(sim,du)
    rho1,u1,p1,_=sim.primitive()
    assert np.array_equal(rho0,rho1)
    assert np.allclose(p0,p1,rtol=1e-12,atol=1e-8)
    assert stats["kinetic_energy_density_change_j_m3"] > 0
