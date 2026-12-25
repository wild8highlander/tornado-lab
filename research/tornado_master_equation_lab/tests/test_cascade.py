"""v17 manufactured fields, energy and comparison controls."""
import sys
from pathlib import Path
import unittest
from unittest.mock import patch
import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from master_lab.cascade import (Mesh, closure, stress_force, transfer, filter_ops, run,
                                initial, vertical_terms, transport, DEFAULT_ATMOSPHERE)
from master_lab.mass_flow import flow
from master_lab.config import ControlVector
from master_lab.resolved_needles import invariants


class CascadeTests(unittest.TestCase):
    def setUp(self):
        self.m=Mesh((14,14,12))
        self.xyz=np.meshgrid(*self.m.axes,indexing='ij')
        self.rng=np.random.default_rng(123)

    def test_projector_and_conservation(self):
        m=self.m
        raw=self.rng.normal(size=(3,)+m.shape)
        mass,p=m.project(raw)
        self.assertLess(abs(m.div(mass)).max(),1e-11)
        self.assertLess(abs(np.sum(m.vol*p))/np.sum(m.vol),1e-11)
        self.assertLess(abs(np.sum(m.vol*mass*(raw-mass)))/np.sum(m.vol),1e-12)
        rho=1+.1*self.rng.random(m.shape)
        adv,_,dc=transport(m,rho,mass/rho,raw,raw[1])
        self.assertLess(abs(np.sum(m.vol*rho*dc))/np.sum(m.vol),1e-12)
        self.assertLess(abs(np.sum(m.vol*adv*mass/rho))/np.sum(m.vol),1e-12)

    def test_closure_affine(self):
        x,y,z=self.xyz
        rho=np.full_like(x,1.2)
        for vel in ([-y,x,0*z],[x,y,z]):
            tau,nu,loss,sgs=closure(self.m.gradient(vel),rho,self.m.h)
            self.assertLess(abs(tau).max(),1e-11)
        tau,nu,loss,sgs=closure(self.m.gradient([.12*y,x*0,z*0]),rho,self.m.h)
        ref=DEFAULT_ATMOSPHERE['dynamic_viscosity_pa_s']/rho+.12*(.12*np.cbrt(self.m.vol))**2
        np.testing.assert_allclose(nu,ref,rtol=1e-12)
        np.testing.assert_allclose(tau[0,1],rho*ref*.12,atol=1e-12)

    def test_stress_energy_identity(self):
        m=self.m
        u=self.rng.normal(size=(3,)+m.shape)
        rho=np.ones(m.shape)
        for fixed in (None,18.):
            tau,_,loss,sgs=closure(m.gradient(u),rho,m.h,fixed=fixed)
            work=np.sum(m.vol*u*stress_force(m,tau))
            self.assertLess(work,0.)
            np.testing.assert_allclose(work,-np.sum(m.vol*loss),rtol=1e-12)
            self.assertTrue((sgs>=0).all())

    def test_tilting_exact_and_sign(self):
        x,y,z=self.xyz
        # v=x+2z, w=3x+4y+5z gives omega=(2,-3,1).
        u=np.array([0*x,x+2*z,3*x+4*y+5*z])
        omega=invariants(u,self.m.axes)[1]
        t,s=vertical_terms(self.m.gradient(u),omega)
        np.testing.assert_allclose(t,-6.,atol=1e-12)
        np.testing.assert_allclose(s,5.,atol=1e-12)
        self.assertTrue((omega[2]*t<0).all())

    def test_favre_offset(self):
        m=self.m
        x,y,z=self.xyz
        u=np.array([-.1*x,.05*y,.05*z]);rho=1.+z/1000
        ops=filter_ops(m,20.)
        f=transfer(m,rho,u,ops)
        shifted=transfer(m,rho,u+12.,ops)
        np.testing.assert_allclose(f,shifted,atol=1e-12)
        self.assertGreater(f[7,7,6],0.)

    def test_t1_uniform_parity(self):
        m=Mesh((12,12,12),focus=0.)
        s=flow(ControlVector(domain_radius_m=300.,z_top_m=480.),m.shape,needles=False)
        rho,u,_,_=initial(m)
        np.testing.assert_allclose(rho,s['rho'],atol=1e-12)
        np.testing.assert_allclose(u,s['velocity'],atol=1e-11)

    def test_coupled_budget(self):
        with patch('master_lab.mass_flow.divergence_free_needle_perturbation_3d',
                   side_effect=AssertionError('seed')):
            d=run(shape=(16,16,12),steps=4,every=2)
        self.assertLess(abs(d['balance_error_j'])/d['frames'][0]['ke_j'],1e-12)
        self.assertLess(d['work_j']['sgs'],0.)
        self.assertLess(d['work_j']['wall'],0.)
        self.assertGreater(d['rk_defect_j'],0.)
        self.assertNotEqual(d['frames'][0]['nu_max'],d['frames'][-1]['nu_max'])
        with self.assertRaises(ValueError):run(cs=-.2)
