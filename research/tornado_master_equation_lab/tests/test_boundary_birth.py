"""v16 analytic signs, SI scaling and end-to-end controls."""
import sys
import unittest
from pathlib import Path
from unittest.mock import patch
import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from master_lab.boundary_birth import (surface_stress,drag_coefficient, density_rhs,
    baroclinic, buoyancy_curl, competition, run)
from master_lab.dynamic_funnel import simulate
from master_lab.mass_flow import MassGrid


class BoundaryTests(unittest.TestCase):
    def test_wall_power_and_height(self):
        u=np.ones((3,4,5,6));u[0]*=3;u[1]*=4
        rho=np.full(u.shape[1:],1.2)
        cd=drag_coefficient(.1,20.)
        self.assertAlmostEqual(cd,(.4/np.log(100.))**2)
        self.assertGreater(drag_coefficient(.2,20.),cd)
        self.assertEqual(drag_coefficient(0.,20.),0.)
        tau=surface_stress(u,rho,cd)
        np.testing.assert_allclose(np.sum(tau*u[:2,:,:,0],axis=0),-1.2*cd*125)
        with self.assertRaises(ValueError): drag_coefficient(10.,20.)

    def test_scalar_conservation(self):
        shape=(10,11,12); h=(10,9,5)
        rng=np.random.default_rng(42)
        rho=rng.uniform(1,1.3,shape)
        u=MassGrid(shape,h).project(rng.normal(size=(3,)+shape))/rho
        chi=rng.normal(size=shape)*.01
        rhs=density_rhs(chi,u,rho,h,6.)
        self.assertAlmostEqual(np.sum(rho*rhs),0.,places=12)
        np.testing.assert_allclose(density_rhs(np.ones(shape),u,rho,h,6.),0,atol=1e-12)

    def test_baroclinic_sign_and_parallel_limit(self):
        h=(2,4,3)
        x,y,z=np.meshgrid(*[np.arange(7.)*d for d in h],indexing='ij')
        rho=1.+.001*x+.002*y
        p=96000.-9.81*z
        b=baroclinic(rho,p,h)
        np.testing.assert_allclose(b[0],-.002*9.81/rho**2,atol=1e-12)
        np.testing.assert_allclose(b[1],.001*9.81/rho**2,atol=1e-12)
        np.testing.assert_allclose(b[2],0.,atol=1e-12)
        np.testing.assert_allclose(b*rho**2,buoyancy_curl(rho-1,9.81,h),atol=1e-12)
        np.testing.assert_allclose(baroclinic(rho,rho**2,h)[...,1:-1,1:-1,1:-1],0.,atol=1e-12)

    def test_competition_uses_radius(self):
        a=competition(dict(min_width_m=20.,stretch_s1=.2),10.)
        self.assertAlmostEqual(a['pi'],2.)
        self.assertAlmostEqual(a['diffusion_s1'],.1)
        self.assertLess(competition(dict(min_width_m=20.,stretch_s1=-.2),10.)['pi'],0)
        with self.assertRaises(ValueError): competition(dict(min_width_m=20.),0.)

    def test_unseeded_and_v15_control(self):
        with patch('master_lab.mass_flow.divergence_free_needle_perturbation_3d',
                   side_effect=AssertionError('No imposed needles')):
            args=dict(shape=(16,16,12),steps=5,dt=.05)
            control=run(**args,z0=0.,contrast=0.)['frames'][-1]
            old=simulate(**args,domain_radius_m=300.,needles='resolved')['frames'][-1]
            self.assertAlmostEqual(control['w_max_ms'],old['w_max_ms'],places=12)
            self.assertEqual(control['ground_power_w'],0.)
            self.assertEqual(control['buoyancy_curl_rms_s2'],0.)
            first,last=run(**args,sample_every=5)['frames']
            self.assertLess(last['ground_power_w'],0.)
            self.assertGreater(last['buoyancy_curl_rms_s2'],0.)
            self.assertLess(last['div_max'],1e-10)
            self.assertLess(last['anomaly_mass_error_kg'],1e-8)
            self.assertGreater(last['chi_min'],first['chi_min'])
            self.assertLess(last['chi_max'],first['chi_max'])
            self.assertNotAlmostEqual(last['w_max_ms'],control['w_max_ms'])
