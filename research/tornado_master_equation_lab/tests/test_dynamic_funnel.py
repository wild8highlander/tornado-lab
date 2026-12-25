import sys
import unittest
from pathlib import Path
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from master_lab.dynamic_funnel import simulate, peak_profile, tendencies
from master_lab.mass_flow import flow, ControlVector
from master_lab.screw import screw_pair


class DynamicTests(unittest.TestCase):
    def test_pressure_and_projection(self):
        s = flow(ControlVector(domain_radius_m=200, z_top_m=480), (16,16,12))
        grid = s['grid']
        p = np.random.default_rng(18).normal(size=grid.shape)
        gradient = -(grid.matrix().T @ p.ravel()).reshape(s['velocity'].shape)
        zero, recovered = grid.project(gradient, pressure=True)
        np.testing.assert_allclose(zero, 0, atol=1e-12)
        np.testing.assert_allclose(recovered, p-p.mean(), atol=1e-12)

    def test_measured_peak(self):
        a = np.linspace(-100,100,101)
        x,y,z = np.meshgrid(a,a,[0.,1.], indexing='ij')
        omega = np.exp(-.5*(x*x+y*y)/np.array([30.,55.])**2)
        from master_lab.mass_flow import MassGrid
        state = dict(grid=MassGrid(x.shape,(2.,2.,1.)), axes=(a,a,[0.,1.]),
                     velocity=np.array([-y*omega,x*omega,0*z]))
        radius, _ = peak_profile(state)
        np.testing.assert_allclose(radius, [30.,55.], atol=.6)

    def test_backreaction_and_air_work(self):
        s = flow(ControlVector(domain_radius_m=200, z_top_m=480), (16,16,12))
        u = s['velocity']
        zero = np.zeros_like(u)
        passive = screw_pair(s,loading=0)
        coupled = screw_pair(s,loading=.05)
        a,b,p = tendencies(s,u,zero,passive,18.)
        a2,b2,_ = tendencies(s,u,zero,coupled,18.)
        np.testing.assert_allclose(b,b2,atol=1e-12)
        self.assertGreater(np.max(abs(a2-a)),1e-4)
        self.assertLess(abs(s['grid'].div(s['rho']*a2)).max(),1e-11)
        self.assertLess(abs(p.mean()),1e-10)
        self.assertLess(np.sum(s['rho']*u*a),0)

    def test_live_loop(self):
        run = simulate(steps=2, spectrum_every=1)
        f = run['frames']
        self.assertEqual(len(f),3)
        for snap in f:
            self.assertLess(snap['div_max'],1e-10)
            self.assertLess(snap['spectrum']['eigen_residual_s1'],1e-9)
        for key in ('rc_m','xyz_m','particle_L_kg_m2_s','air_L_kg_m2_s'):
            self.assertFalse(np.array_equal(f[0][key],f[-1][key]))
        self.assertNotEqual(f[0]['spectrum']['max_real_s1'],f[-1]['spectrum']['max_real_s1'])

    def test_timestep(self):
        with self.assertRaisesRegex(ValueError,'Reduce dt'):
            simulate(steps=1,dt=5.)
        a = simulate(steps=4)['frames'][-1]
        b = simulate(steps=8,dt=.05)['frames'][-1]
        np.testing.assert_allclose(a['rc_m'], b['rc_m'], atol=.01)
