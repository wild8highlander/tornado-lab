import sys
from pathlib import Path
import unittest
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from master_lab.mass_flow import ControlVector, flow, MassGrid
from master_lab.screw import transport_operator, track, screw_pair, exchange, angular
from master_lab.cone_modes import cone_modes


class ScrewTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.state = flow(shape=(12, 12, 12))

    def test_projection_independent_faces(self):
        shape = (9, 10, 11)
        g = MassGrid(shape, (1., 2., 3.))
        raw = np.random.default_rng(3).normal(size=(3,)+shape)
        m = g.project(raw)
        div = np.zeros(shape)
        for i, h in enumerate(g.spacing):
            x = np.moveaxis(m[i], i, 0)
            face = np.pad((x[1:] + x[:-1])/2, ((1,1),(0,0),(0,0)))
            div += np.moveaxis(np.diff(face, axis=0)/h, 0, i)
        self.assertLess(abs(div).max(), 1e-12)
        np.testing.assert_allclose(g.project(m), m, atol=1e-12)
        np.testing.assert_allclose(g.matrix() @ raw.ravel(), g.div(raw).ravel(), atol=1e-12)

    def test_needle_and_density_effects(self):
        s = self.state
        for opt in [dict(needles=False), dict(warm=False)]:
            alt = flow(shape=s['rho'].shape, **opt)
            self.assertGreater(abs(alt['mass']-s['mass']).max(), 1e-4)
            self.assertLess(abs(s['grid'].div(alt['mass'])).max(), 1e-12)

    def test_transport(self):
        s = self.state
        op = transport_operator(s)
        self.assertLess(abs(op @ np.ones(op.shape[0])).max(), 1e-12)
        self.assertLess(abs(op.T @ s['rho'].ravel()).max(), 1e-12)
        result = track(s, seconds=3, dt=2., start_z=150.)
        self.assertLess(result['drift'], 1e-12)
        self.assertLessEqual(result['cfl'], .800001)
        self.assertTrue(result['valid'].all())
        self.assertLessEqual(result['ell'].max(), angular(s, s['velocity']).max()+1e-9)

    def test_helical_pair(self):
        s = self.state
        for hand in (-1, 0, 1):
            pair = screw_pair(s, hand)
            u = s['velocity'].ravel()
            self.assertLess(abs(pair @ np.r_[u,u]).max(), 1e-12)
            a = exchange(s, hand)
            self.assertLess(a['momentum_error'], 1e-12)
            self.assertLess(a['energy_ratio'], 1.)
        self.assertGreater(abs(exchange(s, 1)['debris'][2]-exchange(s, -1)['debris'][2]).max(), .01)
        with self.assertRaises(ValueError):
            screw_pair(s, loading=-1)

    def test_cone_modes(self):
        dims = []
        for mode in ('cylinder', 'linear'):
            s = flow(ControlVector(cone_mode=mode, z_top_m=180, domain_radius_m=120), shape=(8,8,8))
            result = cone_modes(s, 1.6)
            self.assertLess(result['eigen_residual_s1'], 1e-10)
            self.assertLess(result['mass_constraint_max'], 1e-10)
            dims.append(result['dim'])
        self.assertNotEqual(*dims)
