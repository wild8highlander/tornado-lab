"""Manufactured fields for v15. No prescribed tubes enter the production run."""
import sys
import unittest
from pathlib import Path
from unittest.mock import patch
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from master_lab.resolved_needles import invariants, components, Tracker
from master_lab.dynamic_funnel import simulate


class ResolvedTests(unittest.TestCase):
    def setUp(self):
        self.axes = (np.arange(-20,21.),np.arange(-20,21.),np.arange(40.))
        self.x, self.y, self.z = np.meshgrid(*self.axes,indexing='ij')

    def test_exact_stretch_and_shear(self):
        x,y,z = self.x,self.y,self.z
        a,w = .12,.6
        q,omega,rate = invariants([-a*x/2-w*y,w*x-a*y/2,a*z],(1.,)*3)
        np.testing.assert_allclose(q,w*w-.75*a*a,atol=1e-12)
        np.testing.assert_allclose(omega[2],2*w,atol=1e-12)
        np.testing.assert_allclose(rate,a,atol=1e-12)
        q,omega,rate = invariants([y,x*0,z*0],(1.,)*3)
        np.testing.assert_allclose(q,0,atol=1e-12)
        self.assertGreater(abs(omega).max(),.9)

    def tubes(self, centres, height=32, amp=.3):
        u = np.zeros((3,)+self.x.shape)
        for c in centres:
            x,y = self.x-c,self.y
            w = amp*np.exp(-(x*x+y*y)/10)*((self.z>=3)&(self.z<height+3))
            u[0] -= w*y
            u[1] += w*x
        return invariants(u,(1.,)*3)

    def test_birth_stretch_disappearance_and_core_rejection(self):
        tracker = Tracker()
        for i,field in enumerate((self.tubes([0]),self.tubes([-10,10],22),
                                  self.tubes([-9,11],32,.45),self.tubes([]))):
            tracker.observe(field,self.axes,i)
        self.assertEqual(tracker.report()['counts'],[0,2,2,0])
        self.assertEqual(len(tracker.report()['tracks']),2)
        a,b = [f['objects'][0] for f in tracker.frames[1:3]]
        self.assertGreater(b['length_m'],a['length_m'])
        self.assertGreater(b['omega_peak_s1'],a['omega_peak_s1'])

    def test_crosswise_vorticity_rejected(self):
        q,w,r = self.tubes([10])
        self.assertEqual(len(components((q,w[[2,1,0]],r),self.axes,.001)[1]),0)
        with self.assertRaises(ValueError):
            components((q,w,r),self.axes,0)

    def test_no_seed_generator_and_passive_diagnostics(self):
        tracker = Tracker()
        def obs(s,f):
            tracker.observe(invariants(s['velocity'],s['grid'].spacing),s['axes'],f['time_s'])
        with patch('master_lab.mass_flow.divergence_free_needle_perturbation_3d',
                   side_effect=AssertionError('Injected a seed')):
            a = simulate(needles='resolved',steps=3,observer=obs)
            b = simulate(needles='resolved',steps=3)
        self.assertEqual(a,b)
        self.assertEqual(len(tracker.frames),4)
        self.assertLess(max(f['div_max'] for f in a['frames']),1e-10)
