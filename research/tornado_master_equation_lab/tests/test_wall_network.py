import sys
from pathlib import Path
import unittest
import numpy as np
from dataclasses import replace

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from master_lab.wall_network import (Mesh,Model,Wall,forces,wall_events,ring_count,
                                      heave,collapse,run)


class WallTests(unittest.TestCase):
    def test_events_require_prior_load_and_twist(self):
        model=Model()
        r,m=wall_events(np.ones(6,bool),np.ones(6,bool),np.array([.03]*5+[0]),
            np.array([.02,-.02,0.,.02,.02,-.02]),np.array([.2,.2,.05,.05,.05,.2]),
            np.array([0.,0.,.4,.4,.1,.4]),np.array([0,0,1,0,1,1],bool),model)
        np.testing.assert_array_equal(r,[1,1,0,1,1,0])
        np.testing.assert_array_equal(m,[0,0,1,0,0,0])
        self.assertFalse(collapse(0.,20,400,23))
        self.assertFalse(collapse(300,0.,400,23))
        self.assertTrue(collapse(20,1.,400,23))

    def test_seam(self):
        mask=np.array([[1,0,0,1],[1,1,1,1],[0,0,0,0]],dtype=bool)
        self.assertEqual(ring_count(mask),2)
        self.assertAlmostEqual(heave(False),.21875)
        self.assertGreater(heave(True),heave(False))

    def test_horizontal_labels_and_gauge(self):
        mesh=Mesh((24,24,14));x,y,z=np.meshgrid(*mesh.axes,indexing='ij')
        a,b=Wall(mesh,Model()),Wall(mesh,Model())
        omega=.4*np.exp(-(x*x+y*y)/(2*55.**2))
        u=np.array([-y*omega,x*omega,np.ones_like(x)*7])
        p=-800*np.exp(-(x*x+y*y)/55.**2)
        for step in range(3):
            f,*_=a.diagnose(u,p,mesh.gradient(u),.05)
            q,*_=b.diagnose(u,p+1234*step,mesh.gradient(u),.05)
            self.assertEqual(f['positive']+f['negative'],0)
            self.assertEqual(f['markers'],q['markers'])
            self.assertAlmostEqual(f['pressure_pa'],q['pressure_pa'])
            self.assertAlmostEqual(f['max_turns'],0.)
        self.assertGreater(np.min(a.phi-a.origin),0.)
        np.testing.assert_array_equal(a.z,mesh.axes[2])
        np.testing.assert_array_equal(a.coords(55.,a.phi)[2],np.broadcast_to(np.arange(14)[:,None],a.phi.shape))

    def test_mechanical_work(self):
        mesh=Mesh((12,12,12)); w=Wall(mesh,Model())
        u=np.random.default_rng(3).normal(size=(3,)+mesh.shape)
        m=np.ones(mesh.shape)
        f=forces(mesh,w.model,m,u,mesh.gradient(u),w.theta,[m,m,m])
        self.assertLess(abs(np.sum(f['screw']*u,axis=0)).max(),1e-12)
        for k in ('mixing','rivet'):
            self.assertLess(np.sum(mesh.vol*u*f[k]),0.)
        np.testing.assert_allclose((mesh.vol*f['mixing']).sum(axis=(1,2,3)),0.,atol=1e-7)
        x=forces(mesh,replace(w.model,mixing=0.),m,u,mesh.gradient(u),w.theta,[m,m,m])
        self.assertFalse(x['mixing'].any())

    def test_short_run(self):
        r=run(steps=5,every=1)
        self.assertGreater(r['marker_min_gap'],0.)
        self.assertLess(r['max_div'],1e-10)
        self.assertLess(r['relative_balance'],1e-12)
        self.assertFalse(r['collapse_detected'])
        self.assertLessEqual(r['work_j']['rivet'],0.)
        self.assertEqual(r['frames'][0]['positive']+r['frames'][0]['negative'],0)
