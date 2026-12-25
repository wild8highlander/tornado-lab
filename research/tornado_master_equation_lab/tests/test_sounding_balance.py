import sys
import unittest
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from master_lab.config import ControlVector
from master_lab.master_equation import evaluate_si_conical_master
from master_lab.sounding_balance import project_pressure, sounding

UTC = '2013-05-20T12:00:00Z'


class TestSoundingBalance(unittest.TestCase):
    def test_manufactured_pressure(self):
        r = np.linspace(0, 3, 17)
        z = np.linspace(0, 2, 11)
        R, Z = np.meshgrid(r, z)
        exact = (R**2 - 9) * (1 + Z)
        dp, metrics = project_pressure(r, z, 1.2 - 0.1*z, 2*R*(1+Z), R**2-9,
                                       np.zeros_like(R))
        np.testing.assert_allclose(dp, exact, atol=1e-10)
        self.assertLess(metrics['projected']['relative_joint'], 1e-11)

    def test_profile_and_limits(self):
        bg = sounding([0, 71], UTC)
        np.testing.assert_allclose(bg['p_pa'], [96600, 95800])
        self.assertAlmostEqual(bg['mixing_ratio'][0], 0.01511)
        self.assertAlmostEqual(bg['rho'][0], 1.13150071, places=7)
        for heights, utc in [([0, 50000], UTC), ([0, 100], 'missing')]:
            with self.assertRaises(ValueError):
                sounding(heights, utc)
        with self.assertRaises(ValueError):
            evaluate_si_conical_master(ControlVector(enable_c_hold=True), sounding_utc=UTC)
        with self.assertRaises(ValueError):
            evaluate_si_conical_master(ControlVector(), sounding_utc=UTC, vertical_weight=0)

    def test_both_profiles_and_control(self):
        cfg = ControlVector()
        base = evaluate_si_conical_master(cfg)
        self.assertNotIn('sounding_balance', base)
        for utc in (UTC, UTC.replace('T12', 'T18')):
            result = evaluate_si_conical_master(cfg, sounding_utc=utc)
            for key in ('u_r_total', 'u_theta_total', 'u_z_total'):
                np.testing.assert_array_equal(result[key], base[key])
            state = result['sounding_balance']
            np.testing.assert_array_equal(state['delta_p'][:, -1], 0)
            metrics = state['metrics']
            for key in ('radial_rms_pa_m', 'vertical_rms_pa_m', 'relative_joint',
                        'centred_relative_joint'):
                self.assertLess(metrics['projected'][key], metrics['original'][key])
            self.assertTrue(np.all(result['r_funnel'] == 0))

    def test_funnel_responds_to_pressure(self):
        result = evaluate_si_conical_master(ControlVector(u_max_ref=60.), sounding_utc=UTC)
        self.assertGreater(result['r_funnel'].max(), 0.)
        self.assertLess(result['r_funnel'].max(), result['r_1d'][-1])
