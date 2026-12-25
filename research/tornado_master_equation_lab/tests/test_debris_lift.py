"""Юнит-тесты для модуля подъёма пыли, вязкости, силы, давления и утончения ствола."""

from __future__ import annotations

import sys
import unittest
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from master_lab.config import ControlVector
from master_lab.debris_lift_module import DebrisLiftConfig, compute_rivet_lift_profiles


class TestDebrisLiftModule(unittest.TestCase):
    def setUp(self):
        self.cfg = ControlVector(cone_mode="smooth_tanh", cyl_enabled=True)
        self.dcfg = DebrisLiftConfig()
        self.r = np.linspace(0.0, 350.0, 80)
        self.z = np.linspace(0.0, 1200.0, 64)
        self.res = compute_rivet_lift_profiles(self.r, self.z, self.cfg, self.dcfg)

    def test_lower_trunk_thins_near_ground(self):
        """У земли утончённый радиус ядра строго меньше исходного."""
        m = self.res["metrics"]
        self.assertLess(m["r_c_ground_thinned_m"], m["r_c_ground_orig_m"])
        self.assertGreater(m["throat_thinning_pct"], 20.0)

    def test_effective_viscosity_increases_with_dust(self):
        """Взвешенные частицы повышают эффективную вязкость смеси."""
        m = self.res["metrics"]
        self.assertGreater(m["nu_eff_max_m2s"], m["nu_base_m2s"])

    def test_upward_pressure_redistribution(self):
        """У земли дополнительное разрежение (< 0), наверху компенсирующий подъём (> 0)."""
        m = self.res["metrics"]
        self.assertLess(m["dp_lift_ground_pa"], 0.0)
        self.assertGreater(m["dp_lift_top_pa"], 0.0)

    def test_weh_signature_present(self):
        """В центре оси пыли меньше, чем в кольце выброшенных частиц (WEH)."""
        m = self.res["metrics"]
        self.assertLess(m["weh_axis_to_ring_ratio"], 0.5)
        self.assertGreater(m["dust_cloud_upper_mean"], 0.0)


if __name__ == "__main__":
    unittest.main()
