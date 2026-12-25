"""Юнит-тесты для v5: пассивная ЭМ-диагностика и честный эмпирический скоркард."""

from __future__ import annotations

import sys
import unittest
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from master_lab.config import ControlVector
from master_lab.master_equation import evaluate_si_conical_master
from master_lab.debris_lift_module import DebrisLiftConfig, compute_rivet_lift_profiles
from master_lab.em_diagnostics import EMConfig, compute_em_diagnostics
from master_lab.empirical_benchmark import evaluate_empirical_scorecard


class TestV5EMAndEmpirical(unittest.TestCase):
    def setUp(self):
        self.cfg = ControlVector(cone_mode="smooth_tanh", cyl_enabled=True, pierce_enabled=True, nr=40, nz=32)
        self.si = evaluate_si_conical_master(self.cfg)
        self.deb = compute_rivet_lift_profiles(self.si["r_1d"], self.si["z_1d"], self.cfg, DebrisLiftConfig())

    def test_em_diagnostics_finite_and_subdominant(self):
        """ЭМ-поля конечны, а отношение ЭМ-силы к градиенту давления мало (не ломает динамику)."""
        em = compute_em_diagnostics(
            self.si["r_1d"], self.si["z_1d"], self.si["u_theta_total"],
            self.deb["c_dust"], self.si["cone"]["dp_dr_analytic"],
            rho_s=self.cfg.rho_s, em_cfg=EMConfig(),
        )
        m = em["metrics"]
        self.assertGreater(m["E_max_v_per_m"], 0.0)
        self.assertGreater(m["B_z_axis_max_nt"], 0.0)
        self.assertLess(m["elec_to_pressure_ratio"], 0.05)
        self.assertTrue(m["newton_3laws_preserved"])

    def test_empirical_scorecard_honest_bounds(self):
        """Скоркард возвращает баллы в [0, 100] и честно отмечает толстый приземный слой."""
        sc = evaluate_empirical_scorecard(
            self.si["metrics"],
            self.deb["metrics"],
            {"crosswind_drift_mag_ms": 1.6},
            z_trans_m=self.cfg.z_trans_m,
        )
        self.assertGreaterEqual(sc["overall_similarity_pct"], 0.0)
        self.assertLessEqual(sc["overall_similarity_pct"], 100.0)
        layer_check = [c for c in sc["checks"] if "приземного слоя" in c["metric"]][0]
        self.assertEqual(layer_check["status"], "MISMATCH")


if __name__ == "__main__":
    unittest.main()
