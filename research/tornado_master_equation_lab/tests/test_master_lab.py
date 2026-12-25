"""Набор честных математических тестов для доработанной мастер-формулы торнадо.

Запуск: python3 -m unittest discover -s tests -v
"""

from __future__ import annotations

import math
import sys
import unittest
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from master_lab.config import (
    ControlVector,
    THETA_NEEDLE_MACRO_RAD,
    THETA_NEEDLE_MICRO_RAD,
)
from master_lab.cone_profile import (
    conical_tornado_state,
    zeta_axis_exact,
    zeta_axis_legacy_pdf,
)
from master_lab.master_equation import evaluate_si_conical_master
from master_lab.needles_twist import (
    divergence_free_needle_perturbation_3d,
    needle_twist_effect_metric,
    rodrigues_twist_increment,
)


class TestMasterEquationLab(unittest.TestCase):
    def test_zeta_axis_sqrt_e_correction(self):
        """Проверяет, что численный ротор у оси совпадает с 2√e u_max / r_c, а не 2 u_max / r_c."""
        cfg = ControlVector(cone_mode="cylinder", nr=400, domain_radius_m=200.0)
        r = np.linspace(0.0, 200.0, 400)
        z = np.array([0.0])
        R, Z = np.meshgrid(r, z)
        state = conical_tornado_state(R, Z, cfg)

        dr = r[1] - r[0]
        zeta_num = 2.0 * (state["u_theta"][0, 1] / dr)
        zeta_exact = float(zeta_axis_exact(z, cfg)[0])
        zeta_legacy = float(zeta_axis_legacy_pdf(z, cfg)[0])

        self.assertLess(abs(zeta_num - zeta_exact) / zeta_exact, 0.01)
        self.assertGreater(abs(zeta_num - zeta_legacy) / zeta_exact, 0.35)

    def test_cone_widens_upward_with_lateral_cylinder(self):
        """С боковым цилиндром радиус ядра растёт вверх и превышает случай без него."""
        cfg_no_cyl = ControlVector(cone_mode="smooth_tanh", cyl_enabled=False)
        cfg_cyl = ControlVector(cone_mode="smooth_tanh", cyl_enabled=True)
        r_no = evaluate_si_conical_master(cfg_no_cyl)["metrics"]["r_c_top_m"]
        r_yes = evaluate_si_conical_master(cfg_cyl)["metrics"]["r_c_top_m"]
        self.assertGreater(r_yes, r_no)

    def test_rodrigues_increment_preserves_norm(self):
        """Исправленный оператор B_θ[u] - u сохраняет норму с точностью O(δ²/|ω|²)."""
        cfg = ControlVector()
        for ang in (THETA_NEEDLE_MACRO_RAD, THETA_NEEDLE_MICRO_RAD):
            m = needle_twist_effect_metric(ang, cfg)
            self.assertLess(m["max_rel_norm_drift"], 1e-6)

    def test_rodrigues_zero_angle_gives_zero_increment(self):
        """При нулевом угле инкремент равен нулю (нет паразитной накачки +u)."""
        u = np.array([[10.0, -5.0, 2.0], [1.0, 3.0, -4.0]])
        w = np.array([[0.0, 0.0, 1.0], [0.2, -0.1, 0.8]])
        du = rodrigues_twist_increment(u, w, theta_rad=0.0)
        self.assertAlmostEqual(float(np.max(np.abs(du))), 0.0, places=14)

    def test_piercing_cylinder_creates_counterflow(self):
        """Пронзающий сверху вниз канал создаёт область нисходящего потока w < 0."""
        cfg_off = ControlVector(pierce_enabled=False)
        cfg_on = ControlVector(pierce_enabled=True, w_down_ms=-26.0, R_pierce_m=42.0)
        m_off = evaluate_si_conical_master(cfg_off)["metrics"]
        m_on = evaluate_si_conical_master(cfg_on)["metrics"]
        self.assertEqual(m_off["counterflow_area_fraction"], 0.0)
        self.assertGreater(m_on["counterflow_area_fraction"], 0.0)
        self.assertLess(m_on["max_downdraft_ms"], 0.0)

    def test_c_hold_transparency(self):
        """При enable_c_hold=False видна ненулевая реальная невязка циклострофического баланса."""
        cfg_free = ControlVector(enable_c_hold=False)
        cfg_held = ControlVector(enable_c_hold=True)
        m_free = evaluate_si_conical_master(cfg_free)["metrics"]
        m_held = evaluate_si_conical_master(cfg_held)["metrics"]
        self.assertGreater(m_free["cyclostrophic_residual_pa_per_m"], 0.0)
        self.assertGreater(m_free["reported_residual_with_c_hold_flag"], 0.0)
        self.assertEqual(m_held["reported_residual_with_c_hold_flag"], 0.0)

    def test_needle_3d_divergence_free(self):
        """Возмущение от очагов игл δu = ∇ × A имеет малую относительную дивергенцию."""
        cfg = ControlVector(n_nucleation_sites=12)
        res = divergence_free_needle_perturbation_3d(nx=20, ny=20, nz=20, cfg=cfg)
        self.assertLess(res["div_to_grad_ratio"], 0.25)

    def test_user_twist_angles_exact(self):
        """Проверяет точные значения углов π/30 (6°) и π/1200 (0.15°)."""
        self.assertAlmostEqual(math.degrees(THETA_NEEDLE_MACRO_RAD), 6.0, places=10)
        self.assertAlmostEqual(math.degrees(THETA_NEEDLE_MICRO_RAD), 0.15, places=10)


if __name__ == "__main__":
    unittest.main()
