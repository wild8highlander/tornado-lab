"""Юнит-тесты для проверки всех трёх законов Ньютона на 3D/6N матрице."""

from __future__ import annotations

import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from master_lab.config import ControlVector
from master_lab.mirror_hyperbolas import HyperbolaConfig
from master_lab.lab_3d import assemble_full_3d_state
from master_lab.newton_balance import (
    audit_newton_first_law,
    audit_newton_second_law_axis_loads,
    audit_newton_third_law,
    build_coupled_air_debris_matrix_6n,
    compute_coupled_spectrum,
)


class TestNewtonBalance(unittest.TestCase):
    def test_first_law_inertia_exact_zero(self):
        """Однородный поток без внешних сил даёт нулевое ускорение по всем осям x, y, z."""
        res = audit_newton_first_law(nx=6, ny=6, nz=5)
        self.assertTrue(res["passed"])
        self.assertLess(res["max_residual"], 1e-12)

    def test_second_law_axis_load_decomposition(self):
        """2-й закон раскладывает ненулевые физические нагрузки по всем трём осям."""
        cfg = ControlVector()
        hcfg = HyperbolaConfig(strain_rate_s1=0.014, crosswind_drift_x_ms=2.0)
        state = assemble_full_3d_state(cfg, hcfg, nx=7, ny=7, nz=5)
        loads = audit_newton_second_law_axis_loads(state, cfg)
        for ax in ("x", "y", "z"):
            self.assertGreater(loads[ax]["advection_and_hyperbola"], 0.0)
            self.assertGreater(loads[ax]["pressure_gradient"], 0.0)
            self.assertGreater(loads[ax]["total_rms"], 0.0)
        self.assertGreater(loads["x"]["coriolis"], 0.0)
        self.assertEqual(loads["z"]["coriolis"], 0.0)

    def test_third_law_exact_action_reaction(self):
        """Внутренний обмен воздух↔частицы строго удовлетворяет 1ᵀ·K_pair = 0 и F_ab = -F_ba."""
        cfg = ControlVector()
        hcfg = HyperbolaConfig(strain_rate_s1=0.014)
        state = assemble_full_3d_state(cfg, hcfg, nx=6, ny=6, nz=5)
        coupled = build_coupled_air_debris_matrix_6n(state, cfg)
        res = audit_newton_third_law(coupled["K_pair"], coupled["n_nodes"])
        self.assertTrue(res["passed"])
        self.assertLess(res["max_column_sum_residual"], 1e-13)
        self.assertLess(res["max_pair_residual"], 1e-13)

    def test_coupled_6n_matrix_spectrum(self):
        """Сопряжённая 6N-матрица имеет точный размер и сходимый спектр."""
        cfg = ControlVector()
        hcfg = HyperbolaConfig(strain_rate_s1=0.014)
        state = assemble_full_3d_state(cfg, hcfg, nx=6, ny=6, nz=5)
        coupled = build_coupled_air_debris_matrix_6n(state, cfg)
        self.assertEqual(coupled["M_6n"].shape[0], 6 * 6 * 6 * 5)
        spec = compute_coupled_spectrum(coupled["M_6n"], k_eigs=6)
        self.assertLess(spec["leading_eig_residual"], 1e-5)


if __name__ == "__main__":
    unittest.main()
