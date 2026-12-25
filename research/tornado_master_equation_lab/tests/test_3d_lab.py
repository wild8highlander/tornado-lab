"""Честные тесты для 3D-лаборатории: зеркальные гиперболы, сохранность игл и матрица решётки."""

from __future__ import annotations

import sys
import unittest
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from master_lab.config import ControlVector
from master_lab.mirror_hyperbolas import (
    HyperbolaConfig,
    mirror_hyperbola_field_3d,
    needle_survival_index,
)
from master_lab.lab_3d import assemble_full_3d_state, run_lattice_stability_stage


class TestFull3DLab(unittest.TestCase):
    def test_mirror_hyperbolas_are_divergence_free_in_xy(self):
        """Чистая гиперболическая пара Ψ_hyp = Λ(z)xy строго бездивергентна: ∂ux/∂x + ∂uy/∂y = 0."""
        xs = np.linspace(-200.0, 200.0, 25)
        ys = np.linspace(-200.0, 200.0, 25)
        zs = np.linspace(0.0, 1000.0, 5)
        X, Y, Z = np.meshgrid(xs, ys, zs, indexing="ij")
        hcfg = HyperbolaConfig(strain_rate_s1=0.02, angle_deg=33.0)
        h = mirror_hyperbola_field_3d(X, Y, Z, hcfg)

        dx = xs[1] - xs[0]
        dy = ys[1] - ys[0]
        div_xy = np.gradient(h["ux_pure"], dx, axis=0) + np.gradient(h["uy_pure"], dy, axis=1)
        # Во внутренних точках линейное поле даёт нулевую дивергенцию до машинной точности
        self.assertLess(float(np.max(np.abs(div_xy[1:-1, 1:-1, :]))), 1e-12)

    def test_needle_survival_drops_under_crosswind_drift(self):
        """При росте бокового сноса сохранность игл строго падает."""
        s_calm = needle_survival_index(2.0, anchoring_speed_ms=15.0, shear_ratio=0.1)
        s_strong = needle_survival_index(25.0, anchoring_speed_ms=15.0, shear_ratio=1.2)
        self.assertGreater(s_calm, 0.9)
        self.assertLess(s_strong, 0.3)

    def test_regime_b_has_lower_needle_survival_than_regime_a(self):
        """Режим B (сильный снос) разрушает иглы сильнее режима A."""
        cfg = ControlVector()
        ha = HyperbolaConfig(strain_rate_s1=0.012, crosswind_drift_x_ms=1.0, crosswind_drift_y_ms=0.5)
        hb = HyperbolaConfig(strain_rate_s1=0.032, crosswind_drift_x_ms=22.0, crosswind_drift_y_ms=11.0)
        sa = assemble_full_3d_state(cfg, ha, nx=8, ny=8, nz=6)
        sb = assemble_full_3d_state(cfg, hb, nx=8, ny=8, nz=6)
        self.assertGreater(sa["summary"]["mean_needle_survival"], sb["summary"]["mean_needle_survival"])

    def test_sparse_lattice_operator_and_eigen_residual(self):
        """Разреженная матрица 3D-решётки даёт корректное собственное значение с малой невязкой."""
        cfg = ControlVector()
        ha = HyperbolaConfig(strain_rate_s1=0.012, crosswind_drift_x_ms=1.0)
        state = assemble_full_3d_state(cfg, ha, nx=6, ny=6, nz=5)
        lat = run_lattice_stability_stage(state, cfg)
        spec = lat["spectrum"]
        self.assertEqual(spec["matrix_shape"][0], 3 * 6 * 6 * 5)
        self.assertGreater(spec["nonzeros"], 0)
        self.assertLess(spec["leading_eig_residual"], 1e-4)


if __name__ == "__main__":
    unittest.main()
