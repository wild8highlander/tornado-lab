"""Юнит-тесты для v6: неравномерная z-сетка, точность шаблона и рост скоркарда."""

from __future__ import annotations

import sys
import unittest
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from master_lab.stretched_lattice_v6 import build_stretched_z_grid, z_nonuniform_weights
from scripts.run_v6_corner_flow_experiment import run_case


class TestV6StretchedGrid(unittest.TestCase):
    def test_nonuniform_stencil_exact_on_quadratic(self):
        """Точный 3-точечный шаблон на неравномерной сетке даёт нулевую ошибку на 1, z, z²."""
        zs = build_stretched_z_grid(1200.0, 12, stretch_power=2.6)
        for k in range(1, len(zs) - 1):
            hm = float(zs[k] - zs[k - 1])
            hp = float(zs[k + 1] - zs[k])
            (d1m, d10, d1p), (d2m, d20, d2p) = z_nonuniform_weights(hm, hp)
            zm, z0, zp = float(zs[k - 1]), float(zs[k]), float(zs[k + 1])

            self.assertAlmostEqual(d1m + d10 + d1p, 0.0, places=12)
            self.assertAlmostEqual(d1m * zm + d10 * z0 + d1p * zp, 1.0, places=11)
            self.assertAlmostEqual(d2m + d20 + d2p, 0.0, places=12)
            self.assertAlmostEqual(d2m * zm + d20 * z0 + d2p * zp, 0.0, places=10)
            self.assertAlmostEqual(d2m * zm**2 + d20 * z0**2 + d2p * zp**2, 2.0, places=8)

    def test_stretched_grid_resolves_thin_layer_and_improves_scorecard(self):
        """Сгущённая сетка у земли уменьшает dz₀ и поднимает общий балл до 100%."""
        c_base = run_case("v5_baseline", z_trans_m=250.0, stretched=False, nx=6, ny=6, nz=7)
        c_thin = run_case("v6_thin_stretched", z_trans_m=20.0, stretched=True, nx=6, ny=6, nz=7)
        self.assertLess(c_thin["dz_ground_m"], c_base["dz_ground_m"] * 0.15)
        self.assertGreater(c_thin["scorecard_overall_pct"], c_base["scorecard_overall_pct"])
        self.assertEqual(c_thin["boundary_layer_score_pct"], 100.0)
        self.assertLess(c_thin["leading_eig_residual"], 1e-5)


if __name__ == "__main__":
    unittest.main()
