"""Юнит-тесты для конвейера v7 загрузки доплеровских профилей (DOW/RaXPol CSV)."""

from __future__ import annotations

import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from master_lab.radar_profile_ingest import (
    evaluate_abscissa_radar_vs_model,
    fit_master_cone_to_radar,
    generate_literature_envelope_csv,
    load_radar_profile_csv,
)


class TestV7RadarIngest(unittest.TestCase):
    def test_csv_load_fit_and_abscissa(self):
        """Проверяет полный цикл: запись CSV -> загрузка -> фит -> сравнение σ_max."""
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp) / "test_profile.csv"
            generate_literature_envelope_csv(
                p, r0_m=50.0, alpha_c=0.10, u_max_ms=65.0,
                w_up_ms=22.0, w_down_ms=-15.0, r_pierce_m=36.0, noise_ms=0.2, seed=3,
            )
            data = load_radar_profile_csv(p)
            self.assertGreater(len(data["z_m"]), 100)

            fit = fit_master_cone_to_radar(data, z_trans_m=20.0)
            self.assertGreater(fit["r2"], 0.98)
            self.assertAlmostEqual(fit["r0_m"], 50.0, delta=4.0)
            self.assertAlmostEqual(fit["u_max_ref_ms"], 65.0, delta=4.0)

            cmp = evaluate_abscissa_radar_vs_model(data, fit, nx=6, ny=6, nz=7, z_trans_m=20.0)
            self.assertLess(cmp["radar_eig_residual"], 1e-5)
            self.assertLess(cmp["model_eig_residual"], 1e-5)
            self.assertLess(cmp["newton_3_max_res"], 1e-13)


if __name__ == "__main__":
    unittest.main()
