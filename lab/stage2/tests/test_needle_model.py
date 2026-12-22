"""Stage-8 regression tests for the reduced-order mixed-needle model."""
from pathlib import Path
import sys
import math
import unittest
import numpy as np

LAB = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(LAB))
from stage2.needle_model import (  # noqa: E402
    NeedleConfig, build_tornado_ensemble, diagnostics, diffuse_core,
    filament_length, induced_velocity, run_scenario,
)


class Stage8NeedleTests(unittest.TestCase):
    def setUp(self):
        self.cfg = NeedleConfig(axial_count_per_class=3, kelvin_points=384)

    def test_requested_dimensionless_geometry(self):
        self.assertAlmostEqual(self.cfg.needle_length / self.cfg.transverse_diameter, 40.0, places=12)
        self.assertAlmostEqual(self.cfg.core_radius, self.cfg.transverse_diameter / 2.0, places=15)

    def test_all_three_classes_coexist(self):
        filaments = build_tornado_ensemble(self.cfg)
        kinds = {f.kind for f in filaments}
        self.assertEqual(kinds, {"filament", "subvortex", "kelvin"})
        self.assertEqual(sum(f.kind == "filament" for f in filaments), 3)
        self.assertEqual(sum(f.kind == "subvortex" for f in filaments), 3)
        self.assertEqual(sum(f.kind == "kelvin" for f in filaments), 1)

    def test_closed_periodic_curves_have_finite_segment_lengths(self):
        for f in build_tornado_ensemble(self.cfg):
            d = np.roll(f.points, -1, axis=0) - f.points
            d -= self.cfg.box_length * np.round(d / self.cfg.box_length)
            lengths = np.linalg.norm(d, axis=1)
            self.assertTrue(np.all(np.isfinite(lengths)))
            self.assertTrue(np.all(lengths > 0.0))
            # A closed curve has zero net displacement on the periodic lift.
            winding = np.sum(d, axis=0) / self.cfg.box_length
            self.assertTrue(np.allclose(winding, np.round(winding), atol=1e-10))
            self.assertGreater(filament_length(f.points, self.cfg.box_length), 0.0)

    def test_biot_savart_velocity_is_finite(self):
        fs = build_tornado_ensemble(self.cfg)
        velocities = induced_velocity(fs, self.cfg.core_radius, self.cfg.box_length)
        self.assertEqual(len(velocities), len(fs))
        for v in velocities:
            self.assertEqual(v.ndim, 2)
            self.assertEqual(v.shape[1], 3)
            self.assertTrue(np.all(np.isfinite(v)))

    def test_viscous_core_growth(self):
        a0 = self.cfg.core_radius
        t = 0.25
        expected = math.sqrt(a0 * a0 + 4.0 * self.cfg.viscosity * t)
        self.assertAlmostEqual(diffuse_core(self.cfg, t), expected, places=15)
        self.assertGreater(diffuse_core(self.cfg, t), a0)

    def test_scenario_weights_do_not_remove_any_class(self):
        result = run_scenario("test", {"filament": 1.4, "subvortex": 0.9, "kelvin": 1.2}, self.cfg)
        self.assertEqual(set(result["before"]["classes"]), {"filament", "subvortex", "kelvin"})
        self.assertEqual(result["before"]["filament_count"], 7)
        self.assertTrue(np.isfinite(result["after_one_rk2_step"]["max_induced_speed"]))

    def test_diagnostics_label_units_and_model_scope(self):
        d = diagnostics(build_tornado_ensemble(self.cfg), self.cfg)
        self.assertEqual(d["units"], "dimensionless")
        self.assertEqual(d["model"], "regularized_biot_savart_vortex_filament")
        self.assertEqual(len(d["limitations"]), 4)


if __name__ == "__main__":
    unittest.main()
