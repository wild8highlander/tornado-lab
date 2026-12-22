import math
import unittest

import numpy as np

from core.solver import (
    FIBONACCI,
    PHI,
    SpectralGrid,
    TornadoSimulation,
    initial_phi_field,
    phi_geometry,
)


class PhiGyreSolverTests(unittest.TestCase):
    def test_fibonacci_geometry_has_golden_ratio(self):
        geometry = phi_geometry()
        self.assertEqual(geometry["circulations"], list(FIBONACCI))
        self.assertAlmostEqual(geometry["monograph_rho"], PHI, places=12)
        self.assertAlmostEqual(geometry["R1_over_R2"], PHI, places=12)
        self.assertAlmostEqual(geometry["ratio"], 1.0 / PHI, places=12)
        self.assertEqual(len(geometry["centers"]), 4)

    def test_initial_field_is_divergence_free(self):
        grid = SpectralGrid(8)
        u_hat, _ = initial_phi_field(grid)
        divergence = grid.divergence(u_hat)
        self.assertLess(float(np.max(np.abs(divergence))), 1e-10)

    def test_random_projection_is_divergence_free(self):
        grid = SpectralGrid(8)
        rng = np.random.default_rng(7)
        field = rng.normal(size=(3, 8, 8, 8)) + 1j * rng.normal(size=(3, 8, 8, 8))
        projected = grid.project(field)
        # The input above is already a Fourier-like array; projection must still
        # remove the longitudinal component to machine precision.
        self.assertLess(float(np.max(np.abs(grid.divergence(projected)))), 1e-10)

    def test_control_step_is_finite_and_recorded(self):
        simulation = TornadoSimulation({"grid": 8, "mode": "control", "re": 200, "dt": 0.02})
        simulation.step(3)
        self.assertEqual(len(simulation.history), 4)
        self.assertEqual(simulation.history[-1]["step"], 3)
        for value in simulation.history[-1].values():
            if isinstance(value, float):
                self.assertTrue(math.isfinite(value))
        self.assertLess(simulation.history[-1]["divergence_max"], 1e-10)

    def test_gyre_kick_is_finite_and_measured(self):
        simulation = TornadoSimulation({"grid": 8, "mode": "gyre", "re": 200, "dt": 0.02, "kick_every": 1})
        simulation.step(2)
        self.assertNotEqual(simulation.history[-1]["gyre_mean_angle"], 0.0)
        self.assertLess(simulation.history[-1]["divergence_max"], 1e-10)

    def test_csv_has_header_and_rows(self):
        simulation = TornadoSimulation({"grid": 8, "mode": "control"})
        simulation.step(2)
        rows = simulation.history_csv().strip().splitlines()
        # header + initial state + two advanced states
        self.assertEqual(len(rows), 4)
        self.assertTrue(rows[0].startswith("time,step,energy"))


if __name__ == "__main__":
    unittest.main()
