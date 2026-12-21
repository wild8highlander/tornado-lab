import json
import math
import unittest

import numpy as np

from solver import (
    FIBONACCI,
    PHI,
    SpectralGrid,
    TornadoSimulation,
    initial_phi_field,
    phi_geometry,
)
from validation import (
    lamb_oseen_profile,
    radial_convergence_validation,
    radial_lamb_oseen_validation,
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
        # The public state must remain strict JSON, including validation data.
        json.dumps(simulation.state(), allow_nan=False)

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

    def test_taylor_green_matches_exact_solution(self):
        # This also guards the rotational-form sign: with the wrong sign the
        # nonlinear term does not cancel into the exact pressure gradient.
        simulation = TornadoSimulation({
            "grid": 8, "re": 20.0, "dt": 0.02, "mode": "control",
            "rotation": False, "initial_condition": "taylor_green",
            "normalize_energy": False,
        })
        simulation.step(10)
        validation = simulation.last_validation
        self.assertLess(validation["velocity_l2_rel_error"], 1e-6)
        self.assertLess(validation["energy_rel_error"], 1e-6)
        self.assertLess(simulation.history[-1]["divergence_max"], 1e-10)

    def test_abc_is_genuine_beltrami_and_decays_exactly(self):
        simulation = TornadoSimulation({
            "grid": 8, "re": 20.0, "dt": 0.02, "mode": "control",
            "rotation": False, "initial_condition": "abc",
            "normalize_energy": False,
        })
        u = simulation.grid.velocity(simulation.u_hat)
        w = simulation.grid.vorticity(simulation.u_hat)
        self.assertLess(float(np.max(np.abs(w - u))), 1e-10)
        simulation.step(10)
        self.assertLess(simulation.last_validation["velocity_l2_rel_error"], 1e-6)
        self.assertLess(simulation.history[-1]["divergence_max"], 1e-10)

    def test_analytical_modes_reject_forcing_and_gyre(self):
        with self.assertRaises(ValueError):
            TornadoSimulation({
                "grid": 8, "initial_condition": "taylor_green",
                "mode": "gyre", "rotation": False,
            })
        with self.assertRaises(ValueError):
            TornadoSimulation({
                "grid": 8, "initial_condition": "abc",
                "mode": "control", "rotation": True,
            })

    def test_lamb_oseen_profile_and_radial_convergence(self):
        profile = lamb_oseen_profile(np.array([0.0, 0.5, 2.0]), gamma=1.0,
                                     viscosity=0.1, time=0.2)
        self.assertEqual(profile["u_theta"][0], 0.0)
        self.assertTrue(np.all(np.isfinite(profile["omega_z"])))
        coarse = radial_lamb_oseen_validation(n=64)
        fine = radial_lamb_oseen_validation(n=128)
        self.assertLess(fine["omega_l2_relative_error"], coarse["omega_l2_relative_error"] / 3.0)
        convergence = radial_convergence_validation(grids=(64, 128, 256))
        self.assertGreater(convergence["omega_observed_orders"][-1], 1.5)
        self.assertGreater(convergence["velocity_observed_orders"][-1], 1.5)


if __name__ == "__main__":
    unittest.main()
