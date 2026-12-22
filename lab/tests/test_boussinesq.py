import math
import unittest

import numpy as np

from core.boussinesq import (
    BoussinesqTornadoSimulation,
    run_grid_convergence,
    run_timestep_convergence,
)


class BoussinesqExtensionTests(unittest.TestCase):
    def test_initial_and_advanced_velocity_remain_divergence_free(self):
        sim = BoussinesqTornadoSimulation({"grid": 8, "dt": 0.001, "re": 200})
        self.assertLess(float(np.max(np.abs(sim.grid.divergence(sim.u_hat)))), 1e-10)
        sim.step(2)
        self.assertLess(float(np.max(np.abs(sim.grid.divergence(sim.u_hat)))), 1e-9)

    def test_step_and_diagnostics_are_finite(self):
        sim = BoussinesqTornadoSimulation({"grid": 8, "dt": 0.001, "re": 200})
        sim.step(2)
        for value in sim.history[-1].values():
            self.assertTrue(math.isfinite(float(value)))

    def test_full_3d_field_export(self):
        import tempfile
        from pathlib import Path
        sim = BoussinesqTornadoSimulation({"grid": 8, "dt": 0.001})
        with tempfile.TemporaryDirectory() as tmp:
            target = sim.export_fields(Path(tmp) / "fields.npz")
            with np.load(target) as data:
                self.assertEqual(data["u"].shape, (8, 8, 8))
                self.assertEqual(data["buoyancy"].shape, (8, 8, 8))
                self.assertEqual(data["pressure"].shape, (8, 8, 8))

    def test_pressure_is_zero_mean(self):
        sim = BoussinesqTornadoSimulation({"grid": 8, "dt": 0.001})
        p = sim.pressure()
        self.assertAlmostEqual(float(np.mean(p)), 0.0, places=12)
        self.assertTrue(np.all(np.isfinite(p)))

    def test_invalid_parameters_rejected(self):
        with self.assertRaises(ValueError):
            BoussinesqTornadoSimulation({"grid": 8, "prandtl": 0})

    def test_convergence_helpers_run_and_hold_end_time(self):
        base = {"grid": 8, "dt": 0.001, "re": 200, "prandtl": 0.71, "n2": 0.1}
        spatial = run_grid_convergence(base, grids=(8,), steps=1)
        self.assertEqual(spatial["results"][0]["grid"], 8)
        temporal = run_timestep_convergence(base, dts=(0.001, 0.0005), steps=2)
        self.assertAlmostEqual(temporal["final_time"], 0.002)
        self.assertEqual(temporal["results"][1]["steps"], 4)

    def test_les_closure_is_optional_and_reports_zero_when_disabled(self):
        sim = BoussinesqTornadoSimulation({"grid": 8, "dt": 0.0005, "les_enabled": False})
        d = sim.diagnostics()
        self.assertEqual(d["eddy_viscosity_max"], 0.0)
        self.assertEqual(d["sgs_kinetic_dissipation"], 0.0)
        self.assertEqual(d["sgs_buoyancy_dissipation"], 0.0)

    def test_les_closure_produces_nonnegative_sgs_dissipation(self):
        sim = BoussinesqTornadoSimulation({
            "grid": 8, "dt": 0.0002, "les_enabled": True,
            "smagorinsky_cs": 0.16, "turbulent_prandtl": 0.7,
        })
        d0 = sim.diagnostics()
        self.assertGreaterEqual(d0["eddy_viscosity_max"], 0.0)
        self.assertGreaterEqual(d0["sgs_kinetic_dissipation"], 0.0)
        self.assertGreaterEqual(d0["sgs_buoyancy_dissipation"], 0.0)
        # The SGS momentum term must remove resolved kinetic energy for this
        # positive eddy-viscosity closure (periodic domain, divergence-free u).
        baseline = BoussinesqTornadoSimulation({"grid": 8, "dt": 0.0002, "les_enabled": False})
        rhs_les = sim._velocity_rhs(sim.u_hat, sim.b_hat)
        rhs_base = baseline._velocity_rhs(baseline.u_hat, baseline.b_hat)
        sgs_force = sim.grid.ifft(rhs_les - rhs_base)
        u = sim.grid.velocity(sim.u_hat)
        sgs_power = float(np.mean(np.sum(u * sgs_force, axis=0)))
        self.assertLessEqual(sgs_power, 1e-10)
        sim.step(2)
        d1 = sim.diagnostics()
        self.assertTrue(all(math.isfinite(v) for v in d1.values()))
        self.assertGreaterEqual(d1["sgs_kinetic_dissipation"], 0.0)
        self.assertLess(d1["divergence_max"], 1e-9)

    def test_invalid_les_parameters_rejected(self):
        with self.assertRaises(ValueError):
            BoussinesqTornadoSimulation({"grid": 8, "smagorinsky_cs": -0.1})
        with self.assertRaises(ValueError):
            BoussinesqTornadoSimulation({"grid": 8, "turbulent_prandtl": 0.0})


if __name__ == "__main__":
    unittest.main()
