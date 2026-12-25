import math
import sys
import unittest
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from phi_model import (
    PHI, PHI_TABLE2, cassini_certificate, d5_modes,
    direct_linearization, dominant_frequency, kinetic_energy_proxy,
    lifetime_in_turnovers, rectangular_positions,
    symmetric_family_residual, zero_drift_identity,
    integrate_trajectory,
)


class PhiModelTests(unittest.TestCase):
    def test_phi_identities(self):
        self.assertAlmostEqual(PHI**2, PHI + 1.0, places=14)
        self.assertAlmostEqual(PHI - 1.0, 1.0 / PHI, places=14)

    def test_zero_drift_identity_and_symmetric_family(self):
        gamma = (13, 21, 21, 34)
        result = zero_drift_identity(1.6, 0.8, gamma)
        self.assertLess(result["relative_residual"], 1e-12)
        self.assertLess(symmetric_family_residual((89, 89, 144, 144), (0.3, 0.8, 1.5)), 1e-12)

    def test_cassini_certificates_cover_asymmetric_table(self):
        rows = [g for g, _, _ in PHI_TABLE2 if g[0] != g[1]]
        self.assertEqual(len(rows), 6)
        for gamma in rows:
            certificate = cassini_certificate(gamma)
            self.assertTrue(certificate["no_zero_drift_for_positive_scales"])
            self.assertIn(abs(certificate["C2"]), (1.0,))

    def test_cubic_and_direct_linearization_agree(self):
        cubic = d5_modes(1.0, PHI, 1.0)["sigma"]
        direct = direct_linearization((1.0, 1.0, PHI, PHI))
        self.assertEqual(direct["zero_mode_count"], 2)
        for a, b in zip(cubic, direct["positive_rates"]):
            self.assertAlmostEqual(a, b, places=9)
        self.assertLess(direct["jacobian_fd_scaled_error"], 1e-8)

    def test_old_literal_convention_is_not_silently_equated(self):
        standard = direct_linearization((1.0, 1.0, PHI, PHI))["positive_rates"]
        literal = direct_linearization((1.0, 1.0, PHI, PHI), literal_monograph=True)["positive_rates"]
        self.assertGreater(abs(standard[0] - literal[0]), 0.05)

    def test_energy_proxy_and_lifetime_units(self):
        positions = rectangular_positions(PHI, 1.0)
        energy = kinetic_energy_proxy(positions, (1.0, 1.0, PHI, PHI))
        self.assertAlmostEqual(energy, 3.0 / math.pi, places=13)
        units = lifetime_in_turnovers()
        self.assertAlmostEqual(units["tau_phi_model_time"], 365.79229229212825, places=10)
        self.assertAlmostEqual(units["tau_phi_in_turnovers"], 152.4157902758726, places=10)
        self.assertAlmostEqual(
            units["tau_phi_in_turnovers"], units["closed_form_tau_over_turnover"], places=12
        )

    def test_short_trajectory_is_finite_and_conserves_impulse(self):
        result = integrate_trajectory((89.0, 89.0, 144.0, 144.0), dt=0.002,
                                      steps=20, record_every=1, perturbation=1e-6)
        rows = result["rows"]
        self.assertEqual(len(rows), 21)
        for row in rows:
            for key in ("R1", "R2", "rho", "impulse_x", "impulse_y"):
                self.assertTrue(math.isfinite(row[key]))
        self.assertLess(abs(rows[-1]["impulse_x"] - rows[0]["impulse_x"]), 1e-9)
        self.assertLess(abs(rows[-1]["impulse_y"] - rows[0]["impulse_y"]), 1e-9)

    def test_dominant_frequency_bin(self):
        dt = 0.01
        n = 1000
        t = np.arange(n) * dt
        # bin 20 has frequency 20/(n*dt)=2 Hz.
        series = np.sin(2.0 * math.pi * 2.0 * t)
        result = dominant_frequency(series, dt)
        self.assertEqual(result["bin_index"], 20)
        self.assertAlmostEqual(result["frequency"], 2.0, places=12)


if __name__ == "__main__":
    unittest.main()
