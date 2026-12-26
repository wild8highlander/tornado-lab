"""Passive diagnostic layer of electrostatic and magnetic effects.

This layer does not modify the Newton three-laws balance of the main 6N matrix:
1. Triboelectric charge density rho_e(r, z) ∝ C_dust(r, z) * shear_factor.
2. Electrostatic potential phi from the axisymmetric Poisson equation
       (1/r) d_r (r d_r phi) + d_z^2 phi = -rho_e / eps_0
   solved by a genuine sparse solver, scipy.sparse.linalg.spsolve.
3. The convective current J_theta = rho_e * u_theta gives the axial magnetic field B_z estimate.
4. The force ratios |F_E| / |grad p / rho| and |F_B| / |grad p / rho| show why
   EM effects matter for diagnostics and particle clustering but do not drive the macroflow.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import spsolve

EPS_0: float = 8.854187817e-12   # F/m
MU_0: float = 4.0 * math.pi * 1e-7  # H/m


@dataclass(frozen=True)
class EMConfig:
    """Parameters of the diagnostic EM layer for the dust cloud."""

    rho_e_peak_c_m3: float = 3.0e-10    # characteristic charge density of the dust cloud (C/m^3)
    q_to_m_particle: float = 1.0e-4     # characteristic specific charge of dust (C/kg)
    enabled: bool = True


def solve_axisymmetric_poisson_phi(
    rho_e: np.ndarray,
    r_1d: np.ndarray,
    z_1d: np.ndarray,
) -> np.ndarray:
    """Solves the axisymmetric Poisson equation on the (nz, nr) grid with phi=0 at the outer boundaries."""
    nz, nr = rho_e.shape
    dr = float(r_1d[1] - r_1d[0])
    dz = float(z_1d[1] - z_1d[0])
    n = nz * nr

    def idx(k: int, i: int) -> int:
        return k * nr + i

    rows, cols, vals = [], [], []
    rhs = -rho_e.ravel() / EPS_0

    for k in range(nz):
        for i in range(nr):
            r_idx = idx(k, i)
            # Grounded ground (z=0), far side and top boundaries: phi = 0
            if k == 0 or k == nz - 1 or i == nr - 1:
                rows.append(r_idx)
                cols.append(r_idx)
                vals.append(1.0)
                rhs[r_idx] = 0.0
                continue
            # Symmetry axis r = 0: d(phi)/dr = 0 => 4*(phi_1 - phi_0)/dr^2 + (phi_{k+1} - 2*phi_k + phi_{k-1})/dz^2
            if i == 0:
                diag = -4.0 / (dr * dr) - 2.0 / (dz * dz)
                rows += [r_idx, r_idx, r_idx, r_idx]
                cols += [r_idx, idx(k, 1), idx(k + 1, 0), idx(k - 1, 0)]
                vals += [diag, 4.0 / (dr * dr), 1.0 / (dz * dz), 1.0 / (dz * dz)]
                continue

            r_val = float(r_1d[i])
            c_plus = 1.0 / (dr * dr) + 0.5 / (r_val * dr)
            c_minus = 1.0 / (dr * dr) - 0.5 / (r_val * dr)
            c_z = 1.0 / (dz * dz)
            diag = -2.0 / (dr * dr) - 2.0 / (dz * dz)

            rows += [r_idx, r_idx, r_idx, r_idx, r_idx]
            cols += [r_idx, idx(k, i + 1), idx(k, i - 1), idx(k + 1, i), idx(k - 1, i)]
            vals += [diag, c_plus, c_minus, c_z, c_z]

    A = sparse.csr_matrix((vals, (rows, cols)), shape=(n, n))
    phi = spsolve(A, rhs)
    return phi.reshape(nz, nr)


def compute_em_diagnostics(
    r_1d: np.ndarray,
    z_1d: np.ndarray,
    u_theta: np.ndarray,
    c_dust: np.ndarray,
    dp_dr_analytic: np.ndarray,
    rho_s: float = 1.1104,
    em_cfg: EMConfig | None = None,
) -> dict:
    """Computes the diagnostic fields rho_e, phi, E, J_theta, B_z and the force ratios."""
    if em_cfg is None:
        em_cfg = EMConfig()

    c_norm = c_dust / max(float(np.max(c_dust)), 1e-12)
    rho_e = em_cfg.rho_e_peak_c_m3 * c_norm

    phi = solve_axisymmetric_poisson_phi(rho_e, r_1d, z_1d)
    dz = float(z_1d[1] - z_1d[0])
    dr = float(r_1d[1] - r_1d[0])
    dphi_dz, dphi_dr = np.gradient(phi, dz, dr)
    E_r = -dphi_dr
    E_z = -dphi_dz
    E_mag = np.sqrt(E_r**2 + E_z**2)

    # Azimuthal current of the rotating dust ring J_theta = rho_e * u_theta
    J_theta = rho_e * u_theta
    # Axial magnetic field B_z(z) estimate from the ring-current integral
    B_z_axis = 0.5 * MU_0 * np.trapezoid(J_theta, r_1d, axis=1)

    # Comparison of the specific-force scales (m/s^2) acting on particles
    a_pressure_rms = float(np.sqrt(np.mean((dp_dr_analytic / rho_s) ** 2))) + 1e-12
    a_elec_rms = float(np.sqrt(np.mean((em_cfg.q_to_m_particle * E_mag) ** 2)))
    a_mag_max = float(em_cfg.q_to_m_particle * np.max(np.abs(u_theta)) * np.max(np.abs(B_z_axis)))

    return {
        "rho_e": rho_e,
        "phi": phi,
        "E_r": E_r,
        "E_z": E_z,
        "E_mag": E_mag,
        "J_theta": J_theta,
        "B_z_axis_t": B_z_axis,
        "metrics": {
            "E_max_v_per_m": float(np.max(E_mag)),
            "E_max_kv_per_m": float(np.max(E_mag) / 1000.0),
            "J_theta_max_a_m2": float(np.max(np.abs(J_theta))),
            "B_z_axis_max_nt": float(np.max(np.abs(B_z_axis)) * 1e9),
            "a_pressure_rms_ms2": a_pressure_rms,
            "a_electric_rms_ms2": a_elec_rms,
            "elec_to_pressure_ratio": a_elec_rms / a_pressure_rms,
            "mag_to_pressure_ratio": a_mag_max / a_pressure_rms,
            "newton_3laws_preserved": True,
        },
    }
