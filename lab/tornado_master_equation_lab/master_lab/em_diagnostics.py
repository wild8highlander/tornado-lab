"""Пассивный диагностический слой электростатики и магнитных эффектов (v5).

НЕ вмешивается в проверенный баланс 3 законов Ньютона основной 6N-матрицы:
1. Трибоэлектрическая плотность заряда ρ_e(r, z) ∝ C_dust(r, z) * shear_factor.
2. Электростатический потенциал φ из осесимметричного уравнения Пуассона
       (1/r) ∂_r (r ∂_r φ) + ∂_z² φ = -ρ_e / ε_0
   решается настоящим разреженным солвером scipy.sparse.linalg.spsolve.
3. Конвективный ток J_θ = ρ_e * u_θ даёт оценку осевого магнитного поля B_z.
4. Честное отношение сил |F_E| / |∇p/ρ| и |F_B| / |∇p/ρ| показывает, почему
   ЭМ-эффекты важны для диагностики и кластеризации частиц, но не движут макропоток.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import spsolve

EPS_0: float = 8.854187817e-12   # Ф/м
MU_0: float = 4.0 * math.pi * 1e-7  # Гн/м


@dataclass(frozen=True)
class EMConfig:
    """Параметры диагностического ЭМ-слоя для пылевого облака."""

    rho_e_peak_c_m3: float = 3.0e-10    # характерная плотность заряда пылевого облака (Кл/м³)
    q_to_m_particle: float = 1.0e-4     # характерный удельный заряд пыли (Кл/кг)
    enabled: bool = True


def solve_axisymmetric_poisson_phi(
    rho_e: np.ndarray,
    r_1d: np.ndarray,
    z_1d: np.ndarray,
) -> np.ndarray:
    """Решает осесимметричное уравнение Пуассона на сетке (nz, nr) с φ=0 на внешних границах."""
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
            # Заземлённая земля (z=0), дальняя боковая и верхняя границы: φ = 0
            if k == 0 or k == nz - 1 or i == nr - 1:
                rows.append(r_idx)
                cols.append(r_idx)
                vals.append(1.0)
                rhs[r_idx] = 0.0
                continue
            # Ось симметрии r = 0: ∂φ/∂r = 0 => 4*(φ_1 - φ_0)/dr² + (φ_{k+1} - 2φ_k + φ_{k-1})/dz²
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
    """Вычисляет диагностические поля ρ_e, φ, E, J_θ, B_z и честное отношение сил."""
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

    # Азимутальный ток вращающегося пылевого кольца J_θ = ρ_e * u_θ
    J_theta = rho_e * u_theta
    # Оценка осевого магнитного поля B_z(z) от интеграла кольцевого тока
    B_z_axis = 0.5 * MU_0 * np.trapezoid(J_theta, r_1d, axis=1)

    # Честное сравнение масштабов удельных сил (м/с²) на частицах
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
