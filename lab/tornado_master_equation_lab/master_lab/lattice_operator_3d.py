"""Решёточный матричный оператор 3D (разреженная матрица Якобиана A ∈ ℝ^{3N×3N}).

Действует на вектор возмущения скорости δu = (δu_x, δu_y, δu_z) на 3D-решётке:
    d(δu)/dt = A · δu
где A собирается из реальных конечных разностей на 3D-сетке:
  - адвективный перенос -(u_0 · ∇) δu
  - градиентный стрейчинг/наклон -(δu · ∇) u_0 (включая гиперболический сдвиг!)
  - вязкая/турбулентная диффузия ν_eff Δ δu
  - сила Кориолиса -f ẑ × δu
  - стабилизация/размывание игл: -γ_needle * S_needle(z) * δu (поперечное удержание)

Для вычисления ведущего собственного значения (абсциссы спектра σ_max)
используется настоящий разреженный солвер scipy.sparse.linalg.eigs.
"""

from __future__ import annotations

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import eigs


def _idx(i: int, j: int, k: int, comp: int, nx: int, ny: int, nz: int) -> int:
    node = (i * ny + j) * nz + k
    return comp * (nx * ny * nz) + node


def build_lattice_operator_3d(
    ux0: np.ndarray,
    uy0: np.ndarray,
    uz0: np.ndarray,
    xs: np.ndarray,
    ys: np.ndarray,
    zs: np.ndarray,
    nu_eff: float = 0.08,
    coriolis_f: float = 8.43e-5,
    needle_damping_s1: np.ndarray | float = 0.002,
) -> sparse.csr_matrix:
    """Собирает разреженную матрицу A ∈ ℝ^{3N×3N} линеаризованного 3D-оператора."""
    nx, ny, nz = ux0.shape
    n_nodes = nx * ny * nz
    dim = 3 * n_nodes

    dx = float(xs[1] - xs[0])
    dy = float(ys[1] - ys[0])
    dz = float(zs[1] - zs[0])

    # Градиенты базового поля (ux0, uy0, uz0) для члена -(δu · ∇)u0
    dux_dx, dux_dy, dux_dz = np.gradient(ux0, dx, dy, dz)
    duy_dx, duy_dy, duy_dz = np.gradient(uy0, dx, dy, dz)
    duz_dx, duz_dy, duz_dz = np.gradient(uz0, dx, dy, dz)
    grad_u0 = [
        [dux_dx, dux_dy, dux_dz],
        [duy_dx, duy_dy, duy_dz],
        [duz_dx, duz_dy, duz_dz],
    ]

    if np.ndim(needle_damping_s1) == 0:
        damp_arr = np.full_like(ux0, float(needle_damping_s1))
    else:
        damp_arr = np.asarray(needle_damping_s1, dtype=float)

    rows: list[int] = []
    cols: list[int] = []
    vals: list[float] = []

    def add(r: int, c: int, v: float) -> None:
        if v != 0.0:
            rows.append(r)
            cols.append(c)
            vals.append(v)

    inv_2dx = 0.5 / dx
    inv_2dy = 0.5 / dy
    inv_2dz = 0.5 / dz
    inv_dx2 = nu_eff / (dx * dx)
    inv_dy2 = nu_eff / (dy * dy)
    inv_dz2 = nu_eff / (dz * dz)

    for i in range(nx):
        for j in range(ny):
            for k in range(nz):
                is_bnd = (i == 0 or i == nx - 1 or j == 0 or j == ny - 1 or k == 0 or k == nz - 1)
                if is_bnd:
                    # Простое затухающее граничное условие Дирихле (без искусственного роста)
                    for comp in range(3):
                        r = _idx(i, j, k, comp, nx, ny, nz)
                        add(r, r, -0.5)
                    continue

                u_x = float(ux0[i, j, k])
                u_y = float(uy0[i, j, k])
                u_z = float(uz0[i, j, k])
                g_d = float(damp_arr[i, j, k])

                for comp in range(3):
                    r = _idx(i, j, k, comp, nx, ny, nz)

                    # Диффузия ν Δ δu - γ_needle δu
                    add(r, r, -2.0 * (inv_dx2 + inv_dy2 + inv_dz2) - g_d)
                    add(r, _idx(i + 1, j, k, comp, nx, ny, nz), inv_dx2 - u_x * inv_2dx)
                    add(r, _idx(i - 1, j, k, comp, nx, ny, nz), inv_dx2 + u_x * inv_2dx)
                    add(r, _idx(i, j + 1, k, comp, nx, ny, nz), inv_dy2 - u_y * inv_2dy)
                    add(r, _idx(i, j - 1, k, comp, nx, ny, nz), inv_dy2 + u_y * inv_2dy)
                    add(r, _idx(i, j, k + 1, comp, nx, ny, nz), inv_dz2 - u_z * inv_2dz)
                    add(r, _idx(i, j, k - 1, comp, nx, ny, nz), inv_dz2 + u_z * inv_2dz)

                    # Член стрейчинга/наклона -(δu · ∇) u0
                    for m in range(3):
                        cm = _idx(i, j, k, m, nx, ny, nz)
                        add(r, cm, -float(grad_u0[comp][m][i, j, k]))

                # Сила Кориолиса: d(δu_x)/dt += f δu_y, d(δu_y)/dt -= f δu_x
                rx = _idx(i, j, k, 0, nx, ny, nz)
                ry = _idx(i, j, k, 1, nx, ny, nz)
                add(rx, ry, coriolis_f)
                add(ry, rx, -coriolis_f)

    return sparse.csr_matrix((vals, (rows, cols)), shape=(dim, dim), dtype=float)


def compute_lattice_spectrum(
    A: sparse.csr_matrix,
    k_eigs: int = 8,
) -> dict:
    """Вычисляет ведущие собственные значения и абсциссу спектра σ_max = max Re(λ)."""
    n = A.shape[0]
    k = min(k_eigs, max(n - 2, 1))
    vals, vecs = eigs(A, k=k, which="LR", tol=1e-6, maxiter=2000)

    order = np.argsort(np.real(vals))[::-1]
    vals = vals[order]
    vecs = vecs[:, order]

    # Невязка ведущего собственного вектора ||A v - λ v|| / ||v||
    v0 = vecs[:, 0]
    lam0 = vals[0]
    eig_res = float(np.linalg.norm(A.dot(v0) - lam0 * v0) / (np.linalg.norm(v0) + 1e-12))

    return {
        "matrix_shape": [int(A.shape[0]), int(A.shape[1])],
        "nonzeros": int(A.nnz),
        "density": float(A.nnz / (A.shape[0] * A.shape[1])),
        "leading_abscissa_s1": float(np.real(lam0)),
        "leading_imag_s1": float(np.imag(lam0)),
        "leading_eig_residual": eig_res,
        "eigenvalues_real": [float(np.real(x)) for x in vals],
        "eigenvalues_imag": [float(np.imag(x)) for x in vals],
    }
