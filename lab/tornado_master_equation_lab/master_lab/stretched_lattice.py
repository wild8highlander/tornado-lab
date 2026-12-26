"""Non-uniform grid refined toward the ground z -> 0 and an exact 3-point operator.

Resolves the thin near-ground layer (z_trans_m = 20 m) without an explosive
growth of the node count and with the exact preservation of Newton's first law
(tests on f(z)=1, z, z^2).
"""

from __future__ import annotations

import numpy as np
from scipy import sparse
from .config import ControlVector
from .lattice_operator_3d import _idx


def build_stretched_z_grid(z_top_m: float, nz: int, stretch_power: float = 2.6) -> np.ndarray:
    """Builds a monotone grid z ∈ [0, z_top_m], refined toward the surface z = 0."""
    xi = np.linspace(0.0, 1.0, nz)
    return z_top_m * (xi ** stretch_power)


def z_nonuniform_weights(h_minus: float, h_plus: float) -> tuple[tuple[float, float, float], tuple[float, float, float]]:
    """Exact 3-point weights for d_z and d_zz on a non-uniform grid.

    Returns ((d1_m, d1_0, d1_p), (d2_m, d2_0, d2_p)).
    """
    denom = h_minus + h_plus
    d1_m = -h_plus / (h_minus * denom)
    d1_0 = (h_plus - h_minus) / (h_minus * h_plus)
    d1_p = h_minus / (h_plus * denom)

    d2_m = 2.0 / (h_minus * denom)
    d2_0 = -2.0 / (h_minus * h_plus)
    d2_p = 2.0 / (h_plus * denom)
    return (d1_m, d1_0, d1_p), (d2_m, d2_0, d2_p)


def build_lattice_operator_3d_nonuniform(
    ux0: np.ndarray,
    uy0: np.ndarray,
    uz0: np.ndarray,
    xs: np.ndarray,
    ys: np.ndarray,
    zs: np.ndarray,
    nu_eff: float = 18.0,
    coriolis_f: float = 8.43e-5,
    needle_damping_s1: np.ndarray | float = 0.0,
) -> sparse.csr_matrix:
    """Sparse 3D matrix A ∈ R^{3N×3N} with exact non-uniform differences along z."""
    nx, ny, nz = ux0.shape
    dim = 3 * nx * ny * nz
    dx = float(xs[1] - xs[0])
    dy = float(ys[1] - ys[0])

    dux_dx, dux_dy, dux_dz = np.gradient(ux0, xs, ys, zs)
    duy_dx, duy_dy, duy_dz = np.gradient(uy0, xs, ys, zs)
    duz_dx, duz_dy, duz_dz = np.gradient(uz0, xs, ys, zs)
    grad_u0 = [
        [dux_dx, dux_dy, dux_dz],
        [duy_dx, duy_dy, duy_dz],
        [duz_dx, duz_dy, duz_dz],
    ]

    damp_arr = np.full_like(ux0, float(needle_damping_s1)) if np.ndim(needle_damping_s1) == 0 else np.asarray(needle_damping_s1, dtype=float)

    rows, cols, vals = [], [], []

    def add(r: int, c: int, v: float) -> None:
        if v != 0.0:
            rows.append(r)
            cols.append(c)
            vals.append(v)

    inv_2dx = 0.5 / dx
    inv_2dy = 0.5 / dy
    inv_dx2 = nu_eff / (dx * dx)
    inv_dy2 = nu_eff / (dy * dy)

    # Precompute the exact z-weights for every interior layer k
    z_weights = {}
    for k in range(1, nz - 1):
        hm = float(zs[k] - zs[k - 1])
        hp = float(zs[k + 1] - zs[k])
        z_weights[k] = z_nonuniform_weights(hm, hp)

    for i in range(nx):
        for j in range(ny):
            for k in range(nz):
                is_bnd = (i == 0 or i == nx - 1 or j == 0 or j == ny - 1 or k == 0 or k == nz - 1)
                if is_bnd:
                    for comp in range(3):
                        r = _idx(i, j, k, comp, nx, ny, nz)
                        add(r, r, -0.5)
                    continue

                u_x, u_y, u_z = float(ux0[i, j, k]), float(uy0[i, j, k]), float(uz0[i, j, k])
                g_d = float(damp_arr[i, j, k])
                (d1_m, d1_0, d1_p), (d2_m, d2_0, d2_p) = z_weights[k]

                for comp in range(3):
                    r = _idx(i, j, k, comp, nx, ny, nz)

                    diag = -2.0 * (inv_dx2 + inv_dy2) + nu_eff * d2_0 - u_z * d1_0 - g_d
                    add(r, r, diag)
                    add(r, _idx(i + 1, j, k, comp, nx, ny, nz), inv_dx2 - u_x * inv_2dx)
                    add(r, _idx(i - 1, j, k, comp, nx, ny, nz), inv_dx2 + u_x * inv_2dx)
                    add(r, _idx(i, j + 1, k, comp, nx, ny, nz), inv_dy2 - u_y * inv_2dy)
                    add(r, _idx(i, j - 1, k, comp, nx, ny, nz), inv_dy2 + u_y * inv_2dy)
                    add(r, _idx(i, j, k - 1, comp, nx, ny, nz), nu_eff * d2_m - u_z * d1_m)
                    add(r, _idx(i, j, k + 1, comp, nx, ny, nz), nu_eff * d2_p - u_z * d1_p)

                    for m in range(3):
                        add(r, _idx(i, j, k, m, nx, ny, nz), -float(grad_u0[comp][m][i, j, k]))

                rx = _idx(i, j, k, 0, nx, ny, nz)
                ry = _idx(i, j, k, 1, nx, ny, nz)
                add(rx, ry, coriolis_f)
                add(ry, rx, -coriolis_f)

    return sparse.csr_matrix((vals, (rows, cols)), shape=(dim, dim), dtype=float)


def build_coupled_6n_nonuniform(
    ux0: np.ndarray,
    uy0: np.ndarray,
    uz0: np.ndarray,
    survival_3d: np.ndarray,
    xs: np.ndarray,
    ys: np.ndarray,
    zs: np.ndarray,
    cfg: ControlVector,
    nu_air: float = 18.0,
    nu_debris: float = 6.0,
    k_xy_base: float = 0.04,
    k_z_base: float = 0.08,
) -> dict:
    """Conjugate 6N×6N "air <-> particles" matrix on the non-uniform z grid."""
    from .newton_balance import build_coupling_pair_matrix_6n

    n_nodes = ux0.size
    A_air = build_lattice_operator_3d_nonuniform(
        ux0, uy0, uz0, xs, ys, zs, nu_eff=nu_air, coriolis_f=cfg.coriolis_f, needle_damping_s1=0.0
    )
    A_debris = build_lattice_operator_3d_nonuniform(
        0.85 * ux0, 0.85 * uy0, 0.75 * uz0, xs, ys, zs, nu_eff=nu_debris, coriolis_f=0.0, needle_damping_s1=0.0
    )
    K_pair = build_coupling_pair_matrix_6n(k_xy_base * survival_3d, k_xy_base * survival_3d, k_z_base * survival_3d, n_nodes)
    M_6n = (sparse.block_diag([A_air, A_debris], format="csr") + K_pair).tocsr()
    return {"M_6n": M_6n, "K_pair": K_pair, "n_nodes": n_nodes}
