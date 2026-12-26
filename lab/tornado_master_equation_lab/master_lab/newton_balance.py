"""Verification of all three Newton laws on the 3D lattice matrix operator.

Implements:
1. 1st law (inertia): ||A_int · 1_alpha||_inf = 0 along the axes alpha ∈ {x, y, z}
   in a uniform free flow without external forces or gradients.
2. 2nd law (F = m a): explicit decomposition of the axis loads (x, y, z)
   into physical contributions (advection/hyperbolas, pressure, viscosity, Coriolis, needles/dust).
3. 3rd law (action = reaction): the conjugate 6N block matrix in the momentum variables
   "air <-> particles/needles":
       M_6N = [[A_air - K,     +K    ],
               [   +K,      A_deb - K]]
   where the internal exchange K has strictly zero column sums, 1^T K_pair = 0,
   that is, the total momentum of the "air + particles" system is strictly conserved.
"""

from __future__ import annotations

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import eigs

from .config import ControlVector
from .lattice_operator_3d import build_lattice_operator_3d, _idx


def build_coupling_pair_matrix_6n(
    k_x: np.ndarray | float,
    k_y: np.ndarray | float,
    k_z: np.ndarray | float,
    n_nodes: int,
) -> sparse.csr_matrix:
    """Builds the strictly conservative internal exchange block K_pair ∈ R^{6N×6N}.

    Block structure for each axis alpha ∈ {x, y, z}:
        [ -k_a  +k_a ]
        [ +k_a  -k_a ]
    Guarantees the exact Newton third law: 1^T · K_pair = 0.
    """
    ks = []
    for k_val in (k_x, k_y, k_z):
        if np.ndim(k_val) == 0:
            ks.append(np.full(n_nodes, float(k_val), dtype=float))
        else:
            ks.append(np.asarray(k_val, dtype=float).ravel())
    diag_k = np.concatenate(ks)  # length 3N
    K = sparse.diags(diag_k, offsets=0, format="csr")
    return sparse.bmat([[-K, K], [K, -K]], format="csr")


def build_coupled_air_debris_matrix_6n(
    state_3d: dict,
    cfg: ControlVector,
    nu_air: float = 18.0,
    nu_debris: float = 6.0,
    k_xy_base: float = 0.04,
    k_z_base: float = 0.08,
) -> dict:
    """Assembles the full conjugate 6N×6N "air + particles/needles" matrix."""
    ux0 = state_3d["ux_total"]
    uy0 = state_3d["uy_total"]
    uz0 = state_3d["uz_total"]
    xs, ys, zs = state_3d["xs"], state_3d["ys"], state_3d["zs"]
    nx, ny, nz = ux0.shape
    n_nodes = nx * ny * nz

    # Base transport operators of the phases (without a one-way sink -- it is replaced by the pairwise exchange K_pair)
    A_air = build_lattice_operator_3d(
        ux0, uy0, uz0, xs, ys, zs,
        nu_eff=nu_air, coriolis_f=cfg.coriolis_f, needle_damping_s1=0.0,
    )
    A_debris = build_lattice_operator_3d(
        0.85 * ux0, 0.85 * uy0, 0.75 * uz0, xs, ys, zs,
        nu_eff=nu_debris, coriolis_f=0.0, needle_damping_s1=0.0,
    )

    surv = state_3d["survival_3d"]
    k_x = k_xy_base * surv
    k_y = k_xy_base * surv
    k_z = k_z_base * surv

    K_pair = build_coupling_pair_matrix_6n(k_x, k_y, k_z, n_nodes)
    A_block = sparse.block_diag([A_air, A_debris], format="csr")
    M_6n = (A_block + K_pair).tocsr()

    return {
        "M_6n": M_6n,
        "K_pair": K_pair,
        "A_air": A_air,
        "A_debris": A_debris,
        "n_nodes": n_nodes,
        "dim": 6 * n_nodes,
    }


def audit_newton_first_law(nx: int = 6, ny: int = 6, nz: int = 5) -> dict:
    """Newton first law: a uniform flow without external forces gives zero acceleration."""
    xs = np.linspace(0.0, 100.0, nx)
    ys = np.linspace(0.0, 100.0, ny)
    zs = np.linspace(0.0, 100.0, nz)

    # Constant uniform flow (grad u0 = 0), zero external forces and viscosity
    ux0 = np.full((nx, ny, nz), 10.0)
    uy0 = np.full((nx, ny, nz), -5.0)
    uz0 = np.full((nx, ny, nz), 2.0)

    A_free = build_lattice_operator_3d(
        ux0, uy0, uz0, xs, ys, zs,
        nu_eff=0.0, coriolis_f=0.0, needle_damping_s1=0.0,
    )

    # Mask of the interior nodes (the Dirichlet boundary is excluded)
    interior_mask = np.zeros(3 * nx * ny * nz, dtype=bool)
    for i in range(1, nx - 1):
        for j in range(1, ny - 1):
            for k in range(1, nz - 1):
                for c in range(3):
                    interior_mask[_idx(i, j, k, c, nx, ny, nz)] = True

    residuals = {}
    for comp, label in [(0, "x"), (1, "y"), (2, "z")]:
        vec = np.zeros(3 * nx * ny * nz, dtype=float)
        for i in range(nx):
            for j in range(ny):
                for k in range(nz):
                    vec[_idx(i, j, k, comp, nx, ny, nz)] = 1.0
        out = A_free.dot(vec)
        residuals[label] = float(np.max(np.abs(out[interior_mask])))

    return {
        "axis_linf_residual": residuals,
        "max_residual": max(residuals.values()),
        "passed": max(residuals.values()) < 1e-12,
    }


def audit_newton_second_law_axis_loads(state_3d: dict, cfg: ControlVector, nu_eff: float = 18.0) -> dict:
    """Newton second law: decomposition of the RMS loads (accelerations, m/s^2) over the x, y, z axes."""
    ux = state_3d["ux_total"]
    uy = state_3d["uy_total"]
    uz = state_3d["uz_total"]
    xs, ys, zs = state_3d["xs"], state_3d["ys"], state_3d["zs"]
    dx, dy, dz = float(xs[1] - xs[0]), float(ys[1] - ys[0]), float(zs[1] - zs[0])

    def rms(arr: np.ndarray) -> float:
        return float(np.sqrt(np.mean(arr**2)))

    # 1. Advection + hyperbola shear: -(u · ∇) u
    dux_dx, dux_dy, dux_dz = np.gradient(ux, dx, dy, dz)
    duy_dx, duy_dy, duy_dz = np.gradient(uy, dx, dy, dz)
    duz_dx, duz_dy, duz_dz = np.gradient(uz, dx, dy, dz)
    adv_x = -(ux * dux_dx + uy * dux_dy + uz * dux_dz)
    adv_y = -(ux * duy_dx + uy * duy_dy + uz * duy_dz)
    adv_z = -(ux * duz_dx + uy * duz_dy + uz * duz_dz)

    # 2. Pressure gradient: -(1/rho) grad(Delta_p)
    dp = state_3d["cone"]["delta_p"]
    dp_dx, dp_dy, dp_dz = np.gradient(dp, dx, dy, dz)
    p_x, p_y, p_z = -dp_dx / cfg.rho_s, -dp_dy / cfg.rho_s, -dp_dz / cfg.rho_s

    # 3. Viscous/turbulent diffusion: nu * Laplacian(u)
    def lap(f: np.ndarray) -> np.ndarray:
        return (
            np.gradient(np.gradient(f, dx, axis=0), dx, axis=0)
            + np.gradient(np.gradient(f, dy, axis=1), dy, axis=1)
            + np.gradient(np.gradient(f, dz, axis=2), dz, axis=2)
        )

    visc_x, visc_y, visc_z = nu_eff * lap(ux), nu_eff * lap(uy), nu_eff * lap(uz)

    # 4. Coriolis: -f z_hat × u = (+f uy, -f ux, 0)
    cor_x = cfg.coriolis_f * uy
    cor_y = -cfg.coriolis_f * ux
    cor_z = np.zeros_like(uz)

    # 5. Drag / lift of the needle particles (load on the air)
    damp = state_3d["needle_damp_3d"]
    nd_x, nd_y, nd_z = -damp * ux, -damp * uy, -damp * uz

    def axis_dict(ax_adv, ax_p, ax_v, ax_c, ax_n):
        return {
            "advection_and_hyperbola": rms(ax_adv),
            "pressure_gradient": rms(ax_p),
            "viscous_diffusion": rms(ax_v),
            "coriolis": rms(ax_c),
            "needles_drag": rms(ax_n),
            "total_rms": rms(ax_adv + ax_p + ax_v + ax_c + ax_n),
        }

    return {
        "x": axis_dict(adv_x, p_x, visc_x, cor_x, nd_x),
        "y": axis_dict(adv_y, p_y, visc_y, cor_y, nd_y),
        "z": axis_dict(adv_z, p_z, visc_z, cor_z, nd_z),
    }


def audit_newton_third_law(K_pair: sparse.csr_matrix, n_nodes: int) -> dict:
    """Newton third law: checks the exact internal-force balance action = reaction."""
    ones = np.ones(K_pair.shape[0], dtype=float)
    # Column sums of K_pair: 1^T · K_pair
    col_sums = np.asarray(ones @ K_pair).ravel()
    max_col_sum = float(np.max(np.abs(col_sums)))

    # Direct test on a random momentum vector (delta_p_air, delta_p_debris)
    rng = np.random.default_rng(123)
    p = rng.normal(0.0, 10.0, size=K_pair.shape[0])
    f_all = K_pair.dot(p)
    half = 3 * n_nodes
    f_air = f_all[:half]
    f_debris = f_all[half:]

    axis_imbalance = {}
    for comp, label in [(0, "x"), (1, "y"), (2, "z")]:
        sl = slice(comp * n_nodes, (comp + 1) * n_nodes)
        axis_imbalance[label] = float(np.max(np.abs(f_air[sl] + f_debris[sl])))

    return {
        "max_column_sum_residual": max_col_sum,
        "axis_action_reaction_residual": axis_imbalance,
        "max_pair_residual": max(axis_imbalance.values()),
        "passed": max_col_sum < 1e-13 and max(axis_imbalance.values()) < 1e-13,
    }


def compute_coupled_spectrum(M_6n: sparse.csr_matrix, k_eigs: int = 8) -> dict:
    """Leading eigenvalues of the conjugate 6N matrix."""
    vals, vecs = eigs(M_6n, k=k_eigs, which="LR", tol=1e-6, maxiter=2500)
    order = np.argsort(np.real(vals))[::-1]
    vals, vecs = vals[order], vecs[:, order]
    v0, lam0 = vecs[:, 0], vals[0]
    res = float(np.linalg.norm(M_6n.dot(v0) - lam0 * v0) / (np.linalg.norm(v0) + 1e-12))
    return {
        "matrix_shape": [int(M_6n.shape[0]), int(M_6n.shape[1])],
        "nonzeros": int(M_6n.nnz),
        "leading_abscissa_s1": float(np.real(lam0)),
        "leading_eig_residual": res,
        "eigenvalues_real": [float(np.real(x)) for x in vals],
        "eigenvalues_imag": [float(np.imag(x)) for x in vals],
    }
