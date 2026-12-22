"""Stage-7 numerics tests: the sparse matrix operator layer.

Covers the np.gradient parity of the cell-centred gradient matrices, the
exact adjointness of the face gradient/divergence pair, the Kronecker
Laplacian composition and conservation columns, the direct Poisson inversion
(discrete-consistent and analytic right-hand sides, exact Neumann eigenmode),
the curl-of-gradient identity, the divergence-free streamfunction
reconstruction, and the Kronecker cache alias guard.
"""
import sys
from pathlib import Path

import numpy as np
import pytest

_LAB = Path(__file__).resolve().parents[2]
_REPO = _LAB.parent
for _path in (str(_LAB), str(_LAB / "unified")):
    if _path not in sys.path:
        sys.path.insert(0, _path)

import scipy.linalg as sla

from stage2.operators import MatrixOperators, _cell_gradient_1d, _face_gradient_1d  # noqa: E402


def small_ops(nx=8, ny=7, nz=9, lx=800.0, ly=700.0, lz=900.0):
    return MatrixOperators(nx=nx, ny=ny, nz=nz, lx_m=lx, ly_m=ly, lz_m=lz)


def rng_field(ops, seed=3):
    return np.random.default_rng(seed).standard_normal(ops.shape3)


def test_cell_gradient_matches_numpy_exactly():
    ops = small_ops()
    phi = rng_field(ops)
    for ax, d in enumerate([ops.dx, ops.dy, ops.dz]):
        ref = np.gradient(phi, d, axis=ax, edge_order=2)
        assert np.max(np.abs(ref - ops.gradient_cell(phi)[ax])) < 1e-10


def test_cell_gradient_1d_matrix_matches_numpy():
    n, h = 12, 3.5
    f = np.random.default_rng(7).standard_normal(n)
    g = _cell_gradient_1d(n, h)
    assert np.max(np.abs(g @ f - np.gradient(f, h, edge_order=2))) < 1e-12


def test_face_divergence_is_exact_negative_adjoint_of_gradient():
    ops = small_ops()
    phi = rng_field(ops, seed=11)
    gx, gy, gz = ops.gradient_faces(phi)
    lhs = float(np.sum(phi * ops.divergence_faces(gx, gy, gz)))
    rhs = -float(np.sum(gx * gx) + np.sum(gy * gy) + np.sum(gz * gz))
    assert abs(lhs - rhs) < 1e-10 * max(1.0, abs(rhs))


def test_laplacian_composition_and_conservation_columns():
    ops = small_ops()
    phi = rng_field(ops, seed=5)
    composed = ops.divergence_faces(*ops.gradient_faces(phi))
    assert np.max(np.abs(composed - ops.apply_laplacian(phi))) < 1e-10
    col_sums = np.asarray(ops.laplacian().sum(axis=0)).ravel()
    assert np.max(np.abs(col_sums)) < 1e-12


def test_laplacian_of_constant_is_zero():
    ops = small_ops(nx=5, ny=5, nz=5)
    const = np.full(ops.shape3, 3.7)
    assert np.max(np.abs(ops.apply_laplacian(const))) < 1e-12


def test_poisson_recovers_field_from_discrete_laplacian():
    ops = small_ops(nx=10, ny=9, nz=8)
    phi = rng_field(ops, seed=2)
    rhs = ops.apply_laplacian(phi)
    sol = ops.poisson(rhs)
    diff = sol - phi
    diff -= diff.mean()
    assert np.max(np.abs(diff)) < 1e-8


def test_poisson_manufactured_neumann_solution_exact_eigenmode():
    # cos(pi (x + lx/2) / lx) cos(pi (y + ly/2) / ly) is an exact discrete
    # eigenmode of the closed-box Neumann operator (verified to round-off),
    # so the gauged Poisson inversion recovers it to machine precision.
    ops = small_ops(nx=16, ny=16, nz=4, lx=1600.0, ly=1600.0, lz=400.0)
    x = (np.arange(ops.nx) + 0.5) * ops.dx
    y = (np.arange(ops.ny) + 0.5) * ops.dy
    phi = np.cos(np.pi * x[:, None, None] / ops.lx) \
        * np.cos(np.pi * y[None, :, None] / ops.ly) * np.ones((1, 1, ops.nz))
    lam = (4 * np.sin(np.pi / (2 * ops.nx)) ** 2 / ops.dx ** 2
           + 4 * np.sin(np.pi / (2 * ops.ny)) ** 2 / ops.dy ** 2)
    assert np.max(np.abs(ops.apply_laplacian(phi) + lam * phi)) < 1e-12
    sol = ops.poisson(ops.apply_laplacian(phi))
    diff = sol - phi
    diff -= diff.mean()
    assert np.max(np.abs(diff)) / np.max(np.abs(phi)) < 1e-10


def test_poisson_analytic_rhs_second_order_dispersion():
    # With an analytic (not discrete-consistent) rhs the error is the O(h^2)
    # dispersion of the second-order stencil: ~0.3% at h = 100 m.
    ops = small_ops(nx=16, ny=16, nz=4, lx=1600.0, ly=1600.0, lz=400.0)
    x = (np.arange(ops.nx) + 0.5) * ops.dx
    y = (np.arange(ops.ny) + 0.5) * ops.dy
    phi = np.cos(np.pi * x[:, None, None] / ops.lx) \
        * np.cos(np.pi * y[None, :, None] / ops.ly) * np.ones((1, 1, ops.nz))
    anom = phi - phi.mean()          # zero-mean -> consistent with the gauge
    k2 = (np.pi / ops.lx) ** 2 + (np.pi / ops.ly) ** 2
    sol = ops.poisson(-k2 * anom)
    diff = sol - anom
    diff -= diff.mean()
    assert np.max(np.abs(diff)) / np.max(np.abs(anom)) < 1e-2


def test_curl_of_gradient_is_zero():
    ops = small_ops()
    phi = rng_field(ops, seed=8)
    cx, cy, cz = ops.curl_cell(*ops.gradient_cell(phi))
    assert np.max(np.abs(cx)) + np.max(np.abs(cy)) + np.max(np.abs(cz)) < 1e-10


def test_streamfunction_reconstruction_is_divergence_free():
    ops = small_ops()
    u = rng_field(ops, seed=9)
    v = rng_field(ops, seed=10)
    w = rng_field(ops, seed=11)
    wz = ops.curl_cell(u, v, w)[2]
    psi, u_rec, v_rec = ops.horizontal_streamfunction(wz)
    div = ops.divergence_cell(u_rec, v_rec, np.zeros_like(u_rec))
    assert np.max(np.abs(div)) < 1e-10


def test_kron_cache_cannot_alias_between_kinds():
    ops = small_ops(nx=6, ny=6, nz=6)
    phi = rng_field(ops, seed=13)
    gx, gy, gz = ops.gradient_faces(phi)      # face kind
    _ = ops.divergence_faces(gx, gy, gz)
    lap1 = ops.apply_laplacian(phi).copy()    # lap kind (fresh blocks)
    lap2 = ops.apply_laplacian(phi).copy()
    assert np.array_equal(lap1, lap2)
