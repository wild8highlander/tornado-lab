"""Sparse matrix operator layer for the SI finite-volume branch.

Motivation.  The observation-coupling layer added the physics (observed moisture, storm-relative
moving frame, radar forward operator) before the numerics that make it
*computable*: every derived quantity so far was hand-coded with
``np.gradient`` slices and there was no way to invert an elliptic problem on
the model grid.  This module assembles the repository's own discrete
operators into matrices, so the matrix layer and the hand-coded diagnostics
describe the *same* discrete world.  No numerical method is imported: every
matrix entry is one of the difference coefficients the repository already
uses.

Contents
--------
1. **Conservative face-gradient / divergence pair.**  For each axis a sparse
   ``(n+1) x n`` matrix ``G`` maps cell-centred values to face-normal
   differences (closed boundary rows = zero normal flux, matching the
   impermeable bottom wall and the closed-box diagnostic idealisation).  The
   true finite-volume divergence of a face flux is exactly ``-G^T`` (the
   identity ``sum(phi * div(G phi)) = -sum |G phi|^2`` is exact and tested),
   and the conservative update form ``d phi/dt = -div f`` is exactly
   ``G^T f`` with zero column sums (exact discrete conservation).  The pair
   is adjoint up to that sign, so every elliptic inverse built from it is
   symmetric.  The entries are the ``1/h`` face differences of
   ``atmospheric_fv.rhs``.

2. **Kronecker-assembled Laplacian.**  ``laplacian()`` is the composition
   ``div . grad = -sum_axis G^T G`` (negative semidefinite; constants span
   its nullspace), assembled Kronecker-wise.  Its negation ``sum_axis G^T G``
   is symmetric positive semidefinite and is the operator actually inverted
   by the elliptic solver.

3. **Poisson inversion.**  ``poisson(rhs)`` solves ``lap^2 phi = rhs`` with
   the constant mode gauged away (mean of rhs removed, one node pinned on the
   SPD operator ``-lap^2``, result re-centred).  This is the discrete
   equation defined by (1)-(2) solved directly; no iterative scheme is used.

4. **Cell-centred gradient matrices** identical to
   ``np.gradient(., edge_order=2)`` (tested against numpy on interior and
   boundary rows), used for diagnostics parity with the existing solver code;
   the discrete ``curl`` is assembled from them.  The boundary rows are the
   one-sided coefficients ``numpy`` itself uses.

5. **Horizontal streamfunction solver.**  Per-level 2-D Poisson inversion of
   the vertical vorticity gives ``psi`` with ``(u, v) = (d psi/dy, -d psi/dx)``;
   the reconstruction is divergence-free to round-off because the discrete
   mixed derivatives commute exactly.

All matrices are ``scipy.sparse`` CSR/CSC.  Everything is dimension-driven:
pass the same config dict the solvers use and the operators land on the same
grid.

Known scope limits (documented, not hidden): the face pair implements
zero-normal-flux boundaries on all six faces, so elliptic inversions here are
closed-box diagnostic idealisations (streamfunction, pressure reconstruction),
not open-boundary forcings; the Laplacian is second-order; the operator
splitting of the host solver is unchanged by this module.
"""
from __future__ import annotations

from typing import Any, Dict, Optional, Tuple

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla


def _face_gradient_1d(n: int, h: float) -> sp.csr_matrix:
    """(n+1) x n face-difference matrix; closed ends (zero normal flux).

    Row j (1 <= j <= n-1) maps to ``(u_j - u_{j-1}) / h`` at the face between
    cells j-1 and j.  Rows 0 and n are identically zero.
    """
    rows = np.arange(1, n)
    cols_lo = np.arange(0, n - 1)
    cols_hi = np.arange(1, n)
    data = np.full(n - 1, 1.0 / h)
    return sp.csr_matrix(
        (np.concatenate([data, -data]),
         (np.concatenate([rows, rows]), np.concatenate([cols_hi, cols_lo]))),
        shape=(n + 1, n),
    )


def _cell_gradient_1d(n: int, h: float) -> sp.csr_matrix:
    """n x n cell-centred derivative matrix == np.gradient(., h, edge_order=2)."""
    if n < 3:
        raise ValueError("cell gradient needs n >= 3 (np.gradient edge_order=2)")
    rows = [0, 0, 0, n - 1, n - 1, n - 1]
    cols = [0, 1, 2, n - 3, n - 2, n - 1]
    vals = np.concatenate([np.array([-1.5, 2.0, -0.5]) / h,
                           np.array([0.5, -2.0, 1.5]) / h])
    interior_rows = np.concatenate([np.arange(1, n - 1), np.arange(1, n - 1)])
    interior_cols = np.concatenate([np.arange(0, n - 2), np.arange(2, n)])
    interior_vals = np.concatenate([np.full(n - 2, -0.5 / h),
                                    np.full(n - 2, 0.5 / h)])
    return sp.csr_matrix(
        (np.concatenate([vals, interior_vals]),
         (np.concatenate([np.asarray(rows), interior_rows]),
          np.concatenate([np.asarray(cols), interior_cols]))),
        shape=(n, n),
    )


class MatrixOperators:
    """Sparse operator suite on the repository's cell-centred (nx, ny, nz) grid.

    Parameters mirror ``lab/atmospheric_fv.py`` config entries (``nx``, ``ny``,
    ``nz``, ``lx_m``, ``ly_m``, ``lz_m``); a full solver config dict is also
    accepted and the grid entries are picked out.
    """

    def __init__(self, config: Optional[Dict[str, Any]] = None, nx: int = 24,
                 ny: int = 24, nz: int = 24, lx_m: float = 6000.0,
                 ly_m: float = 6000.0, lz_m: float = 3000.0):
        c = dict(config or {})
        self.nx = int(c.get("nx", nx))
        self.ny = int(c.get("ny", ny))
        self.nz = int(c.get("nz", nz))
        self.lx = float(c.get("lx_m", lx_m))
        self.ly = float(c.get("ly_m", ly_m))
        self.lz = float(c.get("lz_m", lz_m))
        self.dx = self.lx / self.nx
        self.dy = self.ly / self.ny
        self.dz = self.lz / self.nz
        self.shape3 = (self.nx, self.ny, self.nz)
        self.ncells = self.nx * self.ny * self.nz
        self._gx = _face_gradient_1d(self.nx, self.dx)
        self._gy = _face_gradient_1d(self.ny, self.dy)
        self._gz = _face_gradient_1d(self.nz, self.dz)
        self._gx_cell = _cell_gradient_1d(self.nx, self.dx)
        self._gy_cell = _cell_gradient_1d(self.ny, self.dy)
        self._gz_cell = _cell_gradient_1d(self.nz, self.dz)
        self._lap: Optional[sp.csr_matrix] = None
        self._kron_cache: Dict[Tuple[str, int], sp.csr_matrix] = {}

    # ------------------------------------------------------------------ axes
    def grad_face_axis(self, axis: int) -> sp.csr_matrix:
        """Face gradient matrix for one axis (0=x, 1=y, 2=z)."""
        return {0: self._gx, 1: self._gy, 2: self._gz}[axis]

    def grad_cell_axis(self, axis: int) -> sp.csr_matrix:
        """Cell-centred derivative matrix (np.gradient edge_order=2 parity)."""
        return {0: self._gx_cell, 1: self._gy_cell, 2: self._gz_cell}[axis]

    def _kron_embed(self, key: Tuple[str, int]) -> sp.csr_matrix:
        """Embed a named 1-D block along its axis with C-order (nx, ny, nz) layout.

        ``key`` is ``(kind, axis)`` with kind one of "face", "faceT",
        "cell", "cellT", "lap" (the ``G^T G`` block).  Keys are semantic,
        never object identities, so the cache cannot alias.
        """
        if key in self._kron_cache:
            return self._kron_cache[key]
        kind, axis = key
        blocks = {
            "face": {0: self._gx, 1: self._gy, 2: self._gz},
            "faceT": {0: self._gx.T.tocsr(), 1: self._gy.T.tocsr(), 2: self._gz.T.tocsr()},
            "cell": {0: self._gx_cell, 1: self._gy_cell, 2: self._gz_cell},
            "cellT": {0: self._gx_cell.T.tocsr(), 1: self._gy_cell.T.tocsr(), 2: self._gz_cell.T.tocsr()},
            "lap": {0: (self._gx.T @ self._gx).tocsr(),
                    1: (self._gy.T @ self._gy).tocsr(),
                    2: (self._gz.T @ self._gz).tocsr()},
        }
        block = blocks[kind][axis]
        before = {0: 1, 1: self.nx, 2: self.nx * self.ny}[axis]
        after = {0: self.ny * self.nz, 1: self.nz, 2: 1}[axis]
        m = sp.kron(sp.identity(before, format="csr"),
                    sp.kron(block, sp.identity(after, format="csr")),
                    format="csr")
        self._kron_cache[key] = m
        return m

    # ------------------------------------------------------- conservative ops
    def divergence_faces(self, fx: np.ndarray, fy: np.ndarray, fz: np.ndarray) -> np.ndarray:
        """Face fluxes -> true cell divergence ``-sum_axis G_axis^T f_axis``.

        The conservative update form ``d phi/dt = -div f`` is ``+G^T f``
        (column sums zero, exact discrete conservation); this method returns
        the divergence itself so that ``lap^2 = div . grad`` composes with
        ``gradient_faces`` into the standard Neumann Laplacian.
        """
        out = -(self._kron_embed(("faceT", 0)) @ fx.ravel(order="C")
                + self._kron_embed(("faceT", 1)) @ fy.ravel(order="C")
                + self._kron_embed(("faceT", 2)) @ fz.ravel(order="C"))
        return out.reshape(self.shape3, order="C")

    def gradient_faces(self, phi: np.ndarray) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Cell-centred scalar -> face-normal gradients (closed boundary flux)."""
        p = phi.ravel(order="C")
        gx = (self._kron_embed(("face", 0)) @ p).reshape(
            (self.nx + 1, self.ny, self.nz), order="C")
        gy = (self._kron_embed(("face", 1)) @ p).reshape(
            (self.nx, self.ny + 1, self.nz), order="C")
        gz = (self._kron_embed(("face", 2)) @ p).reshape(
            (self.nx, self.ny, self.nz + 1), order="C")
        return gx, gy, gz

    def _neg_laplacian(self) -> sp.csr_matrix:
        """SPD operator ``-lap^2 = sum_axis G^T G`` (the inverted matrix)."""
        if self._lap is None:
            self._lap = (self._kron_embed(("lap", 0))
                         + self._kron_embed(("lap", 1))
                         + self._kron_embed(("lap", 2))).tocsr()
        return self._lap

    def laplacian(self) -> sp.csr_matrix:
        """Neumann Laplacian ``lap^2 = div . grad = -sum_axis G^T G``.

        Negative semidefinite; constants span the nullspace; composition
        ``divergence_faces(*gradient_faces(phi)) == lap^2 phi`` is exact.
        """
        return (-self._neg_laplacian()).tocsr()

    def apply_laplacian(self, field: np.ndarray) -> np.ndarray:
        """Laplacian of a (nx, ny, nz) field (uses the assembled matrix)."""
        p = field.ravel(order="C")
        out = self._neg_laplacian() @ p
        return (-out).reshape(self.shape3, order="C")

    # ------------------------------------------------------- cell-centred ops
    def gradient_cell(self, phi: np.ndarray) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Cell-centred derivatives == np.gradient(phi, d, axis, edge_order=2)."""
        p = phi.ravel(order="C")
        gx = (self._kron_embed(("cell", 0)) @ p).reshape(self.shape3, order="C")
        gy = (self._kron_embed(("cell", 1)) @ p).reshape(self.shape3, order="C")
        gz = (self._kron_embed(("cell", 2)) @ p).reshape(self.shape3, order="C")
        return gx, gy, gz

    def divergence_cell(self, u: np.ndarray, v: np.ndarray, w: np.ndarray) -> np.ndarray:
        """Cell-centred divergence of cell-centred velocity (diagnostics parity)."""
        out = (self._kron_embed(("cell", 0)) @ u.ravel(order="C")
               + self._kron_embed(("cell", 1)) @ v.ravel(order="C")
               + self._kron_embed(("cell", 2)) @ w.ravel(order="C"))
        return out.reshape(self.shape3, order="C")

    def curl_cell(self, u: np.ndarray, v: np.ndarray, w: np.ndarray) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Discrete curl from cell-centred derivatives (np.gradient parity).

        wx = dw/dy - dv/dz,  wy = du/dz - dw/dx,  wz = dv/dx - du/dy
        """
        gx_u, gy_u, gz_u = self.gradient_cell(u)
        gx_v, gy_v, gz_v = self.gradient_cell(v)
        gx_w, gy_w, gz_w = self.gradient_cell(w)
        wx = gy_w - gz_v
        wy = gz_u - gx_w
        wz = gx_v - gy_u
        return wx, wy, wz

    # ------------------------------------------------------------ elliptic
    def _pinned_solve(self, neg_lap: sp.csr_matrix, rhs: np.ndarray) -> np.ndarray:
        """Solve ``neg_lap phi = rhs`` (SPD, singular) with node 0 pinned.

        Valid for consistent rhs (mean zero on the constant nullspace): the
        dropped row equation is then satisfied automatically because the
        column sums of the operator vanish.
        """
        red = neg_lap[1:, 1:].tocsc()
        sol = np.zeros(neg_lap.shape[0])
        sol[1:] = spla.spsolve(red, rhs[1:])
        return sol

    def poisson(self, rhs: np.ndarray) -> np.ndarray:
        """Solve ``lap^2 phi = rhs`` with the constant mode gauged away.

        The mean of ``rhs`` is removed (gauge consistency: ``lap^2`` has a
        one-dimensional constant nullspace); one node is pinned on the SPD
        operator ``-lap^2`` and the result is re-centred to zero mean.  The
        sparse system is solved directly (LU), which is exact to round-off.
        """
        b = np.asarray(rhs, dtype=float).ravel(order="C").copy()
        b -= b.mean()
        neg_lap = self._neg_laplacian()
        sol = self._pinned_solve(neg_lap, -b)
        sol = sol.reshape(self.shape3, order="C")
        sol -= sol.mean()
        return sol

    # ------------------------------------------------------ streamfunction
    def horizontal_streamfunction(self, vorticity_z: np.ndarray) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Per-level 2-D Poisson solve ``lap^2 psi = omega_z`` and reconstruction.

        Returns ``(psi, u_rec, v_rec)`` with ``u_rec = d psi/dy``,
        ``v_rec = -d psi/dx``; the reconstruction is divergence-free to
        round-off because the discrete mixed derivatives commute.
        """
        lap2 = (sp.kron((self._gx.T @ self._gx).tocsr(),
                        sp.identity(self.ny, format="csr"))
                + sp.kron(sp.identity(self.nx, format="csr"),
                          (self._gy.T @ self._gy).tocsr())).tocsr()
        psi = np.zeros(self.shape3)
        for k in range(self.nz):
            b = vorticity_z[:, :, k].ravel(order="C").copy()
            b -= b.mean()
            psi[:, :, k] = self._pinned_solve(lap2, b).reshape(
                self.nx, self.ny, order="C")
        dpsi_x, dpsi_y, _ = self.gradient_cell(psi)
        u_rec = dpsi_y
        v_rec = -dpsi_x
        return psi, u_rec, v_rec
