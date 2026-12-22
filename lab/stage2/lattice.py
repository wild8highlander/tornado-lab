"""Stage 8: the lattice matrix of the repository's own discrete scheme.

This module invents, brick by brick, a matrix object that does not exist in
the literature because it is specific to this repository's lattice: the
cell-centred ``(nx, ny, nz)`` finite-volume grid of ``lab/atmospheric_fv.py``
with its shear-aware Rusanov flux, its split viscous/Fourier closures, its
well-balanced gravity, its optional Coriolis term and its upwind vapour
tracer.

The object has two layers.

**The lattice** (exact, linear).  Cells are the nodes; faces are the edges.
Each face carries a state pair ``(q_L, q_R)`` and a flux.  The lattice
records, for every face, which cell (or constant ambient state) is on each
side, and which faces are replaced by the repository's explicit wall flux.
This is the incidence structure of the discrete scheme.

**The bricks** (nonlinear, analytic).  For every face the flux is
differentiated exactly with respect to its two states:

- the one-dimensional Euler flux Jacobian ``dF/dq`` (derived here from the
  repository's own flux, not imported);
- the shear-aware Rusanov jump Jacobian, including the background
  subtraction and the energy-row replacement of ``atmospheric_fv.rhs``;
- the Rusanov speed subgradient (the speed is a max, so the derivative is
  the subgradient of the side that attains it);
- the explicit wall-flux Jacobian (the repository overrides the wall face
  flux with ``[0, 0, 0, w, 0]``);
- the viscous lattice bricks ``D_a A_a G_b`` built from the same
  ``np.gradient`` coefficients and face averages the solver uses, with the
  wall shear rows;
- the frozen-LES viscosity weighting (the eddy viscosity is frozen at the
  state, so the viscous block is exact for the molecular operator and a
  frozen-coefficient linearisation for the LES part);
- the gravity, Coriolis and vapour-tracer blocks.

The result is the full semi-discrete Jacobian ``A(q)`` of the repository's
right-hand side, assembled as a block sparse matrix.  Its correctness is
checked by directional finite differences against ``rhs`` itself.

Scope: the exact matrix is defined on the closed-box lattice (periodic
lateral boundaries, explicit wall fluxes at the top and bottom).  The
nonlinear characteristic lateral boundary is not part of this version; it is
a separate frozen block and is documented as such.

No formula is imported: every entry is a derivative of a relation that
already exists in ``lab/atmospheric_fv.py`` or ``lab/unified/moisture.py``.
"""
from __future__ import annotations

from typing import Any, Dict, List, Optional, Tuple

import numpy as np
import scipy.sparse as sp

from core.atmospheric_fv import AtmosphericFiniteVolume


# --------------------------------------------------------------------------
# 1-D bricks
# --------------------------------------------------------------------------
def _grad1d(n: int, h: float) -> sp.csr_matrix:
    """Cell-centred derivative, identical to ``np.gradient(., h, edge_order=2)``."""
    if n < 3:
        raise ValueError("cell gradient needs n >= 3")
    rows = [0, 0, 0, n - 1, n - 1, n - 1]
    cols = [0, 1, 2, n - 3, n - 2, n - 1]
    vals = np.concatenate([np.array([-1.5, 2.0, -0.5]) / h,
                           np.array([0.5, -2.0, 1.5]) / h])
    ir = np.concatenate([np.arange(1, n - 1), np.arange(1, n - 1)])
    ic = np.concatenate([np.arange(0, n - 2), np.arange(2, n)])
    iv = np.concatenate([np.full(n - 2, -0.5 / h), np.full(n - 2, 0.5 / h)])
    return sp.csr_matrix(
        (np.concatenate([vals, iv]),
         (np.concatenate([np.asarray(rows), ir]),
          np.concatenate([np.asarray(cols), ic]))), shape=(n, n))


def _avg1d(n: int) -> sp.csr_matrix:
    """(n+1) x n face average; boundary rows are zero (walls are separate bricks)."""
    rows = np.concatenate([np.arange(1, n), np.arange(1, n)])
    cols = np.concatenate([np.arange(0, n - 1), np.arange(1, n)])
    vals = np.full(2 * (n - 1), 0.5)
    return sp.csr_matrix((vals, (rows, cols)), shape=(n + 1, n))


def _div1d(n: int, h: float) -> sp.csr_matrix:
    """n x (n+1) face-flux divergence ``(F_{i+1}-F_i)/h``."""
    rows = np.concatenate([np.arange(n), np.arange(n)])
    cols = np.concatenate([np.arange(1, n + 1), np.arange(0, n)])
    vals = np.concatenate([np.full(n, 1.0 / h), np.full(n, -1.0 / h)])
    return sp.csr_matrix((vals, (rows, cols)), shape=(n, n + 1))


def _embed(op: sp.csr_matrix, axis: int, shape: Tuple[int, int, int]) -> sp.csr_matrix:
    """Embed a 1-D operator along ``axis`` on the C-order (nx, ny, nz) grid."""
    before = int(np.prod(shape[:axis])) if axis > 0 else 1
    after = int(np.prod(shape[axis + 1:])) if axis < 2 else 1
    return sp.kron(sp.identity(before, format="csr"),
                   sp.kron(op, sp.identity(after, format="csr")), format="csr")


# --------------------------------------------------------------------------
# analytic bricks
# --------------------------------------------------------------------------
def _pressure_derivative(q: np.ndarray, gamma: float) -> np.ndarray:
    """dp/dq for q = [rho, rho u, rho v, rho w, E].  Shape (5, ...)."""
    rho = q[0]
    m, n, l, E = q[1], q[2], q[3], q[4]
    K = 0.5 * (m * m + n * n + l * l) / rho
    dp = np.zeros((5,) + q.shape[1:])
    dp[0] = (gamma - 1.0) * K / rho
    dp[1] = -(gamma - 1.0) * m / rho
    dp[2] = -(gamma - 1.0) * n / rho
    dp[3] = -(gamma - 1.0) * l / rho
    dp[4] = gamma - 1.0
    return dp


def _flux_jacobian(q: np.ndarray, axis: int, gamma: float) -> np.ndarray:
    """dF/dq of the repository's 1-D Euler flux.  Shape (5, 5, ...)."""
    rho = q[0]
    m, n, l, E = q[1], q[2], q[3], q[4]
    u = m / rho
    v = n / rho
    w = l / rho
    vel = (u, v, w)
    K = 0.5 * (m * m + n * n + l * l) / rho
    p = (gamma - 1.0) * (E - K)
    dp = _pressure_derivative(q, gamma)
    A = np.zeros((5, 5) + q.shape[1:])
    ia = axis + 1
    ua = vel[axis]
    A[0, ia] = 1.0
    # axis-momentum row
    A[ia, 0] = -ua * ua + dp[0]
    A[ia, ia] = 2.0 * ua + dp[ia]
    for jb in (1, 2, 3):
        if jb != ia:
            A[ia, jb] = dp[jb]
    A[ia, 4] = dp[4]
    # transverse-momentum rows
    for jb in (1, 2, 3):
        if jb == ia:
            continue
        ub = vel[jb - 1]
        A[jb, 0] = -ua * ub
        A[jb, ia] = ub
        A[jb, jb] = ua
    H = E + p
    A[4, 0] = ua * dp[0] - H * ua / rho
    A[4, ia] = ua * dp[ia] + H / rho
    for jb in (1, 2, 3):
        if jb != ia:
            A[4, jb] = ua * dp[jb]
    A[4, 4] = ua * gamma
    return A


def _speed_derivative(q: np.ndarray, axis: int, gamma: float) -> np.ndarray:
    """d(|u_axis| + c)/dq.  Shape (5, ...)."""
    rho = q[0]
    m, n, l, E = q[1], q[2], q[3], q[4]
    ua = q[axis + 1] / rho
    K = 0.5 * (m * m + n * n + l * l) / rho
    phi = gamma * (gamma - 1.0) * (E - K) / rho
    dphi = np.zeros((5,) + q.shape[1:])
    dphi[0] = gamma * (gamma - 1.0) * (K - (E - K)) / rho ** 2
    dphi[1] = -gamma * (gamma - 1.0) * m / rho ** 2
    dphi[2] = -gamma * (gamma - 1.0) * n / rho ** 2
    dphi[3] = -gamma * (gamma - 1.0) * l / rho ** 2
    dphi[4] = gamma * (gamma - 1.0) / rho
    c = np.sqrt(np.maximum(phi, 1e-30))
    dc = dphi / (2.0 * c)
    du = np.zeros((5,) + q.shape[1:])
    du[0] = -ua / rho
    du[axis + 1] = 1.0 / rho
    return np.sign(ua) * du + dc


def rusanov_face_jacobian(qL: np.ndarray, qR: np.ndarray,
                          qbgL: np.ndarray, qbgR: np.ndarray,
                          axis: int, gamma: float) -> Tuple[np.ndarray, np.ndarray]:
    """Exact derivatives of the repository's Rusanov face flux.

    Returns ``(JL, JR)``, each of shape ``(5, 5, ...)``: the derivative of the
    face flux with respect to the left and right states.  The jump uses the
    repository's shear-aware mask and its energy-row replacement, and the
    Rusanov speed uses the subgradient of the side that attains the max.
    """
    AL = _flux_jacobian(qL, axis, gamma)
    AR = _flux_jacobian(qR, axis, gamma)
    rhoL, rhoR = qL[0], qR[0]
    uL = qL[axis + 1] / rhoL
    uR = qR[axis + 1] / rhoR
    KL = 0.5 * (qL[1] ** 2 + qL[2] ** 2 + qL[3] ** 2) / rhoL
    KR = 0.5 * (qR[1] ** 2 + qR[2] ** 2 + qR[3] ** 2) / rhoR
    pL = (gamma - 1.0) * (qL[4] - KL)
    pR = (gamma - 1.0) * (qR[4] - KR)
    cL = np.sqrt(np.maximum(gamma * pL / rhoL, 1e-30))
    cR = np.sqrt(np.maximum(gamma * pR / rhoR, 1e-30))
    sL = np.abs(uL) + cL
    sR = np.abs(uR) + cR
    ia = axis + 1

    dsL = _speed_derivative(qL, axis, gamma)
    dsR = _speed_derivative(qR, axis, gamma)
    daL = np.where(sL >= sR, dsL, 0.0)
    daR = np.where(sR > sL, dsR, 0.0)
    a = np.maximum(sL, sR)

    jump = qR - qL - (qbgR - qbgL)
    for jb in (1, 2, 3):
        if jb != ia:
            jump[jb] = 0.0
    pbgL = (gamma - 1.0) * (qbgL[4] - 0.5 * (qbgL[1] ** 2 + qbgL[2] ** 2 + qbgL[3] ** 2) / qbgL[0])
    pbgR = (gamma - 1.0) * (qbgR[4] - 0.5 * (qbgR[1] ** 2 + qbgR[2] ** 2 + qbgR[3] ** 2) / qbgR[0])
    ubgL = qbgL[axis + 1] / qbgL[0]
    ubgR = qbgR[axis + 1] / qbgR[0]
    jump[4] = ((pR - pL) - (pbgR - pbgL)) / (gamma - 1.0) + 0.5 * (
        rhoR * uR ** 2 - rhoL * uL ** 2 - qbgR[0] * ubgR ** 2 + qbgL[0] * ubgL ** 2)

    dJL = np.zeros((5, 5) + qL.shape[1:])
    dJR = np.zeros((5, 5) + qR.shape[1:])
    dJL[0, 0] = -1.0
    dJL[ia, ia] = -1.0
    dJR[0, 0] = 1.0
    dJR[ia, ia] = 1.0
    dpL = _pressure_derivative(qL, gamma)
    dpR = _pressure_derivative(qR, gamma)
    # energy-row jump: J4 = (pR-pL)/(gamma-1) + 0.5(rhoR uR^2 - rhoL uL^2) - bg
    for jb in range(5):
        dJL[4, jb] = -dpL[jb] / (gamma - 1.0)
        dJR[4, jb] = dpR[jb] / (gamma - 1.0)
    dJL[4, 0] += 0.5 * uL ** 2
    dJR[4, 0] -= 0.5 * uR ** 2
    dJL[4, ia] -= uL
    dJR[4, ia] += uR

    JL = 0.5 * AL - 0.5 * (np.einsum("i...,j...->ij...", jump, daL) + a[None, None] * dJL)
    JR = 0.5 * AR - 0.5 * (np.einsum("i...,j...->ij...", jump, daR) + a[None, None] * dJR)
    return JL, JR


# --------------------------------------------------------------------------
# lattice topology
# --------------------------------------------------------------------------
class Lattice:
    """Incidence structure of the repository grid.

    For every axis and every face the lattice records the two side
    descriptors.  A side is one of

    - ``("cell", index)``: the state is a cell state (periodic wrap or
      interior);
    - ``("ambient", index)``: the state is the constant ambient state at the
      adjacent boundary plane;
    - ``("wall", index)``: the face flux is the repository's explicit wall
      flux ``[0, 0, 0, w, 0]`` at the adjacent cell.

    The lattice is built from the solver config, so it always matches the
    grid the solver actually uses.
    """

    def __init__(self, sim: AtmosphericFiniteVolume):
        c = sim.config
        self.sim = sim
        self.shape = (int(c["nx"]), int(c["ny"]), int(c["nz"]))
        self.nx, self.ny, self.nz = self.shape
        self.spacing = (sim.dx, sim.dy, sim.dz)
        self.ncells = self.nx * self.ny * self.nz
        self.gamma = float(sim.gamma)
        self.periodic = bool(c.get("periodic_horizontal", False))
        self.top_wall = c.get("top_boundary") == "moving_wall"
        self.top_velocity = float(c.get("top_wall_velocity_ms", 0.0))
        if c.get("characteristic_boundaries", True) and not self.periodic:
            raise ValueError("the exact lattice matrix requires periodic_horizontal=True "
                             "(or characteristic_boundaries=False); the nonlinear characteristic "
                             "boundary is a separate frozen block")
        self.axes = [self._axis_topology(a) for a in range(3)]

    def _cell_index(self, i, j, k):
        return (i * self.ny + j) * self.nz + k

    def _axis_topology(self, axis: int) -> Dict[str, Any]:
        shape_f = list(self.shape)
        n = shape_f[axis]
        shape_f[axis] = n + 1
        grids = np.indices(shape_f, dtype=int)
        left = [g.copy() for g in grids]
        right = [g.copy() for g in grids]
        left[axis] -= 1
        left_cell = self._cell_index(
            np.clip(left[0], 0, self.nx - 1),
            np.clip(left[1], 0, self.ny - 1),
            np.clip(left[2], 0, self.nz - 1))
        right_cell = self._cell_index(
            np.clip(right[0], 0, self.nx - 1),
            np.clip(right[1], 0, self.ny - 1),
            np.clip(right[2], 0, self.nz - 1))
        lo = grids[axis] == 0
        hi = grids[axis] == n
        left_mode = np.full(shape_f, "cell", dtype=object)
        right_mode = np.full(shape_f, "cell", dtype=object)
        if self.periodic and axis < 2:
            left_cell = np.where(
                lo,
                self._cell_index(np.full_like(grids[0], n - 1), grids[1], grids[2]),
                left_cell)
            right_cell = np.where(
                hi,
                self._cell_index(np.zeros_like(grids[0]), grids[1], grids[2]),
                right_cell)
        else:
            left_mode[lo] = "ambient"
            right_mode[hi] = "ambient"
            if axis == 2:
                left_mode[lo] = "wall"
                if self.top_wall:
                    right_mode[hi] = "wall"
        return {
            "axis": axis,
            "n_faces": int(np.prod(shape_f)),
            "shape_f": tuple(shape_f),
            "left_cell": left_cell.ravel(),
            "right_cell": right_cell.ravel(),
            "left_mode": left_mode.ravel(),
            "right_mode": right_mode.ravel(),
        }

    def face_states(self, q: np.ndarray, q_ambient: np.ndarray, axis: int):
        """Left/right states and background states at every face of ``axis``."""
        top = self.axes[axis]
        qf = q.reshape(5, -1)
        qaf = q_ambient.reshape(5, -1)
        qL = np.zeros((5, top["n_faces"]))
        qR = np.zeros((5, top["n_faces"]))
        bgL = np.zeros((5, top["n_faces"]))
        bgR = np.zeros((5, top["n_faces"]))
        for cell, mode, out, bg in (
                (top["left_cell"], top["left_mode"], qL, bgL),
                (top["right_cell"], top["right_mode"], qR, bgR)):
            amb = mode == "ambient"
            cellmask = ~amb
            ci = cell[cellmask]
            out[:, cellmask] = qf[:, ci]
            bg[:, cellmask] = qaf[:, ci]
            if np.any(amb):
                ca = cell[amb]
                out[:, amb] = qaf[:, ca]
                bg[:, amb] = qaf[:, ca]
        return qL, qR, bgL, bgR


# --------------------------------------------------------------------------
# the lattice matrix
# --------------------------------------------------------------------------
class LatticeMatrix:
    """Block sparse assembly of ``d rhs / d state`` on the lattice."""

    def __init__(self, sim: AtmosphericFiniteVolume, les_frozen: bool = True):
        self.sim = sim
        self.lattice = Lattice(sim)
        self.les_frozen = bool(les_frozen)
        self.nvars = 6 if getattr(sim, "moisture_enabled", False) else 5
        self.N = self.lattice.ncells
        self.dim = self.nvars * self.N

    # ------------------------------------------------------------ assembly
    def assemble(self, terms: Optional[set] = None) -> sp.csr_matrix:
        sim = self.sim
        terms = set(terms) if terms is not None else {
            "inviscid", "gravity", "coriolis", "viscous", "tracer"}
        q = np.asarray(sim.q, dtype=float)
        w_v = getattr(sim, "w_v", None)
        gamma = self.lattice.gamma
        rows: List[np.ndarray] = []
        cols: List[np.ndarray] = []
        vals: List[np.ndarray] = []

        # ---- inviscid face bricks ----------------------------------------
        for axis in (range(3) if "inviscid" in terms else []):
            top = self.lattice.axes[axis]
            h = self.lattice.spacing[axis]
            qL, qR, bgL, bgR = self.lattice.face_states(q, sim.q_ambient, axis)
            JL, JR = rusanov_face_jacobian(qL, qR, bgL, bgR, axis, gamma)
            lc, rc = top["left_cell"], top["right_cell"]
            lm, rm = top["left_mode"], top["right_mode"]
            # A face flux depends on both states, and the divergence at
            # BOTH adjacent cells depends on both.  Add the four couplings.
            wall_face = (lm == "wall") | (rm == "wall")
            lc_ok = (lm == "cell") & ~wall_face
            rc_ok = (rm == "cell") & ~wall_face
            both = lc_ok & rc_ok
            for i in range(5):
                for j in range(5):
                    # left cell: -JL (w.r.t. qL) and -JR (w.r.t. qR)
                    m = lc_ok
                    rows.append(i * self.N + lc[m])
                    cols.append(j * self.N + lc[m])
                    vals.append(-JL[i, j][m] / h)
                    m = both
                    rows.append(i * self.N + lc[m])
                    cols.append(j * self.N + rc[m])
                    vals.append(-JR[i, j][m] / h)
                    # right cell: +JL (w.r.t. qL) and +JR (w.r.t. qR)
                    m = both
                    rows.append(i * self.N + rc[m])
                    cols.append(j * self.N + lc[m])
                    vals.append(JL[i, j][m] / h)
                    m = rc_ok
                    rows.append(i * self.N + rc[m])
                    cols.append(j * self.N + rc[m])
                    vals.append(JR[i, j][m] / h)
            # Explicit wall flux [0,0,0,w,0]: d(w)/dq = [-w/rho,0,0,1/rho,0].
            for side, cell, mode, sign in ((0, lc, lm, -1.0), (1, rc, rm, 1.0)):
                m = mode == "wall"
                if not np.any(m):
                    continue
                ci = cell[m]
                rho = q.reshape(5, -1)[0, ci]
                w = q.reshape(5, -1)[3, ci] / rho
                dw = np.zeros((5, int(m.sum())))
                dw[0] = -w / rho
                dw[3] = 1.0 / rho
                for j in range(5):
                    rows.append(3 * self.N + ci)
                    cols.append(j * self.N + ci)
                    vals.append(sign * dw[j] / h)

        # ---- gravity ------------------------------------------------------
        g = float(sim.config["gravity_m_s2"]) if "gravity" in terms else 0.0
        rho = q[0].ravel()
        u = q[1:4].reshape(3, -1) / rho[None, :]
        corr = getattr(sim, "_moist_gravity_correction", None)
        if corr is None:
            corr = sim._hydrostatic_correction
        force = -rho * g + corr.ravel() if "gravity" in terms else np.zeros(self.N)
        idx = np.arange(self.N)
        if "gravity" in terms:
            rows.append(3 * self.N + idx)
            cols.append(0 * self.N + idx)
            vals.append(-g * np.ones(self.N))
            rows.append(4 * self.N + idx)
            cols.append(0 * self.N + idx)
            vals.append(-g * u[2])
            rows.append(4 * self.N + idx)
            cols.append(3 * self.N + idx)
            vals.append(force)

        # ---- Coriolis -----------------------------------------------------
        f = float(getattr(sim, "coriolis_f_s1", 0.0))
        if f != 0.0:
            rows.append(1 * self.N + idx)
            cols.append(2 * self.N + idx)
            vals.append(f * np.ones(self.N))
            rows.append(2 * self.N + idx)
            cols.append(1 * self.N + idx)
            vals.append(-f * np.ones(self.N))

        # ---- viscous lattice ---------------------------------------------
        if "viscous" in terms:
            self._viscous_blocks(q, rows, cols, vals)

        # ---- vapour tracer ------------------------------------------------
        if self.nvars == 6 and w_v is not None and "tracer" in terms:
            self._tracer_blocks(q, w_v, rows, cols, vals)

        A = sp.coo_matrix(
            (np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
            shape=(self.dim, self.dim)).tocsr()
        A.sum_duplicates()
        return A

    # ------------------------------------------------------------ viscous
    def _viscous_blocks(self, q, rows, cols, vals):
        sim = self.sim
        c = sim.config
        shape = self.lattice.shape
        N = self.N
        mu_mol = float(c["dynamic_viscosity_pa_s"])
        mu_t = self._frozen_eddy_viscosity(q) if self.les_frozen else None
        mu = mu_mol + (mu_t if mu_t is not None else 0.0)
        G = [_embed(_grad1d(shape[a], self.lattice.spacing[a]), a, shape) for a in range(3)]
        Avg = [_embed(_avg1d(shape[a]), a, shape) for a in range(3)]
        Div = [_embed(_div1d(shape[a], self.lattice.spacing[a]), a, shape) for a in range(3)]
        if np.isscalar(mu):
            Dmu = [mu * Div[a] for a in range(3)]
        else:
            muf = mu.ravel()
            Dmu = [Div[a] @ sp.diags(muf) for a in range(3)]

        def add(i, j, M):
            M = sp.csr_matrix(M)
            coo = M.tocoo()
            rows.append(i * N + coo.row)
            cols.append(j * N + coo.col)
            vals.append(coo.data)

        # momentum: mu D_a A_a (G_a u_i + G_i u_a) - 2/3 mu delta_ia D_i A_i div u
        for i in range(3):
            lap = sp.csr_matrix((N, N))
            for b in range(3):
                lap = lap + Dmu[b] @ Avg[b] @ G[b]
            add(i, i, lap)
            for a in range(3):
                if a != i:
                    add(i, a, Dmu[a] @ Avg[a] @ G[i])
            for b in range(3):
                add(i, b, -(2.0 / 3.0) * Dmu[i] @ Avg[i] @ G[b])

        # wall shear bricks (z faces)
        dz = self.lattice.spacing[2]
        z0 = self._cell_index_array(2, 0)
        z1 = self._cell_index_array(2, shape[2] - 1)
        mu0 = mu.ravel()[z0] if not np.isscalar(mu) else np.full(len(z0), mu)
        mu1 = mu.ravel()[z1] if not np.isscalar(mu) else np.full(len(z1), mu)
        for i in (0, 1):
            rows.append(i * N + z0)
            cols.append(i * N + z0)
            vals.append(-2.0 * mu0 / dz ** 2)
            if self.lattice.top_wall:
                rows.append(i * N + z1)
                cols.append(i * N + z1)
                vals.append(-2.0 * mu1 / dz ** 2)

        # energy work: rhs_4 += D_a W_a, W_a = sum_i (A_a u_i)(A_a tau_i)
        # dW_a/du_j = sum_i [ (A_a delta_ij)(A_a tau_i)
        #                       + (A_a u_i) A_a (mu(G_a delta_ij + G_i delta_aj)
        #                                          - 2/3 mu delta_ia G_j) ]
        for a in range(3):
            Aa = Avg[a]
            Da = Div[a]
            uface = [Aa @ q[1 + i].ravel() for i in range(3)]
            divu = sum(G[b] @ q[1 + b].ravel() for b in range(3))
            tau = []
            for i in range(3):
                ta = mu * (G[a] @ q[1 + i].ravel() + G[i] @ q[1 + a].ravel())
                if i == a:
                    ta = ta - (2.0 / 3.0) * mu * divu
                tau.append(ta)
            tauf = [Aa @ ta for ta in tau]
            for j in range(3):
                add(4, j, Da @ (sp.diags(tauf[j]) @ Aa))
                for i in range(3):
                    block = mu * (G[a] * (1.0 if i == j else 0.0)
                                  + G[i] * (1.0 if a == j else 0.0))
                    if i == a:
                        block = block - (2.0 / 3.0) * mu * G[j]
                    add(4, j, Da @ (sp.diags(uface[i]) @ Aa @ block))

    def _frozen_eddy_viscosity(self, q):
        """The solver's Smagorinsky eddy viscosity at the state (frozen)."""
        sim = self.sim
        if not sim.config.get("les_enabled", False):
            return None
        rho, u, p, T = sim.primitive(q)
        grad, _ = sim._gradients(u, T)
        div = grad[0, 0] + grad[1, 1] + grad[2, 2]
        S = 0.5 * (grad + np.swapaxes(grad, 0, 1))
        for i in range(3):
            S[i, i] -= div / 3.0
        strain = np.sqrt(np.maximum(2.0 * np.sum(S * S, axis=(0, 1)), 0.0))
        delta = (sim.dx * sim.dy * sim.dz) ** (1.0 / 3.0)
        return rho * (sim.config["smagorinsky_cs"] * delta) ** 2 * strain

    def _cell_index_array(self, axis: int, index: int) -> np.ndarray:
        shape_f = [self.lattice.nx, self.lattice.ny, self.lattice.nz]
        shape_f[axis] = 1
        idx = np.indices(tuple(shape_f), dtype=int)
        full = [idx[0].ravel(), idx[1].ravel(), idx[2].ravel()]
        full[axis] = np.full(full[axis].shape, index)
        return (full[0] * self.lattice.ny + full[1]) * self.lattice.nz + full[2]

    # ------------------------------------------------------------ tracer
    def _tracer_blocks(self, q, w_v, rows, cols, vals):
        N = self.N
        base = 5 * N
        shape = self.lattice.shape
        for axis in range(3):
            top = self.lattice.axes[axis]
            h = self.lattice.spacing[axis]
            lc, rc = top["left_cell"], top["right_cell"]
            lm, rm = top["left_mode"], top["right_mode"]
            ua = (q[1 + axis] / q[0]).reshape(shape).ravel()
            va = 0.5 * (ua[lc] + ua[rc])
            wall = (lm == "wall") | (rm == "wall")
            va[wall] = 0.0
            t = w_v.ravel()
            t_lo = t[lc]
            t_hi = t[rc]
            # d(flux)/d(t_lo), d(flux)/d(t_hi)
            dlo = np.where(va >= 0.0, va, 0.0)
            dhi = np.where(va >= 0.0, 0.0, va)
            m = (lm == "cell")
            rows.append(base + lc[m]); cols.append(base + lc[m]); vals.append(-dlo[m] / h)
            m = (rm == "cell")
            rows.append(base + rc[m]); cols.append(base + rc[m]); vals.append(dhi[m] / h)
            # d(flux)/d(u_axis) = t_side * 0.5
            tside = np.where(va >= 0.0, t_lo, t_hi)
            tside[wall] = 0.0
            m = (lm == "cell")
            rows.append(base + lc[m]); cols.append((1 + axis) * N + lc[m])
            vals.append(-0.5 * tside[m] / h)
            m = (rm == "cell")
            rows.append(base + rc[m]); cols.append((1 + axis) * N + rc[m])
            vals.append(0.5 * tside[m] / h)

    # ------------------------------------------------------------ checks
    def directional_check(self, dq: np.ndarray, dw: Optional[np.ndarray] = None,
                          eps: float = 1e-6) -> Dict[str, float]:
        """Compare ``A @ dx`` with a central difference of the solver RHS."""
        sim = self.sim
        A = self.assemble()
        q0 = np.array(sim.q, dtype=float)
        w0 = None if self.nvars == 5 else np.array(sim.w_v, dtype=float)
        dx = dq.ravel()
        dwv = np.zeros(0) if dw is None else dw.ravel()
        x = np.concatenate([dx, dwv])
        q1 = q0 + eps * dq
        q2 = q0 - eps * dq
        r1 = sim.rhs(q1)
        r2 = sim.rhs(q2)
        if self.nvars == 6:
            rho1, u1, p1, T1 = sim.primitive(q1)
            rho2, u2, p2, T2 = sim.primitive(q2)
            r1 = np.concatenate([r1.ravel(), sim._tracer_rhs(u1).ravel()])
            r2 = np.concatenate([r2.ravel(), sim._tracer_rhs(u2).ravel()])
        else:
            r1 = r1.ravel(); r2 = r2.ravel()
        fd = (r1 - r2) / (2.0 * eps)
        mat = A @ x
        num = float(np.linalg.norm(mat - fd))
        den = float(np.linalg.norm(fd)) + 1e-30
        return {"relative_error": num / den, "abs_error": num, "rhs_norm": den}
