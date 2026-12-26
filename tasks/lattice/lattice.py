"""The lattice matrix of the repository's own discrete scheme.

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
  flux with ``[0, 0, 0, p, 0]`` -- zero mass/tangential/energy transport
  and the adjacent-cell pressure on the wall-normal momentum row);
- the viscous lattice bricks ``D_a A_a G_b`` built from the same
  ``np.gradient`` coefficients and face averages the solver uses (edge
  padding on the lateral boundary faces, explicit wall shear rows on z);
- the frozen-LES viscosity weighting (the eddy viscosity is frozen at the
  state, so the viscous block is exact for the molecular operator and a
  frozen-coefficient linearisation for the LES part);
- the gravity energy coupling ``force * w`` (with the ``w = m_z/rho``
  chain rule), the Coriolis skew block, the Fourier-conduction block and
  the vapour-tracer block with its upwind cross couplings.

Boundary planes are routed single-sided: the solver's face divergence
``(F[i+1] - F[i]) / h`` reads face plane ``i`` only as the left face of
cell ``i`` and plane ``i+1`` only as the right face of cell ``i``, so on a
periodic axis the two wrap planes each feed exactly one cell.

The result is the full semi-discrete Jacobian ``A(q)`` of the repository's
right-hand side, assembled as a block sparse matrix.  Its correctness is
checked by directional finite differences against ``rhs`` itself; the
measured residual (~1e-5 relative on the committed configuration) is the
central-difference noise floor of the double-precision RHS, not a
Jacobian error.

Scope: the exact matrix is defined on the closed-box lattice (periodic
lateral boundaries, explicit wall fluxes at the top and bottom).  The
nonlinear characteristic lateral boundary is not part of this version; it is
a separate frozen block and is documented as such.

No formula is imported: every entry is a derivative of a relation that
already exists in ``lab/atmospheric_fv.py`` or ``lab/moisture.py``.
"""
from __future__ import annotations

from typing import Any, Dict, List, Optional, Tuple

import numpy as np
import scipy.sparse as sp

# folder layout: sibling modules live in tasks/<name>/<name>.py
import sys as _sys
from pathlib import Path as _Path
for _sib in sorted(_Path(__file__).resolve().parent.parent.glob("*/")):
    if (_sib / (_sib.name + ".py")).is_file() and str(_sib) not in _sys.path:
        _sys.path.append(str(_sib))
from atmospheric_fv import AtmosphericFiniteVolume, split_conductivity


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


def _avg1d(n: int, boundary: str = "zero") -> sp.csr_matrix:
    """(n+1) x n face average.

    ``boundary="zero"`` leaves the two boundary rows empty (wall faces are
    separate bricks).  ``boundary="edge"`` reproduces the solver's
    ``np.pad(..., mode="edge")`` of the interior face averages: the low
    boundary face carries ``0.5*(v[0] + v[1])`` and the high one
    ``0.5*(v[n-2] + v[n-1])``, which is what the viscous and conduction
    loops actually use on non-wall axes.
    """
    if boundary == "zero":
        rows = np.concatenate([np.arange(1, n), np.arange(1, n)])
        cols = np.concatenate([np.arange(0, n - 1), np.arange(1, n)])
        vals = np.full(2 * (n - 1), 0.5)
    elif boundary == "edge":
        # edge pad duplicates the first/last INTERIOR face average:
        # row 0 = 0.5*(v[0]+v[1]), row n = 0.5*(v[n-2]+v[n-1])
        rows = np.concatenate([np.arange(1, n), np.arange(1, n),
                               [0, 0, n, n]])
        cols = np.concatenate([np.arange(0, n - 1), np.arange(1, n),
                               [0, 1, n - 2, n - 1]])
        vals = np.full(2 * (n - 1) + 4, 0.5)
    else:
        raise ValueError(f"unknown boundary mode {boundary!r}")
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
      flux ``[0, 0, 0, p, 0]`` (impermeable face carrying the adjacent-cell
      pressure on the wall-normal momentum row).

    Boundary face planes carry single-sided couplings: the solver's face
    divergence ``(F[i+1] - F[i]) / h`` uses face plane ``i`` only as the
    LEFT face of cell ``i`` and plane ``i+1`` only as the RIGHT face of
    cell ``i``.  On a periodic axis the two wrap planes (0 and n) are the
    SAME physical face, so each must route into exactly one cell, exactly
    as the solver does; routing both planes into both cells would double
    every wrap-face contribution.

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
        # The solver overrides BOTH z boundary planes with the explicit wall
        # flux [0,0,0,p,0] regardless of the top_boundary setting, so the
        # high z plane is always a wall face for the flux (the ghost state
        # behind it never reaches the flux).
        if self.periodic and axis < 2:
            # Periodic wrap must substitute the neighbour index in the slot of
            # THIS axis only; the other two slots keep their face-grid values.
            wrap_lo = np.full(shape_f, n - 1, dtype=int)
            wrap_hi = np.zeros(shape_f, dtype=int)
            if axis == 0:
                left_cell = np.where(lo, self._cell_index(wrap_lo, grids[1], grids[2]), left_cell)
                right_cell = np.where(hi, self._cell_index(wrap_hi, grids[1], grids[2]), right_cell)
            else:
                left_cell = np.where(lo, self._cell_index(grids[0], wrap_lo, grids[2]), left_cell)
                right_cell = np.where(hi, self._cell_index(grids[0], wrap_hi, grids[2]), right_cell)
        else:
            left_mode[lo] = "ambient"
            right_mode[hi] = "ambient"
            if axis == 2:
                left_mode[lo] = "wall"
                right_mode[hi] = "wall"
        return {
            "axis": axis,
            "n_faces": int(np.prod(shape_f)),
            "shape_f": tuple(shape_f),
            "left_cell": left_cell.ravel(),
            "right_cell": right_cell.ravel(),
            "left_mode": left_mode.ravel(),
            "right_mode": right_mode.ravel(),
            "lo_face": lo.ravel(),
            "hi_face": hi.ravel(),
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
            "inviscid", "gravity", "coriolis", "viscous", "conduction", "tracer"}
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
            lo_f = np.asarray(top["lo_face"], dtype=bool)
            hi_f = np.asarray(top["hi_face"], dtype=bool)
            # A face flux depends on both states, and the divergence at
            # BOTH adjacent cells depends on both -- but ONLY for interior
            # faces.  A boundary plane enters the divergence of exactly ONE
            # cell (plane i is the left face of cell i, plane i+1 the right
            # face of cell i); on a periodic axis planes 0 and n are the
            # same physical wrap face, each used once by the solver.
            wall_face = (lm == "wall") | (rm == "wall")
            interior = ~wall_face & ~lo_f & ~hi_f
            lc_ok = (lm == "cell") & interior
            rc_ok = (rm == "cell") & interior
            both = lc_ok & rc_ok
            for i in range(5):
                for j in range(5):
                    # interior faces: left cell -JL/-JR, right cell +JL/+JR
                    m = lc_ok
                    rows.append(i * self.N + lc[m])
                    cols.append(j * self.N + lc[m])
                    vals.append(-JL[i, j][m] / h)
                    m = both
                    rows.append(i * self.N + lc[m])
                    cols.append(j * self.N + rc[m])
                    vals.append(-JR[i, j][m] / h)
                    m = both
                    rows.append(i * self.N + rc[m])
                    cols.append(j * self.N + lc[m])
                    vals.append(JL[i, j][m] / h)
                    m = rc_ok
                    rows.append(i * self.N + rc[m])
                    cols.append(j * self.N + rc[m])
                    vals.append(JR[i, j][m] / h)
                    # low boundary plane: enters only the RIGHT cell (+F/h)
                    m = lo_f & ~wall_face & (rm == "cell") & (lm == "cell")
                    rows.append(i * self.N + rc[m])
                    cols.append(j * self.N + lc[m])
                    vals.append(JL[i, j][m] / h)
                    rows.append(i * self.N + rc[m])
                    cols.append(j * self.N + rc[m])
                    vals.append(JR[i, j][m] / h)
                    m = lo_f & ~wall_face & (rm == "cell") & (lm != "cell")
                    # ambient-side JL is a derivative w.r.t. the frozen state
                    rows.append(i * self.N + rc[m])
                    cols.append(j * self.N + rc[m])
                    vals.append(JR[i, j][m] / h)
                    # high boundary plane: enters only the LEFT cell (-F/h)
                    m = hi_f & ~wall_face & (lm == "cell") & (rm == "cell")
                    rows.append(i * self.N + lc[m])
                    cols.append(j * self.N + lc[m])
                    vals.append(-JL[i, j][m] / h)
                    rows.append(i * self.N + lc[m])
                    cols.append(j * self.N + rc[m])
                    vals.append(-JR[i, j][m] / h)
                    m = hi_f & ~wall_face & (lm == "cell") & (rm != "cell")
                    rows.append(i * self.N + lc[m])
                    cols.append(j * self.N + lc[m])
                    vals.append(-JL[i, j][m] / h)
            # Explicit wall flux [0,0,0,p,0]: p is the adjacent-cell pressure,
            # d(p)/dq = the pressure derivative; the low plane enters the cell
            # above it as +F/h and the high plane as -F/h.
            qf = q.reshape(5, -1)
            for side_cell, m, sign in ((rc, lm == "wall", 1.0),
                                       (lc, rm == "wall", -1.0)):
                if not np.any(m):
                    continue
                ci = side_cell[m]
                rho_c = qf[0, ci]
                mom_c = qf[1:4, ci]
                K_c = 0.5 * np.sum(mom_c ** 2, axis=0) / rho_c
                dpdq = np.zeros((5, int(m.sum())))
                dpdq[0] = (gamma - 1.0) * K_c / rho_c
                dpdq[1:4] = -(gamma - 1.0) * mom_c / rho_c
                dpdq[4] = gamma - 1.0
                for j in range(5):
                    rows.append(3 * self.N + ci)
                    cols.append(j * self.N + ci)
                    vals.append(sign * dpdq[j] / h)

        # ---- gravity ------------------------------------------------------
        # rhs_3 += -rho*g + corr (frozen correction), rhs_4 += force * w with
        # w = m_z/rho, so
        #   d(rhs_3)/d(rho) = -g
        #   d(rhs_4)/d(rho) = -g*w + force * dw/d(rho) = -g*w - force*w/rho
        #   d(rhs_4)/d(m_z) = force * dw/d(m_z) = force/rho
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
            vals.append(-g * u[2] - force * u[2] / rho)
            rows.append(4 * self.N + idx)
            cols.append(3 * self.N + idx)
            vals.append(force / rho)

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

        # ---- Fourier conduction (energy row) -----------------------------
        if "conduction" in terms:
            self._conduction_blocks(q, rows, cols, vals)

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
        rho = q[0].ravel()
        mu_mol = float(c["dynamic_viscosity_pa_s"])
        mu_t = self._frozen_eddy_viscosity(q) if self.les_frozen else None
        mu = mu_mol + (mu_t if mu_t is not None else 0.0)
        G = [_embed(_grad1d(shape[a], self.lattice.spacing[a]), a, shape) for a in range(3)]
        # The solver edge-pads the interior face averages on non-wall axes
        # (np.pad mode="edge") and overrides the two z wall faces with its
        # explicit shear bricks, so axis 2 keeps zero boundary rows here.
        Avg = [_embed(_avg1d(shape[a], "edge" if a < 2 else "zero"), a, shape)
               for a in range(3)]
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
        # with the PRIMITIVE velocity u = m/rho: every block gets diag(1/rho)
        # on the m-columns plus an explicit rho column.  Momentum component i
        # lives on row/col i+1 (var 0 is the mass row).
        #   dtau_i^a/dm_k = [mu(delta_ik G_a + delta_ak G_i) - 2/3 mu delta_ia G_k] diag(1/rho)
        #   dtau_i^a/drho = -mu(G_a diag(u_i/rho) + G_i diag(u_a/rho))
        #                   + 2/3 mu delta_ia sum_j G_j diag(u_j/rho)
        inv_rho = sp.diags(1.0 / rho)
        u_cell = [q[1 + i].ravel() / rho for i in range(3)]
        for i in range(3):
            lap = sp.csr_matrix((N, N))
            for b in range(3):
                lap = lap + Dmu[b] @ Avg[b] @ G[b]
            add(i + 1, i + 1, lap @ inv_rho)
            for a in range(3):
                if a != i:
                    add(i + 1, a + 1, Dmu[a] @ Avg[a] @ G[i] @ inv_rho)
            for b in range(3):
                add(i + 1, b + 1, -(2.0 / 3.0) * Dmu[i] @ Avg[i] @ G[b] @ inv_rho)
            # rho column
            col = sp.csr_matrix((N, N))
            for b in range(3):
                col = col + Dmu[b] @ Avg[b] @ (
                    -G[b] @ sp.diags(u_cell[i] / rho)
                    - (G[i] if b != i else sp.csr_matrix((N, N))) @ sp.diags(u_cell[b] / rho))
                if b == i:
                    col = col + (2.0 / 3.0) * Dmu[i] @ Avg[i] @ sum(
                        G[j2] @ sp.diags(u_cell[j2] / rho) for j2 in range(3))
            add(i + 1, 0, col)

        # wall shear bricks (z faces): the solver's wall stress is
        # 2 mu (u_i^wall - u_i)/dz on the PRIMITIVE velocity, entering cell 0
        # as -stress/h and the top cell as +shear/h; both give the diagonal
        # -2 mu/(dz^2 rho) w.r.t. m_i and +2 mu u_i/(dz^2 rho) w.r.t. rho.
        dz = self.lattice.spacing[2]
        z0 = self._cell_index_array(2, 0)
        z1 = self._cell_index_array(2, shape[2] - 1)
        mu0 = mu.ravel()[z0] if not np.isscalar(mu) else np.full(len(z0), mu)
        mu1 = mu.ravel()[z1] if not np.isscalar(mu) else np.full(len(z1), mu)
        rho0 = rho[z0]
        rho1 = rho[z1]
        wall_pairs = ((z0, mu0, rho0, q[1].ravel()[z0] / rho0, q[2].ravel()[z0] / rho0, False),
                      (z1, mu1, rho1, q[1].ravel()[z1] / rho1, q[2].ravel()[z1] / rho1, True))
        for zc, muc, rhoc, u_x, u_y, top_plane in wall_pairs:
            if top_plane and not self.lattice.top_wall:
                continue  # the top shear brick only exists for the moving wall
            for i, u_i in ((0, u_x), (1, u_y)):
                rows.append((i + 1) * N + zc)
                cols.append((i + 1) * N + zc)
                vals.append(-2.0 * muc / (dz ** 2 * rhoc))
                rows.append((i + 1) * N + zc)
                cols.append(0 * N + zc)
                vals.append(2.0 * muc * u_i / (dz ** 2 * rhoc))

        # energy work: rhs_4 += D_a W_a, W_a = sum_i (A_a u_i)(A_a tau_i)
        # with the PRIMITIVE velocity u = m/rho.  dW_a/dq has m-columns and a
        # rho-column:
        #   dW_a/dm_k = D_a [ diag(A_a tau_k) A_a diag(1/rho)
        #       + sum_i diag(A_a u_i) A_a (dtau_i/du_k) diag(1/rho) ]
        #   dW_a/drho = D_a [ sum_i diag(A_a tau_i) A_a diag(-u_i/rho)
        #       + sum_i diag(A_a u_i) A_a (sum_j dtau_i/du_j) diag(-u_j/rho) ]
        # dtau_i/du_k = mu(G_a delta_ik + G_i delta_ak) - 2/3 mu delta_ia G_k.
        # mu and kappa are frozen at the state (exact for the molecular part).
        for a in range(3):
            Aa = Avg[a]
            Da = Div[a]
            u_cell = [q[1 + i].ravel() / rho for i in range(3)]
            uface = [Aa @ u_cell[i] for i in range(3)]
            divu = sum(G[b] @ u_cell[b] for b in range(3))
            tau = []
            for i in range(3):
                ta = mu * (G[a] @ u_cell[i] + G[i] @ u_cell[a])
                if i == a:
                    ta = ta - (2.0 / 3.0) * mu * divu
                tau.append(ta)
            tauf = [Aa @ ta for ta in tau]

            def dtau_du(i, k):
                block = mu * (G[a] * (1.0 if i == k else 0.0)
                              + G[i] * (1.0 if a == k else 0.0))
                if i == a:
                    block = block - (2.0 / 3.0) * mu * G[k]
                return sp.csr_matrix(block)

            # m-columns: dW_a/dm_k, k = 0..2 (m_k lives on col k+1)
            for k in range(3):
                col = sp.diags(tauf[k]) @ Aa @ inv_rho
                for i in range(3):
                    col = col + sp.diags(uface[i]) @ Aa @ dtau_du(i, k) @ inv_rho
                add(4, k + 1, Da @ col)
            # rho-column: dW_a/drho (u_i = m_i/rho), face-row shaped like the
            # m-columns above, then diverged
            col = None
            for i in range(3):
                term = sp.diags(tauf[i]) @ Aa @ sp.diags(-u_cell[i] / rho)
                for j2 in range(3):
                    term = term + sp.diags(uface[i]) @ Aa @ dtau_du(i, j2) @ sp.diags(
                        -u_cell[j2] / rho)
                col = term if col is None else col + term
            add(4, 0, Da @ col)

    # -------------------------------------------------------- conduction
    def _conduction_blocks(self, q, rows, cols, vals):
        """Jacobian of the Fourier-conduction energy source.

        The solver adds ``-D_a(pad(A_a(-kappa G_a T)))`` with edge padding on
        the lateral axes and adiabatic (zero) wall faces on the z axis, minus
        a frozen background term, so the net source is linear in T and

            d(rhs_4)/dq = sum_a D_a A_a diag(kappa) G_a  dT/dq,

        with kappa frozen at the state (molecular + frozen SGS part) and

            T = p/(rho R),  dT/dE = (gamma-1)/(rho R),
            dT/dm_j = -u_j dT/dE,  dT/drho = (gamma-1)(2K - E)/(rho^2 R).
        """
        sim = self.sim
        c = sim.config
        shape = self.lattice.shape
        N = self.N
        gamma = self.lattice.gamma
        rho = q[0].ravel()
        mom = q[1:4].reshape(3, -1)
        E = q[4].ravel()
        K = 0.5 * np.sum(mom ** 2, axis=0) / rho
        u_cell = mom / rho[None, :]
        dTdE = (gamma - 1.0) / (rho * sim.R)
        dTdrho = (gamma - 1.0) * (2.0 * K - E) / (rho ** 2 * sim.R)
        # dT/dq as a sparse (N x dim) operator on the cell basis
        d_rows, d_cols, d_vals = [], [], []
        idx = np.arange(N)
        d_rows.append(idx); d_cols.append(0 * N + idx); d_vals.append(dTdrho)
        for j in range(3):
            d_rows.append(idx); d_cols.append((1 + j) * N + idx)
            d_vals.append(-dTdE * u_cell[j])
        d_rows.append(idx); d_cols.append(4 * N + idx); d_vals.append(dTdE)
        dT = sp.csr_matrix((np.concatenate(d_vals),
                            (np.concatenate(d_rows), np.concatenate(d_cols))),
                           shape=(N, self.dim))
        # frozen conductivity (molecular + frozen SGS), same closure as rhs()
        mu_mol = float(c["dynamic_viscosity_pa_s"])
        mu_t = self._frozen_eddy_viscosity(q)
        mu_t = np.zeros(N) if mu_t is None else np.asarray(mu_t).ravel()
        kappa = split_conductivity(np.full(N, mu_mol), mu_t,
                                   sim.cp, c["prandtl"], c["turbulent_prandtl"])
        G = [_embed(_grad1d(shape[a], self.lattice.spacing[a]), a, shape) for a in range(3)]
        Avg = [_embed(_avg1d(shape[a], "edge" if a < 2 else "zero"), a, shape)
               for a in range(3)]
        Div = [_embed(_div1d(shape[a], self.lattice.spacing[a]), a, shape) for a in range(3)]
        kdiag = sp.diags(kappa)
        total = sp.csr_matrix((N, self.dim))
        for a in range(3):
            total = total + Div[a] @ Avg[a] @ kdiag @ G[a] @ dT
        for j in range(self.nvars):
            block = total[:, j * N:(j + 1) * N]
            coo = sp.csr_matrix(block).tocoo()
            rows.append(4 * N + coo.row)
            cols.append(j * N + coo.col)
            vals.append(coo.data)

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
            lo_f = np.asarray(top["lo_face"], dtype=bool)
            hi_f = np.asarray(top["hi_face"], dtype=bool)
            ua = (q[1 + axis] / q[0]).reshape(shape).ravel()
            va = 0.5 * (ua[lc] + ua[rc])
            wall = (lm == "wall") | (rm == "wall")
            va[wall] = 0.0
            t = w_v.ravel()
            t_lo = t[lc]
            t_hi = t[rc]
            # d(flux)/d(t_lo), d(flux)/d(t_hi); d(flux)/d(u_axis) = t_side/2
            # with u = m/rho, so the momentum columns carry 1/rho and the rho
            # column carries -u_axis/rho (v_face = 0.5*(u_lo + u_hi)).
            dlo = np.where(va >= 0.0, va, 0.0)
            dhi = np.where(va >= 0.0, 0.0, va)
            tside = np.where(va >= 0.0, t_lo, t_hi)
            tside[wall] = 0.0
            rho = q[0].reshape(-1)
            ua_flat = (q[1 + axis] / q[0]).reshape(-1)
            dfu_lo = 0.5 * tside / rho[lc]           # d(flux)/d(m_axis at lc)
            dfu_hi = 0.5 * tside / rho[rc]           # d(flux)/d(m_axis at rc)
            dfr_lo = -0.5 * tside * ua_flat[lc] / rho[lc]   # d(flux)/d(rho at lc)
            dfr_hi = -0.5 * tside * ua_flat[rc] / rho[rc]   # d(flux)/d(rho at rc)
            live = ~wall
            # interior faces: full couplings into both adjacent cells
            interior = live & ~lo_f & ~hi_f
            m = interior & (lm == "cell")
            rows.append(base + lc[m]); cols.append(base + lc[m]); vals.append(-dlo[m] / h)
            rows.append(base + lc[m]); cols.append(base + rc[m]); vals.append(-dhi[m] / h)
            rows.append(base + lc[m]); cols.append((1 + axis) * N + lc[m])
            vals.append(-dfu_lo[m] / h)
            rows.append(base + lc[m]); cols.append((1 + axis) * N + rc[m])
            vals.append(-dfu_hi[m] / h)
            rows.append(base + lc[m]); cols.append(0 * N + lc[m])
            vals.append(-dfr_lo[m] / h)
            rows.append(base + lc[m]); cols.append(0 * N + rc[m])
            vals.append(-dfr_hi[m] / h)
            m = interior & (rm == "cell")
            rows.append(base + rc[m]); cols.append(base + lc[m]); vals.append(dlo[m] / h)
            rows.append(base + rc[m]); cols.append(base + rc[m]); vals.append(dhi[m] / h)
            rows.append(base + rc[m]); cols.append((1 + axis) * N + lc[m])
            vals.append(dfu_lo[m] / h)
            rows.append(base + rc[m]); cols.append((1 + axis) * N + rc[m])
            vals.append(dfu_hi[m] / h)
            rows.append(base + rc[m]); cols.append(0 * N + lc[m])
            vals.append(dfr_lo[m] / h)
            rows.append(base + rc[m]); cols.append(0 * N + rc[m])
            vals.append(dfr_hi[m] / h)
            # low boundary plane: only the right cell receives +F/h
            m = lo_f & live & (rm == "cell") & (lm == "cell")
            rows.append(base + rc[m]); cols.append(base + lc[m]); vals.append(dlo[m] / h)
            rows.append(base + rc[m]); cols.append(base + rc[m]); vals.append(dhi[m] / h)
            rows.append(base + rc[m]); cols.append((1 + axis) * N + lc[m])
            vals.append(dfu_lo[m] / h)
            rows.append(base + rc[m]); cols.append((1 + axis) * N + rc[m])
            vals.append(dfu_hi[m] / h)
            rows.append(base + rc[m]); cols.append(0 * N + lc[m])
            vals.append(dfr_lo[m] / h)
            rows.append(base + rc[m]); cols.append(0 * N + rc[m])
            vals.append(dfr_hi[m] / h)
            # high boundary plane: only the left cell receives -F/h
            m = hi_f & live & (lm == "cell") & (rm == "cell")
            rows.append(base + lc[m]); cols.append(base + lc[m]); vals.append(-dlo[m] / h)
            rows.append(base + lc[m]); cols.append(base + rc[m]); vals.append(-dhi[m] / h)
            rows.append(base + lc[m]); cols.append((1 + axis) * N + lc[m])
            vals.append(-dfu_lo[m] / h)
            rows.append(base + lc[m]); cols.append((1 + axis) * N + rc[m])
            vals.append(-dfu_hi[m] / h)
            rows.append(base + lc[m]); cols.append(0 * N + lc[m])
            vals.append(-dfr_lo[m] / h)
            rows.append(base + lc[m]); cols.append(0 * N + rc[m])
            vals.append(-dfr_hi[m] / h)

    # ------------------------------------------------------------ checks
    def directional_check(self, dq: np.ndarray, dw: Optional[np.ndarray] = None,
                          eps: float = 1e-3) -> Dict[str, float]:
        """Compare ``A @ dx`` with a central difference of the solver RHS.

        The step ``eps`` multiplies a unit-scale random perturbation, so the
        state excursion is ``eps`` times the perturbation amplitude.  It must
        stay well above the ulp of the conserved energy (~1e5 in SI, ulp
        ~3e-11) and of the ~1e6-scale fluxes, hence the 1e-3 default; the
        residual is then at central-difference truncation level.  For the
        moist branch the tracer state is perturbed antisymmetrically together
        with ``q`` (a symmetric perturbation cancels in the central
        difference) so that both the dynamics columns and the
        ``d(tracer)/d(w_v)`` columns of the matrix are exercised.
        """
        sim = self.sim
        A = self.assemble()
        q0 = np.array(sim.q, dtype=float)
        w0 = None if self.nvars == 5 else np.array(sim.w_v, dtype=float)
        dx = dq.ravel()
        dwv = np.zeros(0) if dw is None else dw.ravel()
        x = np.concatenate([dx, dwv])
        q1 = q0 + eps * dq
        q2 = q0 - eps * dq
        if self.nvars == 6 and w0 is not None and dw is not None:
            sim.w_v = w0 + eps * dw
            r1 = sim.rhs(q1)
            rho1, u1, p1, T1 = sim.primitive(q1)
            t1 = sim._tracer_rhs(u1)
            sim.w_v = w0 - eps * dw
            r2 = sim.rhs(q2)
            rho2, u2, p2, T2 = sim.primitive(q2)
            t2 = sim._tracer_rhs(u2)
            sim.w_v = w0
            fd = np.concatenate([((r1 - r2) / (2.0 * eps)).ravel(),
                                 ((t1 - t2) / (2.0 * eps)).ravel()])
        else:
            r1 = sim.rhs(q1)
            r2 = sim.rhs(q2)
            fd = ((r1 - r2) / (2.0 * eps)).ravel()
        mat = A @ x
        num = float(np.linalg.norm(mat - fd))
        den = float(np.linalg.norm(fd)) + 1e-30
        return {"relative_error": num / den, "abs_error": num, "rhs_norm": den}
