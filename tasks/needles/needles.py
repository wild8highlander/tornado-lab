"""The needle antenna lattice along the vortex trunk.

This module implements an invented construct that exists only in this
repository: a vertical array of sub-grid "needles" along the tornado trunk,
proposed by the repository owner as antenna-like probes that hold and read
the vortex structure while the storm moves.  The construct is a *diagnostic
and anchoring layer*, not an established physical mechanism; everything
below states exactly what is measured, what is assumed, and what is not
claimed.

Geometry (the declared design parameters, taken literally on the
repository's dimensionless 2*pi torus and mapped to SI):

- needle thickness  r_n = pi/1200  (torus)  ->  ``lx * (pi/1200) / (2*pi)``
  = ``lx / 2400``  (2.5 m on the 6 km domain);
- needle length     L_n = pi/30    (torus)  ->  ``lz * (pi/30)  / (2*pi)``
  = ``lz / 60``    (50 m on the 3 km domain);
- needle count      N   = 2*pi / (pi/30) = 60, stacked contiguously along
  the trunk from the ground to the domain top.

The trunk axis is the model frame origin -- the observed radar couplet
midpoint the R2 moving frame already anchors, so the needle array and the
radar live on one axis by construction.

What the needles do (all computed with the repository's own operators):

1. **Antenna sampling.**  Each needle reads the field at its axis point by
   trilinear interpolation -- the same sampling operator
   ``forward_operator.sample_trilinear`` the radar forward operator uses.
   The sampling weights form the sparse observation matrix ``H`` (rows =
   needles, columns = cells), so the whole needle layer is a matrix object
   from the start.

2. **Needle signals.**  Per needle: the sampled u, v, w, omega_z and the
   pressure perturbation -- the antenna readout of the full trunk.

3. **Trunk reconstruction.**  Per needle the vorticity-weighted core
   centroid inside a grid-resolved window around the axis gives the trunk
   centerline; the centerline gives the tilt, the wander and the per-height
   core radius.  This is the "full structure of the tornado" the owner asked
   for, measured against the observed anchor.

4. **Antenna matrix.**  ``G = H_state A H_state^T`` -- the needle-signal
   propagator through the lattice matrix ``A``: how a needle signal
   responds to the dynamics.  Reported with its spectrum.

5. **Antenna feedback** (optional, off by default).  A body force that
   recentres the vorticity centroid of each needle toward the trunk axis,
   the declared stabilisation idea.  It vanishes when the core sits on the
   axis and points home when it wanders.  It is an invented closure, clearly
   labelled experimental, and is never enabled inside the verified runs.

Scope limits (stated, not hidden): on the committed grid ladder (24-96) the
needle thickness (2.5 m) is far below the grid spacing, so the disk part of
the aperture is invisible (the trunk axis sits midway between cell centres on
every even grid); the along-needle 50 m length becomes resolvable from grid
about 60 and enters the weight matrix as a genuine z-average.  The feedback
force is a diagnostic construct, not a validated physical mechanism; no claim
is made that the atmosphere contains such needles.

**Aperture weight matrix (brick 2).**  The aperture is no longer
metadata: each needle reads the field through its own cylindrical aperture
(radius ``r_n`` = pi/1200 of the torus, length ``L_n`` = pi/30), discretised
as a weight matrix ``W_ap`` (rows = needles, columns = cells).  The measure
is built from the repository's own trilinear sampler only: the disk is cut
into ``n_r`` equal-area rings sampled at the equal-area midpoint radii
``r_i = r_n*sqrt((i+1/2)/n_r)``, each ring carries ``n_a`` half-offset
azimuthal midpoints (first moments vanish by symmetry), and the length is cut
into ``n_z`` midpoint slabs; every quadrature point carries weight
``1/(n_r n_a n_z)``.  Verified properties (tests): weights sum to 1,
constants and linear fields read exactly the axis value, and the disk moments
match the continuum disk (mean x^2 = r_n^2/4 exactly for n_a >= 3).
"""
from __future__ import annotations

import math
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
import scipy.sparse as sp

# folder layout: sibling modules live in tasks/<name>/<name>.py
import sys as _sys
from pathlib import Path as _Path
for _sib in sorted(_Path(__file__).resolve().parent.parent.glob("*/")):
    if (_sib / (_sib.name + ".py")).is_file() and str(_sib) not in _sys.path:
        _sys.path.append(str(_sib))
from atmospheric_fv import AtmosphericFiniteVolume

NEEDLE_TORUS_RADIUS = math.pi / 1200.0
NEEDLE_TORUS_LENGTH = math.pi / 30.0

# Default aperture quadrature: rings x azimuths x length slabs.
APERTURE_NR = 3
APERTURE_NA = 6
APERTURE_NZ = 4


def aperture_quadrature(radius_m: float, length_m: float,
                        n_r: int = APERTURE_NR, n_a: int = APERTURE_NA,
                        n_z: int = APERTURE_NZ) -> Tuple[np.ndarray, np.ndarray]:
    """Offsets and weights of one needle's aperture volume (metres).

    The aperture of one needle is the cylinder the owner specified: radius
    ``radius_m`` (thickness pi/1200 of the torus) and height ``length_m``
    (pi/30), standing on the trunk.  Its measure is discretised with
    arithmetic only (no imported formula):

    - ``n_r`` equal-area rings; ring ``i`` at the equal-area midpoint radius
      ``r_i = radius_m * sqrt((i + 1/2) / n_r)`` (exact in the area
      coordinate ``s = r^2 / R^2``, so disk moments of degree 2 are exact);
    - ``n_a`` azimuthal midpoints ``theta_j = 2*pi*(j + 1/2) / n_a`` per ring
      (half-offset angles, so the first moments vanish by symmetry);
    - ``n_z`` midpoint slabs along the length ``dz_k = length_m *
      ((k + 1/2)/n_z - 1/2)`` relative to the needle midpoint;
    - weight ``1/(n_r*n_a*n_z)`` per point.

    Returns ``(offsets (M, 3) as [dx, dy, dz], weights (M,))`` with
    ``weights.sum() == 1``.
    """
    if min(n_r, n_a, n_z) < 1:
        raise ValueError("aperture quadrature needs n_r, n_a, n_z >= 1")
    offs: List[List[float]] = []
    for i in range(int(n_r)):
        r = radius_m * math.sqrt((i + 0.5) / n_r)
        for j in range(int(n_a)):
            th = 2.0 * math.pi * (j + 0.5) / n_a
            for k in range(int(n_z)):
                dz = length_m * ((k + 0.5) / n_z - 0.5)
                offs.append([r * math.cos(th), r * math.sin(th), dz])
    offsets = np.asarray(offs, dtype=float).reshape(-1, 3)
    weights = np.full(len(offsets), 1.0 / len(offsets))
    return offsets, weights


def _trilinear_weights(x: np.ndarray, y: np.ndarray, z: np.ndarray,
                       px: float, py: float, pz: float) -> Tuple[List[int], List[float]]:
    """The eight trilinear weights of one point on the cell-centre grid.

    Same convention as ``forward_operator.sample_trilinear`` (cell centres,
    uniform spacing); points outside the domain clamp to the boundary cell.
    """
    nx, ny, nz = len(x), len(y), len(z)
    pxc = float(np.clip(px, x[0], x[-1]))
    pyc = float(np.clip(py, y[0], y[-1]))
    pzc = float(np.clip(pz, z[0], z[-1]))
    fx = (pxc - x[0]) / (x[1] - x[0])
    fy = (pyc - y[0]) / (y[1] - y[0])
    fz = (pzc - z[0]) / (z[1] - z[0])
    i0 = int(np.clip(np.floor(fx), 0, nx - 2))
    j0 = int(np.clip(np.floor(fy), 0, ny - 2))
    k0 = int(np.clip(np.floor(fz), 0, nz - 2))
    wx, wy, wz = fx - i0, fy - j0, fz - k0
    idx: List[int] = []
    w: List[float] = []
    for di, a in ((0, 1.0 - wx), (1, wx)):
        for dj, b in ((0, 1.0 - wy), (1, wy)):
            for dk, c in ((0, 1.0 - wz), (1, wz)):
                ii = min(i0 + di, nx - 1)
                jj = min(j0 + dj, ny - 1)
                kk = min(k0 + dk, nz - 1)
                idx.append((ii * ny + jj) * nz + kk)
                w.append(a * b * c)
    return idx, w


class NeedleSet:
    """The needle antenna lattice on the trunk of the model vortex."""

    def __init__(self, sim: AtmosphericFiniteVolume,
                 axis_xy: Optional[Tuple[float, float]] = None,
                 count: Optional[int] = None,
                 radius_m: Optional[float] = None,
                 length_m: Optional[float] = None):
        c = sim.config
        self.sim = sim
        self.lx = float(c["lx_m"])
        self.ly = float(c["ly_m"])
        self.lz = float(c["lz_m"])
        # The declared torus numbers, mapped to SI by the domain size.  The
        # keyword overrides exist for the brick-3 derivation/audit runner,
        # which sweeps candidate needle lattices against the same grids; the
        # defaults are exactly the owner's committed constants, so every
        # brick-1/2 result is unchanged bit for bit.
        self.radius_m = (self.lx * NEEDLE_TORUS_RADIUS / (2.0 * math.pi)
                         if radius_m is None else float(radius_m))
        self.length_m = (self.lz * NEEDLE_TORUS_LENGTH / (2.0 * math.pi)
                         if length_m is None else float(length_m))
        self.count = (int(round(2.0 * math.pi / NEEDLE_TORUS_LENGTH))
                      if count is None else int(count))
        # The trunk axis is the model frame origin (the observed anchor).
        self.axis_xy = (0.0, 0.0) if axis_xy is None else tuple(axis_xy)
        self.z_points = (np.arange(self.count) + 0.5) * self.length_m
        self.points = np.column_stack([
            np.full(self.count, self.axis_xy[0]),
            np.full(self.count, self.axis_xy[1]),
            self.z_points,
        ])
        self.x, self.y, self.z = sim.x, sim.y, sim.z
        self.shape = (int(c["nx"]), int(c["ny"]), int(c["nz"]))
        self.ncells = int(np.prod(self.shape))
        self._H: Optional[sp.csr_matrix] = None
        self._W: Dict[Tuple[int, int, int], sp.csr_matrix] = {}

    # ------------------------------------------------------------ sampling
    def sample_matrix(self) -> sp.csr_matrix:
        """Sparse observation matrix H: (count, ncells), trilinear weights."""
        if self._H is not None:
            return self._H
        rows: List[int] = []
        cols: List[int] = []
        vals: List[float] = []
        for i, (px, py, pz) in enumerate(self.points):
            idx, w = _trilinear_weights(self.x, self.y, self.z, px, py, pz)
            for c, ww in zip(idx, w):
                rows.append(i)
                cols.append(c)
                vals.append(ww)
        H = sp.csr_matrix((vals, (rows, cols)), shape=(self.count, self.ncells))
        H.sum_duplicates()
        self._H = H
        return H

    # ------------------------------------------------------ aperture matrix
    def aperture_weight_matrix(self, n_r: int = APERTURE_NR,
                               n_a: int = APERTURE_NA,
                               n_z: int = APERTURE_NZ) -> sp.csr_matrix:
        """Aperture weight matrix W_ap: (count, ncells), rows sum to 1.

        Row ``i`` is the average of the repository's trilinear samplers over
        the quadrature points of needle ``i``'s cylindrical aperture (radius
        ``self.radius_m``, length ``self.length_m`` centred on the needle's
        midpoint).  ``n_z=1`` reduces the measure to the mid-height disk;
        the point sampler ``sample_matrix`` is the zero-aperture limit.
        Quadrature points below the first or above the last cell centre clamp
        to the boundary interval -- the repository sampler's own edge rule,
        identical to the point readout of the ground/top needles.
        """
        key = (int(n_r), int(n_a), int(n_z))
        if key in self._W:
            return self._W[key]
        offsets, wq = aperture_quadrature(self.radius_m, self.length_m, *key)
        rows: List[int] = []
        cols: List[int] = []
        vals: List[float] = []
        for i, (px, py, pz) in enumerate(self.points):
            for (ox, oy, oz), wq1 in zip(offsets, wq):
                idx, w = _trilinear_weights(self.x, self.y, self.z,
                                            px + ox, py + oy, pz + oz)
                for c, ww in zip(idx, w):
                    rows.append(i)
                    cols.append(c)
                    vals.append(wq1 * ww)
        W = sp.csr_matrix((vals, (rows, cols)), shape=(self.count, self.ncells))
        W.sum_duplicates()
        self._W[key] = W
        return W

    def aperture_meta(self, n_r: int = APERTURE_NR, n_a: int = APERTURE_NA,
                      n_z: int = APERTURE_NZ) -> Dict[str, Any]:
        """Provenance of the aperture weight matrix (for the run JSON)."""
        W = self.aperture_weight_matrix(n_r, n_a, n_z)
        row_sums = np.asarray(W.sum(axis=1)).ravel()
        return {
            "quadrature": {"rings": int(n_r), "azimuths": int(n_a),
                           "length_slabs": int(n_z)},
            "points_per_needle": int(n_r * n_a * n_z),
            "matrix_shape": list(W.shape),
            "matrix_nnz": int(W.nnz),
            "row_sum_max_error": float(np.max(np.abs(row_sums - 1.0))),
            "radius_m": self.radius_m,
            "length_m": self.length_m,
        }

    def signals(self, fields: Dict[str, np.ndarray],
                aperture: bool = True) -> Dict[str, np.ndarray]:
        """Needle readout of the named cell fields (each (nx, ny, nz)).

        ``aperture=True`` (default) reads through the aperture weight matrix
        ``W_ap``; ``aperture=False`` is the zero-aperture point readout
        ``H`` (the committed v1 convention).
        """
        M = self.aperture_weight_matrix() if aperture else self.sample_matrix()
        out = {}
        for name, f in fields.items():
            out[name] = M @ f.reshape(-1)
        return out

    # -------------------------------------------------------------- trunk
    def core_positions(self, wz: np.ndarray,
                       window_factor: float = 2.0) -> np.ndarray:
        """Vorticity-weighted core centroid per needle (grid-resolved window).

        The window is ``window_factor * dx`` around the axis at the nearest
        z level -- the smallest grid-resolved aperture.  Returns (count, 2)
        model-frame metres; NaN where the window carries no signed
        vorticity.
        """
        dx = float(self.x[1] - self.x[0])
        win = window_factor * dx
        ax, ay = self.axis_xy
        out = np.full((self.count, 2), np.nan)
        nx, ny, nz = self.shape
        for i, pz in enumerate(self.z_points):
            k = int(np.clip(np.searchsorted(self.z, pz), 0, nz - 1))
            sel = ((np.abs(self.x - ax) <= win) & (np.abs(self.y - ay) <= win))
            W = wz[:, :, k][sel]
            if not np.any(np.isfinite(W)) or float(np.sum(np.abs(W))) < 1e-30:
                continue
            X = np.broadcast_to(self.x[:, None], (nx, ny))[sel]
            Y = np.broadcast_to(self.y[None, :], (nx, ny))[sel]
            wsum = float(np.sum(W))
            if abs(wsum) < 1e-30:
                continue
            out[i, 0] = float(np.sum(W * X) / wsum)
            out[i, 1] = float(np.sum(W * Y) / wsum)
        return out

    def trunk(self, wz: np.ndarray) -> Dict[str, Any]:
        """The full trunk structure from the needle core positions."""
        cores = self.core_positions(wz)
        ok = np.isfinite(cores[:, 0])
        if int(ok.sum()) < 2:
            return {"needles_with_core": int(ok.sum()), "tilt_deg": None,
                    "wander_max_m": None, "centerline": cores.tolist()}
        ax, ay = self.axis_xy
        radial = np.hypot(cores[ok, 0] - ax, cores[ok, 1] - ay)
        bottom, top = cores[ok][0], cores[ok][-1]
        dz = self.z_points[ok][-1] - self.z_points[ok][0]
        tilt = math.degrees(math.atan2(math.hypot(top[0] - bottom[0],
                                                  top[1] - bottom[1]), dz)) if dz > 0 else None
        return {
            "needles_with_core": int(ok.sum()),
            "tilt_deg": tilt,
            "wander_max_m": float(np.max(radial)),
            "wander_mean_m": float(np.mean(radial)),
            "centerline": cores.tolist(),
            "z_points_m": self.z_points.tolist(),
            "axis_xy_m": [ax, ay],
        }

    # ------------------------------------------------------ antenna matrix
    def state_sampler(self, nvars: int, aperture: bool = True) -> sp.csr_matrix:
        """H_state: (3*count, nvars*ncells) momentum readout on the state layout.

        The state is variable-major (var*N + cell), the same layout the
        lattice matrix uses; rows 0..2 read the momentum density
        components (the sampler returns momentum, so the caller divides by
        density when it wants velocity).  ``aperture=True`` (default) reads
        through the aperture weight matrix, ``False`` through the point
        sampler.
        """
        M = self.aperture_weight_matrix() if aperture else self.sample_matrix()
        n = self.ncells
        return sp.vstack([_var_block(M, var, n, nvars) for var in (1, 2, 3)],
                         format="csr")

    def antenna_gain(self, A: sp.csr_matrix, nvars: int,
                     aperture: bool = True) -> np.ndarray:
        """G = H_state A H_state^T -- the needle-signal propagator (dense)."""
        Hs = self.state_sampler(nvars, aperture)
        return np.asarray((Hs @ A @ Hs.T).todense())

    # ------------------------------------------------------------ feedback
    def feedback_force(self, wz: np.ndarray, gain: float,
                       window_factor: float = 2.0) -> np.ndarray:
        """The antenna recentring body force on momentum density [N m^-3].

        For each needle the vorticity centroid displacement from the axis is
        opposed by a force spread over the grid-resolved window:

            F = -gain * displacement * rho * |wz| / (sum |wz|)

        so the force vanishes on the axis and grows with the wander.  This is
        the owner's stabilisation idea as an explicit invented closure; it is
        a diagnostic, not part of the verified dynamics.
        """
        rho, u, p, T = self.sim.primitive()
        cores = self.core_positions(wz, window_factor)
        dx = float(self.x[1] - self.x[0])
        win = window_factor * dx
        nx, ny, nz = self.shape
        force = np.zeros((3, nx, ny, nz))
        ax, ay = self.axis_xy
        for i, pz in enumerate(self.z_points):
            if not np.isfinite(cores[i, 0]):
                continue
            k = int(np.clip(np.searchsorted(self.z, pz), 0, nz - 1))
            disp = (cores[i, 0] - ax, cores[i, 1] - ay)
            sel = ((np.abs(self.x - ax) <= win) & (np.abs(self.y - ay) <= win))
            W = np.abs(wz[:, :, k])
            wsum = float(np.sum(W[sel]))
            if wsum < 1e-30:
                continue
            weight = np.zeros((nx, ny))
            weight[sel] = W[sel] / wsum
            force[0, :, :, k] += -gain * disp[0] * weight * rho[:, :, k]
            force[1, :, :, k] += -gain * disp[1] * weight * rho[:, :, k]
        return force


def _var_block(H: sp.csr_matrix, var: int, n: int, nvars: int) -> sp.csr_matrix:
    """Place H on the ``var`` variable block of the variable-major layout."""
    cols = var * n + H.indices
    return sp.csr_matrix((H.data, cols, H.indptr), shape=(H.shape[0], nvars * n))
