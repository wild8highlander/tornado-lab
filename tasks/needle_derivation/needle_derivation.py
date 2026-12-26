"""Brick 3: the analytic derivation of the needle constants and the inevitability audit.

Brick 1 placed the needle lattice on the trunk; brick 2 put the aperture
into the weight matrix.  Both took the owner's two torus numbers
(``pi/1200``, ``pi/30``) as given.  Brick 3 answers the owner's demand that
the numbers not be arbitrary: it rebuilds the needle weight matrix in
**closed form** over the repository's own trilinear sampler, proves the
structure the closed form forces, and audits the two constants against
every condition the machinery (matrix, grids, full functions) actually
imposes.  Everything here is derived arithmetic over committed objects;
no formula is imported and no number is tuned.

What the closed form proves (the theorems, each verified in tests):

1. **Exact tiling.**  "Needles along the whole trunk" means the lattice
   tiles the ``2*pi`` trunk exactly: ``N * ell = 2*pi`` with integer ``N``.
   The SI length is then ``lz/N`` -- the needle count and the length are
   the *same* choice; ``pi/30`` is forced by ``N = 60`` and conversely.

2. **Switch-on lock.**  With exact tiling the needle body's footprint in
   axial cells at rung ``n`` is exactly ``n/N``.  The rung where the body
   spans exactly one cell is ``n* = N`` -- an identity, not a coincidence.
   On the committed doubling ladder {24, 48, 96} the owner's ladder
   48->96 is the only rung pair that brackets the lock ``n* = 60``.

3. **Aperture invisibility (exact).**  On even grids the trunk axis sits
   at the centre of an interpolation brick, and any disk of radius below
   half the cell, sampled by the half-offset equal-area quadrature inside
   that brick, reads every trilinear field *exactly* as the axis point:
   the disk part of the aperture weight matrix is the point sampler
   identically, and the radius drops out of the matrix.  What remains is
   the exact z-average over the needle span -- computed here in closed
   form from the antiderivative of the sampler's clamped tent weight
   (no quadrature).  On the committed ladder the whole aperture signal
   is therefore the closed-form ``lz/N`` body average; the radius enters
   nothing measurable (it sits a factor 12.5 below the invisibility
   threshold at the finest rung: dx(96)/2 = 31.25 m vs 2.5 m).

4. **Point probe vs antenna (the exact switch-on).**  The closed-form row
   integrates the repository's trilinear *interpolant* over the span.  A
   needle whose span contains no interpolation kink (cell centre) reads
   the interpolant at its midpoint **exactly** -- it is a point probe, on
   every field, to machine precision.  A needle whose span crosses a kink
   is a genuine span average.  The fraction of needles acting as true
   antennas therefore equals the footprint ``n/N`` (capped at 1): the
   switch-on grid ``n* = N`` of theorem 2 is exactly where the array
   turns from point probes into an antenna lattice.

5. **Null mode (continuous antenna).**  The *continuous* span average of
   length ``lz/N`` has axial response ``sinc(m*pi/N)`` with exact nulls at
   ``m = N`` and multiples -- the design filter of the needle as an
   antenna integrating the field.  Through the discrete sampler the
   readout converges to this filter at second order in ``m*pi/n`` for
   trunk-resolved modes; the null mode ``m = N = 60`` itself is beyond
   the Nyquist of every committed rung (``60 > 48``), so the committed
   grids cannot carry it and the audit measures the sampled deviation on
   a fine synthetic grid instead of hiding it.

6. **Conditioning band.**  The needle Gram ``S = W W^T`` of the closed
   form is full rank exactly while ``N <= nz``; past that the lattice
   over-resolves the rung (designed for an antenna layer).  Within the
   band the condition number measures needle separation per rung.
   ``N = 60`` is inside the band on rung 96 and deliberately over-resolves
   rungs 24/48.

The audit verdict, stated honestly in the driver output: the two owner
constants contain exactly **two independent design degrees of freedom**
(the needle count ``N = 60`` and the radius-to-length ratio ``1/20``);
every other number -- ``pi/30``, ``pi/1200``, ``lz/60``, ``lx/2400``,
``dx(96)/25``, ``dz(60)/20``, the footprints 0.8/1.6, the switch-on
grid 60 -- is an analytic consequence verified to machine precision by
this module.  The audit also reports, and rejects, the natural candidate
postulates (axial Nyquist, invisibility threshold) with their computed
answers, so nothing is hidden.
"""
from __future__ import annotations

import math
from typing import Any, Dict, Iterable, List, Optional, Tuple

import numpy as np
import scipy.sparse as sp

# folder layout: sibling modules live in tasks/<name>/<name>.py
import sys as _sys
from pathlib import Path as _Path
for _sib in sorted(_Path(__file__).resolve().parent.parent.glob("*/")):
    if (_sib / (_sib.name + ".py")).is_file() and str(_sib) not in _sys.path:
        _sys.path.append(str(_sib))
from needles import _trilinear_weights

TWO_PI = 2.0 * math.pi


# ----------------------------------------------------------- identities
def tiling_count(ell_torus: float) -> float:
    """N = 2*pi/ell: the exact-tiling count of the trunk (torus units)."""
    if ell_torus <= 0:
        raise ValueError("needle length must be positive")
    return TWO_PI / float(ell_torus)


def si_length(lz_m: float, count: int) -> float:
    """Exact-tiling SI length: ``lz/N`` -- the identity ``ell_SI * N = lz``."""
    if count <= 0:
        raise ValueError("needle count must be a positive integer")
    return float(lz_m) / int(count)


def axial_footprint(count: int, grid: int) -> float:
    """Needle-body footprint in axial cells at rung ``grid``: exactly ``n/N``."""
    return float(grid) / int(count)


def switch_on_grid(count: int) -> int:
    """The rung where the needle body spans exactly one axial cell: ``n* = N``."""
    return int(count)


def torus_aspect() -> float:
    """Length-to-radius ratio of the owner's needle on the torus: exactly 40."""
    return (math.pi / 30.0) / (math.pi / 1200.0)


def radius_identity_checks(lx_m: float, lz_m: float) -> Dict[str, float]:
    """The exact grid-algebra identities of the owner's aperture radius.

    Returns the three ratios that must all be exact integers/halves on the
    committed geometry: radius / dx(96) = 1/25, radius / dz(60) = 1/20 and
    radius / (dx(48)) = 1/50 (diameter 5 m = dx(48)/25).
    """
    radius = lx_m * (math.pi / 1200.0) / TWO_PI
    dx96 = lx_m / 96.0
    dz60 = lz_m / 60.0
    dx48 = lx_m / 48.0
    return {
        "radius_m": radius,
        "radius_over_dx96": radius / dx96,
        "radius_over_dz60": radius / dz60,
        "radius_over_dx48": radius / dx48,
        "diameter_over_dx48": 2.0 * radius / dx48,
    }


# ------------------------------------------- closed-form sampler weights
def _tent_antiderivative(zc: float, dz: float, p: float) -> float:
    """``F(p) = int_{-inf}^{p} max(0, 1 - |z - zc|/dz) dz``, closed form.

    The antiderivative of the trilinear sampler's interior z-weight (a tent
    of half-width ``dz`` centred on the cell centre ``zc``):
    zero left of the support, the rising parabola up to the centre,
    ``dz/2 + d - d^2/(2 dz)`` above it, the flat ``dz`` past the support.
    """
    d = p - zc
    if d <= -dz:
        return 0.0
    if d >= dz:
        return dz
    if d <= 0.0:
        return (d + dz) ** 2 / (2.0 * dz)
    return dz / 2.0 + d - d * d / (2.0 * dz)


def z_profile_weights(z_centres: np.ndarray, mid: float,
                      length: float) -> np.ndarray:
    """Exact average of the sampler's z-weights over one needle span.

    ``w_j = (1/length) * int_{mid-length/2}^{mid+length/2} T_j(p) dp`` with
    ``T_j`` the repository sampler's z-weight of cell ``j``: the clamped
    tent (full weight on cell 0 below ``z[0]``, on the top cell above
    ``z[-1]``).  Closed form via the tent antiderivative; no quadrature;
    the weights sum to 1 by construction.  Ground/top needles pick up the
    clamp mass exactly -- the same edge rule the point sampler applies.
    """
    z = np.asarray(z_centres, dtype=float)
    nz = int(len(z))
    dz = float(z[1] - z[0])
    lo, hi = float(z[0]), float(z[-1])
    a, b = float(mid) - 0.5 * float(length), float(mid) + 0.5 * float(length)
    if length <= 0:
        raise ValueError("needle length must be positive")
    w = np.zeros(nz)
    below = min(b, lo) - a
    if below > 0.0:
        w[0] += below
    above = b - max(a, hi)
    if above > 0.0:
        w[-1] += above
    ai, bi = max(a, lo), min(b, hi)
    if bi > ai:
        for j in range(nz):
            val = (_tent_antiderivative(z[j], dz, bi)
                   - _tent_antiderivative(z[j], dz, ai))
            if val != 0.0:
                w[j] += val
    return w / float(length)


def needle_z_profiles(z_centres: np.ndarray, count: int,
                      length_m: Optional[float] = None) -> np.ndarray:
    """All needle z-weight profiles for an exact-tiling lattice: (count, nz)."""
    z = np.asarray(z_centres, dtype=float)
    lz = float(z[-1] - z[0]) + float(z[1] - z[0])
    ell = float(lz / count if length_m is None else length_m)
    mids = (np.arange(int(count)) + 0.5) * ell
    return np.stack([z_profile_weights(z, m, ell) for m in mids])


def analytic_aperture_matrix(x: np.ndarray, y: np.ndarray, z: np.ndarray,
                             count: int, length_m: float,
                             axis_xy: Tuple[float, float] = (0.0, 0.0)
                             ) -> sp.csr_matrix:
    """The exact closed-form aperture weight matrix (count, ncells).

    By the exact-invisibility theorem (even grids, radius below half the
    cell) the disk part of the aperture is the point sampler identically,
    so the row is the outer product of the repository's own (x, y) trilinear
    weights at the axis point and the closed-form z-profile weights of the
    needle span.  Rows sum to 1; constants and linear fields read exactly
    the axis value (interior needles).  This is the exact object the brick-2
    quadrature matrix approximates.
    """
    nx, ny, nz = int(len(x)), int(len(y)), int(len(z))
    zprof = needle_z_profiles(z, count, length_m)
    ax, ay = float(axis_xy[0]), float(axis_xy[1])
    rows: List[int] = []
    cols: List[int] = []
    vals: List[float] = []
    ell = float(length_m)
    for i in range(int(count)):
        mid = (i + 0.5) * ell
        idx, wts = _trilinear_weights(x, y, z, ax, ay, mid)
        # Collapse the sampler's own z tent: group the 8 point weights by
        # their (ii, jj) column pair, keeping the exact (x, y) weights.
        xy: Dict[Tuple[int, int], float] = {}
        for c, w in zip(idx, wts):
            kk = c % nz
            ij = (c - kk) // nz
            jj = ij % ny
            ii = ij // ny
            xy[(int(ii), int(jj))] = xy.get((int(ii), int(jj)), 0.0) + float(w)
        zw = zprof[i]
        for (ii, jj), w_xy in xy.items():
            for k in range(nz):
                wv = w_xy * zw[k]
                if wv != 0.0:
                    rows.append(i)
                    cols.append((ii * ny + jj) * nz + k)
                    vals.append(wv)
    W = sp.csr_matrix((vals, (rows, cols)),
                      shape=(int(count), nx * ny * nz))
    W.sum_duplicates()
    return W


# --------------------------------------------------- axial transfer / null mode
def needle_transfer(m: int, count: int) -> float:
    """Continuous span-average response ``sinc(m*pi/N)`` of the antenna.

    This is the design filter of the needle as a *continuous* integrator
    of length ``lz/N``: exact nulls at ``m = N`` and every multiple.  The
    sampled readout through the repository's trilinear interpolant
    converges to it at second order in ``m*pi/n`` for trunk-resolved
    modes (audited in the runner); the null mode itself is beyond the
    committed rungs' Nyquist and cannot appear there.
    """
    x = float(m) * math.pi / float(count)
    if abs(x) < 1e-300:
        return 1.0
    return math.sin(x) / x


def span_kink_fraction(z_centres: np.ndarray, count: int,
                       length_m: Optional[float] = None) -> Dict[str, Any]:
    """Fraction of interior needles whose span crosses an interpolation kink.

    A needle with no cell centre strictly inside its span reads the
    interpolant at its midpoint exactly (point probe); a needle with a
    kink inside is a genuine span average.  The fraction is the exact
    computable switch-on measure; it equals the footprint ``n/N`` capped
    at 1, up to integer rounding at the array edges.
    """
    z = np.asarray(z_centres, dtype=float)
    dz = float(z[1] - z[0])
    lz = float(z[-1] - z[0]) + dz
    ell = float(lz / count if length_m is None else length_m)
    mids = (np.arange(int(count)) + 0.5) * ell
    interior = range(1, int(count) - 1)
    crossing = 0
    for k in interior:
        if np.any(np.abs(z - mids[k]) < 0.5 * ell):
            crossing += 1
    total = int(count) - 2
    return {
        "interior_needles": total,
        "antenna_needles": crossing,
        "point_probe_needles": total - crossing,
        "antenna_fraction": crossing / total if total else float("nan"),
        "footprint_cells": float(len(z)) / int(count),
    }


# ------------------------------------------------------------ Gram conditioning
def axial_gram_condition(z_centres: np.ndarray, count: int,
                         length_m: Optional[float] = None) -> float:
    """Condition number of the needle Gram ``S = W W^T`` (z-profile rows)."""
    z = np.asarray(z_centres, dtype=float)
    prof = needle_z_profiles(z, count, length_m)
    if int(count) < 2:
        return float("inf")
    s = prof @ prof.T
    eig = np.linalg.eigvalsh(s)
    lo = float(eig.min())
    if lo <= 0.0:
        return float("inf")
    return float(eig.max() / lo)


def conditioning_sweep(z_centres: np.ndarray,
                       counts: Iterable[int],
                       length_rule: str = "tiling") -> Dict[str, Any]:
    """Gram condition number over a sweep of candidate needle counts.

    ``length_rule="tiling"`` gives each candidate the exact-tiling length
    ``lz/N`` (the design rule under audit).  The Gram ``S = W W^T`` of the
    z-profile rows is full rank only while ``N <= nz`` (the rows live on the
    ``nz`` axial cell weights), so counts past ``full_rank_limit`` are
    reported as infinite: the lattice over-resolves the grid there, which
    is a designed property of an antenna layer, not a defect.  Within the
    full-rank band the curve still measures how separated the needles are
    on this grid; ``redundancy_onset_count`` is the smallest count whose
    Gram condition passes ``1e12``.
    """
    z = np.asarray(z_centres, dtype=float)
    curve = []
    for c in counts:
        kappa = axial_gram_condition(z, int(c))
        curve.append({"count": int(c), "gram_condition": kappa})
    onset = None
    for node in curve:
        if np.isfinite(node["gram_condition"]) and node["gram_condition"] > 1e12:
            onset = node["count"]
            break
    return {"curve": curve, "full_rank_limit": int(len(z)),
            "redundancy_onset_count": onset}


# --------------------------------------------------- trunk reconstruction
def reconstruction_error(z_centres: np.ndarray, axial_field: np.ndarray,
                         count: int, fine: int = 8,
                         length_m: Optional[float] = None) -> float:
    """Relative L2 error of the trunk axial profile from N boxcar needles.

    The truth is the tent interpolation of the cell-centre profile; the
    reconstruction linearly interpolates the needle boxcar readouts.  The
    comparison window shrinks by one needle length at each end (the
    boundary needles carry the clamp edge rule, measured separately).
    """
    z = np.asarray(z_centres, dtype=float)
    f = np.asarray(axial_field, dtype=float)
    nz = int(len(z))
    dz = float(z[1] - z[0])
    lz = float(z[-1] - z[0]) + dz
    ell = float(lz / count if length_m is None else length_m)
    z_fine = np.linspace(float(z[0]), float(z[-1]), int(nz * fine))
    f_true = np.interp(z_fine, z, f)
    prof = needle_z_profiles(z, count, ell)
    mids = (np.arange(int(count)) + 0.5) * ell
    signals = prof @ f
    f_rec = np.interp(z_fine, mids, signals)
    margin = ell
    sel = (z_fine >= float(z[0]) + margin) & (z_fine <= float(z[-1]) - margin)
    denom = float(np.sqrt(np.mean(f_true[sel] ** 2)))
    if denom <= 0.0:
        return float("inf")
    return float(np.sqrt(np.mean((f_rec[sel] - f_true[sel]) ** 2)) / denom)


# ------------------------------------------------------- axial mode content
def axial_mode_content(axial_field: np.ndarray,
                       threshold: float = 1e-3) -> Dict[str, Any]:
    """Torus-mode content of one axial trunk profile (cell-centre samples).

    The cell centres sample the ``2*pi`` trunk uniformly, so the rFFT of
    the mean-removed profile is the torus-mode spectrum.  Reports the
    highest mode above ``threshold`` (relative to the max modal amplitude)
    and the top modes -- this is the computed trunk axial content the null
    mode must stay clear of.
    """
    f = np.asarray(axial_field, dtype=float)
    f = f - float(np.mean(f))
    amp = np.abs(np.fft.rfft(f))
    top = float(amp.max())
    if top <= 0.0:
        return {"m_max_threshold": 0, "top_modes": [], "threshold": threshold}
    rel = amp / top
    m_max = int(np.max(np.nonzero(rel >= threshold)[0]))
    order = np.argsort(amp)[::-1][:8]
    return {
        "m_max_threshold": m_max,
        "threshold": float(threshold),
        "top_modes": [{"m": int(m), "relative_amplitude": float(rel[m])}
                      for m in order],
    }


# ---------------------------------------------------------- transversality
def midpoint_coincidence(count: int, rung: int) -> bool:
    """True iff some needle midpoint lands on a cell centre at ``rung``.

    Needle midpoints sit at ``z = (2k+1) lz/(2N)``, cell centres at
    ``z = (2j+1) lz/(2n)``; a coincidence is the Diophantine condition
    ``N(2j+1) = n(2k+1)``, which holds iff after dividing out gcd(N, n)
    both quotients are odd.
    """
    g = math.gcd(int(count), int(rung))
    return (int(count) // g) % 2 == 1 and (int(rung) // g) % 2 == 1


def boundary_coincidence_gcd(count: int, rung: int) -> int:
    """gcd(N, n): needle *boundaries* hit cell boundaries iff this exceeds 1."""
    return math.gcd(int(count), int(rung))


def transversality_report(count: int,
                          rungs: Iterable[int] = (24, 48, 96)) -> Dict[str, Any]:
    """Midpoint/boundary transversality of one needle count on the ladder."""
    per_rung = []
    for n in rungs:
        per_rung.append({
            "rung": int(n),
            "midpoint_on_cell_centre": bool(midpoint_coincidence(count, n)),
            "boundary_gcd": int(boundary_coincidence_gcd(count, n)),
            "footprint_cells": float(n) / int(count),
        })
    return {
        "count": int(count),
        "per_rung": per_rung,
        "midpoint_transversal_all": not any(p["midpoint_on_cell_centre"]
                                            for p in per_rung),
    }


def admissible_counts(rungs: Iterable[int] = (24, 48, 96),
                      lo: int = 25, hi: int = 95) -> List[int]:
    """Counts whose switch-on lock ``n* = N`` lies strictly inside the
    committed ladder and whose midpoints stay transversal on every rung."""
    out = []
    for c in range(int(lo), int(hi) + 1):
        rep = transversality_report(c, rungs)
        if rep["midpoint_transversal_all"]:
            out.append(c)
    return out
