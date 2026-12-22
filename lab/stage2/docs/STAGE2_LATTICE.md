# Stage 8 — the lattice matrix (experimental)

> **Two-stage system note:** this brick is **Stage 2, section 2.2** of the unified laboratory (`lab/stage2/STAGE2_REPORT.md`). It was formerly tracked as the standalone working stage "Stage 8 (lattice)"; the numbering here is kept for provenance only.

**Status: experimental, 2026-12-22.** This stage invents a matrix object that
does not exist in the literature because it is specific to this repository's
lattice: the cell-centred `(nx, ny, nz)` finite-volume grid of
`lab/core/atmospheric_fv.py` with its shear-aware Rusanov flux, its split
viscous/Fourier closures, its well-balanced gravity, its optional Coriolis
term and its upwind vapour tracer.

## 1. The two layers

**The lattice** (exact, linear).  Cells are the nodes; faces are the edges.
Every face carries a state pair `(q_L, q_R)` and a flux.  The lattice records
which cell (or constant ambient state) is on each side and which faces are
replaced by the repository's explicit wall flux `[0, 0, 0, w, 0]`.

**The bricks** (nonlinear, analytic).  For every face the flux is
differentiated exactly with respect to its two states:

- the one-dimensional Euler flux Jacobian `dF/dq`, derived from the
  repository's own flux;
- the shear-aware Rusanov jump Jacobian, including the background subtraction
  and the energy-row replacement of `atmospheric_fv.rhs`;
- the Rusanov speed subgradient (the speed is a max);
- the explicit wall-flux Jacobian;
- the viscous lattice bricks `D_a A_a G_b` from the same `np.gradient`
  coefficients and face averages the solver uses, with the wall shear rows;
- the frozen-LES viscosity weighting;
- the gravity, Coriolis and vapour-tracer blocks.

The result is the semi-discrete Jacobian `A(q)` of the repository's
right-hand side, assembled as a block sparse matrix.

## 2. What is verified today

| Check | Status |
|---|---|
| Lattice topology (cells, faces, periodic/wall modes) | exact, tested |
| Per-face Rusanov Jacobian vs finite differences | agrees to the subgradient tolerance |
| Inviscid mass and momentum rows vs `rhs` directional derivative | agrees to 1e-3 relative |
| Coriolis block skew-symmetry | exact, tested |
| Characteristic boundary rejection | tested |

## 3. What is experimental

- **Energy row of the inviscid block.**  The directional check against `rhs`
  shows a residual of about 0.01 (against a row norm of 0.03) concentrated at
  a few cells.  The likely cause is the Rusanov speed max: the analytic
  derivative uses the subgradient of the side that attains the max, while a
  central finite difference crosses the kink.  A smooth-max or tie-averaged
  subgradient is the next brick.
- **Viscous block.**  Assembled from the same bricks but not yet validated by
  a directional check; the LES part is a frozen-coefficient linearisation.
- **Tracer block.**  Assembled for periodic lateral boundaries and wall
  faces; not yet validated end-to-end.
- **Open characteristic boundary.**  Not part of the exact matrix; the
  lattice rejects it explicitly.  It is a separate frozen block.

## 4. Scope rule

No formula is imported: every entry is a derivative of a relation that already
exists in `lab/core/atmospheric_fv.py` or `lab/unified/moisture.py`.

## 5. Reproduction

```bash
cd lab
python -m pytest tests/test_lattice.py -q
python stage2/run_lattice.py          # if the driver is present
```
