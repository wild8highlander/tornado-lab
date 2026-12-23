# Stage 8 — the lattice matrix (verified)

> **Two-stage system note:** this brick is **Stage 2, section 2.2** of the unified laboratory (`lab/stage2/STAGE2_REPORT.md`). It was formerly tracked as the standalone working stage "Stage 8 (lattice)"; the numbering here is kept for provenance only.

**Status: verified, 2026-12-23 (energy-row repair).** This stage invents a matrix object that
does not exist in the literature because it is specific to this repository's
lattice: the cell-centred `(nx, ny, nz)` finite-volume grid of
`lab/core/atmospheric_fv.py` with its shear-aware Rusanov flux, its split
viscous/Fourier closures, its well-balanced gravity, its optional Coriolis
term and its upwind vapour tracer.

## 1. The two layers

**The lattice** (exact, linear).  Cells are the nodes; faces are the edges.
Every face carries a state pair `(q_L, q_R)` and a flux.  The lattice records
which cell (or constant ambient state) is on each side and which faces are
replaced by the repository's explicit wall flux `[0, 0, 0, p, 0]` (zero mass,
tangential and energy transport; the adjacent-cell pressure on the
wall-normal momentum row).

**The bricks** (nonlinear, analytic).  For every face the flux is
differentiated exactly with respect to its two states:

- the one-dimensional Euler flux Jacobian `dF/dq`, derived from the
  repository's own flux;
- the shear-aware Rusanov jump Jacobian, including the background subtraction
  and the energy-row replacement of `atmospheric_fv.rhs`;
- the Rusanov speed subgradient (the speed is a max);
- the explicit wall-flux Jacobian `d(p)/dq` of the adjacent cell;
- the viscous lattice bricks `D_a A_a G_b` from the same `np.gradient`
  coefficients and face averages the solver uses — with the solver's
  edge-padded boundary faces on the lateral axes, the explicit wall shear
  rows on z, the primitive-velocity chain `u = m/rho` and its `d/drho`
  columns;
- the gravity energy coupling `force * w` with the full `w = m_z/rho` chain
  rule;
- the frozen-LES viscosity weighting;
- the Coriolis skew block, the Fourier-conduction block and the
  vapour-tracer block with its upwind cross couplings and `d/d(rho)` columns.

**Single-sided boundary routing.** The solver's face divergence
`(F[i+1] - F[i]) / h` reads face plane `i` only as the left face of cell `i`
and plane `i+1` only as the right face of cell `i`. On a periodic axis the
two wrap planes (0 and n) are the same physical face, so each feeds exactly
one cell. Routing both planes into both cells — the pre-repair behaviour —
double-counted every wrap-face contribution and was the dominant error of the
old 0.393 directional check.

The result is the semi-discrete Jacobian `A(q)` of the repository's
right-hand side, assembled as a block sparse matrix.

## 2. What is verified

| Check | Status |
|---|---|
| Lattice topology (cells, faces, periodic/wall modes, wrap pairing) | exact, tested |
| Per-face Rusanov Jacobian vs finite differences | agrees to the subgradient tolerance |
| Inviscid block, all five rows (incl. wall pressure brick) vs `rhs` | <= 1e-4 relative (FD floor) |
| Full directional check, dry configuration | 7.9e-8 relative (mu = 1e-30) |
| Full directional check, committed moist configuration | 5.7e-8 relative (`stage8_lattice.json`) |
| Energy row, per-row residual at the committed configuration | <= 1e-4 relative |
| Viscous blocks at elevated viscosity (mu = 1e2...1e8) | <= 1e-4 relative |
| Conduction block vs its own (linear) finite difference | <= 1e-6 relative |
| Coriolis block skew-symmetry | exact, tested |
| Characteristic boundary rejection | tested |

The residual floor of the directional checks is the double-precision
central-difference noise of the RHS itself (the flux arithmetic spans ~1e6 in
SI units while the row values are ~1e-3); it shrinks with the perturbation
until the state excursion approaches the ulp of the conserved energy. It is
not a Jacobian error: the residual changes with the random direction (noise)
and the per-row checks agree to the same floor.

## 3. Documented limitations

- **Frozen-LES linearisation.**  The Smagorinsky eddy viscosity is frozen at
  the assembled state: the viscous block is exact for the molecular operator
  and a frozen-coefficient linearisation for the SGS part.
- **Moving-wall work and characteristic top.**  The moving-wall viscous work
  with a nonzero wall velocity and the viscous top face under a
  `characteristic` top boundary are not part of the matrix (both committed
  lattice configurations use `moving_wall` with zero wall velocity).
- **Open characteristic boundary.**  Not part of the exact matrix; the
  lattice rejects it explicitly.  It is a separate frozen block.

## 4. Scope rule

No formula is imported: every entry is a derivative of a relation that already
exists in `lab/core/atmospheric_fv.py` or `lab/unified/moisture.py`.

## 5. Repair history (2026-12-23)

The committed protocol `stage8_lattice.json` previously recorded
`relative_error = 0.393` and the brick was honestly marked experimental. The
repair found and fixed, in order of impact:

1. **Wrap-face double counting** (dominant): both periodic boundary planes
   were routed into both adjacent cells; the solver uses each plane once.
2. **Wall brick**: differentiated `w = m_z/rho` instead of the adjacent-cell
   pressure `p`, with inverted plane signs.
3. **Row/column shift**: the viscous momentum blocks wrote into the mass row
   (var 0) instead of the momentum rows — invisible at the test viscosity
   `1e-30`, exposed by an elevated-viscosity check.
4. **Missing `1/rho` chain rule** in the viscous momentum, wall shear, energy
   work and tracer momentum columns, plus the missing `d/drho` columns of the
   same blocks.
5. **Gravity energy coupling**: `d(rhs_4)/d(m_z) = force/rho` (was `force`)
   and the missing `force * dw/d(rho)` term in the density column.
6. **Tracer block**: missing cross couplings between the two adjacent cells,
   missing `d/d(rho)` columns, and the same wrap double counting.
7. **Conduction block**: added (it was absent); validated against its own
   linear finite difference.
8. **Check semantics**: `directional_check` now perturbs the tracer state
   antisymmetrically together with `q` (a symmetric perturbation cancels in
   the central difference) and uses `eps = 1e-3` with a documented
   ulp-avoidance rationale.

Superseded value kept for provenance: `relative_error = 0.393`
(`stage: "8", status: "experimental"`, committed 2026-12-22).

## 6. Reproduction

```bash
cd lab
python -m pytest stage2/tests/test_lattice.py -q
python stage2/run_lattice.py
```
