# tasks/ — the legacy numerical ensemble, one folder per code

Every Python module here has its own folder: the code, its committed run
artifacts in `results/`, a README explaining what it computes, and a
self-contained panel (`panel.html`) that visualises those numbers.
`tasks/data/` keeps only the shared model fields (npz) that several blocks
exchange; each block's protocols live in the folder of the code that
computes them.

The canonical home of the final formulas is [`../lab/`](../lab/README.md):
this whole ensemble is frozen reference material, and its committed
protocols double as the anchor protocols the master equation verifies
against. The browser twin of the formulas is [`../app/`](../app/README.md);
the visual catalog of this folder is [`index.html`](index.html).

## Catalog

| Code | Folder | Computes | Results |
|---|---|---|---|
| pipeline | [`pipeline/`](index.html) | One task that runs all 26 blocks in physics order and writes each protocol next to the code that computes it. | [`results/`](pipeline/) (1) |
| console | [`console/`](index.html) | One API, four physics branches: the interactive NumPy server behind the original tornado console UI. | [`results/`](console/) (1) |
| solver | [`solver/`](index.html) | The core solver branch: a φ-seed tornado on a periodic box driven by the Phase-Gyre Bθ control. | [`results/`](solver/) (17) |
| boussinesq | [`boussinesq/`](index.html) | Boussinesq buoyancy branch of the tornado solver with a constant-Cs Smagorinsky LES closure. | [`results/`](boussinesq/) (6) |
| compressible | [`compressible/`](index.html) | Compressible DNS/LES branch: conservative ideal-gas equations on the same box. | [`results/`](compressible/) (3) |
| atmospheric_fv | [`atmospheric_fv/`](index.html) | SI finite-volume atmospheric branch with well-balanced hydrostatics and the observed sounding. | [`results/`](atmospheric_fv/) (1) |
| sounding | [`sounding/`](index.html) | Access layer for the two committed observed soundings (12 and 18 UTC, 20 May 2013). | [`results/`](sounding/) (1) |
| moisture | [`moisture/`](index.html) | Conserved vapour tracer, saturation diagnostics and storm-relative ambient wind from the committed columns. | [`results/`](moisture/) (1) |
| moving_frame | [`moving_frame/`](index.html) | Anchors the 6 km model box to the SPC tornado track and computes the storm-relative inflow. | [`results/`](moving_frame/) (1) |
| radar_reference | [`radar_reference/`](index.html) | The observational half of the comparability protocol: SI quantities on the radar's own polar geometry. | [`results/`](radar_reference/) (1) |
| forward_operator | [`forward_operator/`](index.html) | Makes model and observation the same SI quantity on the same grid: beam geometry, radial projection, Nyquist folding. | [`results/`](forward_operator/) (2) |
| radial_fit | [`radial_fit/`](index.html) | Fits the generalized profile (α, β, modes) to the storm-centred Doppler envelope; cyclostrophic Δp; funnel radius; EF catalog. | [`results/`](radial_fit/) (1) |
| operators | [`operators/`](index.html) | Assembles the repository's difference coefficients into sparse matrices: face gradient/divergence pair, Kronecker Laplacian, pinned Poisson. | [`results/`](operators/) (1) |
| full_functions | [`full_functions/`](index.html) | Every derived diagnostic of the coupled snapshot, computed once and archived with its fields. | [`results/`](full_functions/) (1) |
| lattice | [`lattice/`](index.html) | Semi-discrete RHS Jacobian of the atmospheric branch with an exact directional finite-difference check. | [`results/`](lattice/) (1) |
| lattice_eigen | [`lattice_eigen/`](index.html) | Linearized-Euler eigenproblem on the assembled lattice with the vortex-core closure rates. | [`results/`](lattice_eigen/) (1) |
| needle_model | [`needle_model/`](index.html) | Three coexisting needle classes as regularized Biot–Savart filaments (dimensionless research model). | [`results/`](needle_model/) (1) |
| needles | [`needles/`](index.html) | Single-grid needle runs plus the aperture ladder: how needle signatures scale with the grid. | [`results/`](needles/) (3) |
| needle_derivation | [`needle_derivation/`](index.html) | Derives the needle construction analytically and audits its inevitability on the aperture ladder. | [`results/`](needle_derivation/) (1) |
| needle_coupling | [`needle_coupling/`](index.html) | Grid-filtered, divergence-free needle perturbations injected into the atmospheric branch. | [`results/`](needle_coupling/) (1) |
| vortex_grid_lab | [`vortex_grid_lab/`](index.html) | FD2/FD4/Fourier benchmark laboratory, MAC projection, stretch identity — plus the R4 convergence/sensitivity policy. | [`results/`](vortex_grid_lab/) (8) |
| tornado_state | [`tornado_state/`](index.html) | Builds the balanced tornado state, holds it, and takes its linear spectrum; plus the stratified warm-core comparison. | [`results/`](tornado_state/) (2) |
| pi_needles | [`pi_needles/`](index.html) | Deterministic identity suite for the Π-needle Goldstone-mode stabilizer. | [`results/`](pi_needles/) (2) |
| vortex_core_stability | [`vortex_core_stability/`](index.html) | Rayleigh discriminant and modal closure rates for the vortex core, with the damping sweep. | [`results/`](vortex_core_stability/) (2) |

## Running

```bash
# from the repository root — the orchestrator:
python tasks/pipeline/pipeline.py --list
python tasks/pipeline/pipeline.py --only lattice,needle_ensemble
python tasks/pipeline/pipeline.py --fast        # smoke profile

# the interactive HTTP console:
python tasks/console/app.py --host 127.0.0.1 --port 8000
```

Per-block protocols are written into the owning folder (`tasks/<code>/results/`);
the six lab-core anchors are reproduced byte-identically into `../lab/data/`.
Requires Python 3.10+ with numpy and scipy.

## Status and caveats

- **Frozen** (reference material): the pytest suites of the ensemble were
  removed per the restructuring decision; the only active test suite is
  [`../lab/tests/`](../lab/tests/README.md).
- The committed protocols are immutable experimental records: a rerun
  reproduces their numeric payloads (timing/provenance fields reflect the
  current run and layout).
- The prototype was never a validated tornado laboratory, a proof of
  Navier–Stokes regularity or a tornado forecast — see
  [`../lab/docs/master_equation.md`](../lab/docs/master_equation.md) for the
  scope of the final formulas.
