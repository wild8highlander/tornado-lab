# lab/tests/ — laboratory test suite

One test suite for the whole laboratory: **215 tests**. Run it from `lab/`:

```bash
cd lab
PYTHONPATH=. python -m pytest tests -q
```

| Test file | Covers |
|---|---|
| `test_solver.py` | Spectral core: φ-seed identities, divergence, RK2 step, gyre control, CSV export |
| `test_boussinesq.py` | Boussinesq branch and Smagorinsky LES |
| `test_compressible.py` | Conservative compressible branch, DNS/LES pair |
| `test_atmospheric_fv.py` | SI finite-volume branch: well-balanced rest, boundaries, sounding |
| `test_unified.py` | Unified diagnostics, Coriolis, sounding background, branch API, reference data, end-to-end driver protocol |
| `test_operators.py` | 2.1 sparse matrix operators |
| `test_full_functions.py` | 2.1 full derived-function suite |
| `test_lattice.py` | 2.2 lattice matrix and energy-row repair |
| `test_needle_model.py` | 2.3a reduced-order mixed-needle model |
| `test_needles.py` | 2.3b needle antenna lattice and aperture ladder |
| `test_needle_derivation.py` | 2.3c analytic derivation and inevitability audit |
| `test_needle_coupling.py` | 2.4 divergence-free needle coupling |
| `test_vortex_grid_lab.py` | 2.5 discretization laboratory |
| `test_tornado_state.py` | 2.6 tornado constructor |
| `test_pi_needles.py` | 2.7 Π-needle antenna identities |
| `test_vortex_core_stability.py` | 2.8 core stability laboratory |
| `test_lattice_eigen.py` | 2.10 lattice eigenproblem |
| `test_moist.py` | Moist branch and observed moist background |
| `test_two_cylinder.py` | 2.12 two-cylinder corkscrew deepening (17 identities, unified principle) |
| `test_moving_frame.py` | R2 storm-relative frame and radar-bounded seed |
| `test_forward_operator.py` | R3 radar forward operator and comparability protocol |
| `test_master_equation.py` | Master-equation assembly introduces no new closures |

Tests read the committed protocols from `../data/` and the empirical records
from `../../empirical/data/curated/`; no network access is needed.
