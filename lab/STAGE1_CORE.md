# Stage 1 — Verified core

**Status:** complete and CI-verified · **Extensions:** Stage 2
(`lab/stage2/STAGE2_REPORT.md`)

Stage 1 is the whole verified physics system that grew through the former
working stages 1–6 of the repository. Those stages are now **internal
milestones of one core** rather than six separate top-level stages: their
reports, scripts and data live inside the subsystem directories they belong
to, and every documented command still reproduces its committed protocol.

## Composition

| Subsystem | Path | What it contains |
|---|---|---|
| **Solver branches** | [`lab/core/`](core/) | `solver.py` — pseudo-spectral incompressible Navier–Stokes with the φ-seed (quadruplet **13, 13, 21, 21**, R₁/R₂ = φ) and the Phase-Gyre Bθ control operator; `boussinesq.py` — buoyancy + Smagorinsky LES; `compressible.py` — conservative compressible ideal-gas branch; `atmospheric_fv.py` — SI finite-volume atmospheric branch. Branch study CLIs (`run_boussinesq_studies.py`, `run_les_studies.py`, `run_compressible_studies.py`, `run_stage4_studies.py`) and the per-branch milestone reports `STAGE3_REPORT.md`, `STAGE4_REPORT.md` (former internal stages 3–4). |
| **Validation** | [`lab/validation/`](validation/) | Controlled validation experiments against analytic references: `run_stage5_studies.py`, `run_stage5_validation.py`, `run_stage5_validation2.py` and the reports `STAGE5_REPORT.md`, `STAGE5_VALIDATION_REPORT.md`, `STAGE5_VALIDATION2_REPORT.md` (former internal stage 5). |
| **Observation coupling** | [`lab/unified/`](unified/) | One four-branch API (`app.py` at the lab root), observed-sounding initialization (OUN 72357), planetary Coriolis, the observed moisture lane, the storm-relative Moore-2013 moving frame, the radar forward operator with the earned `comparable=true` flips (P1/P2/P5) and the R4 sensitivity harness: `run_stage6_studies.py`, `run_unified_moore.py`, `run_stage6_r2_r3.py` plus `STAGE6_REPORT.md` and `STAGE6_UNIFIED_REPORT.md` (former internal stage 6). |
| **Shared** | `lab/` root | `app.py` (zero-dependency web UI + HTTP API over all four branches), `run_experiment.py` (headless control-vs-gyre experiment), `data/` (committed Stage-1 protocols), `tests/` (91-test Stage-1 suite), `static/` (UI). |

## Why the merge is organic, not cosmetic

The four solver branches already share one seed, one grid convention and one
metric set; the coupling layer reads the same committed sounding and radar
products that the empirical pipeline curates; and the validation experiments
test the same operators the branches use. Restructuring moves code and
reports to where those dependencies actually live — it does not change any
import semantics beyond the package names (`core.*`, `unified.*`,
`validation.*`), does not alter any committed protocol, and does not renumber
the historical milestones inside the reports (they keep their dates and
numbers as records).

## Verify Stage 1

```bash
cd lab
PYTHONPATH=. python -m pytest tests -q                    # 91 tests
python run_experiment.py --grid 16 --re 400 --steps 200 --mode gyre --compare --output data/comparison.json
python app.py --host 0.0.0.0 --port 8000                  # interactive UI
```

Committed key results (all reproducible by the scripts above): spectral core
analytic errors to 3.34e-8 (Taylor–Green), Couette wall-stress errors 5.2e-4
(Nz=32), resting observed atmosphere an exact discrete equilibrium
(RHS < 1e-12), forward-operated couplet shear 0.4754 vs observed 0.4331 s⁻¹,
anchor drift 355 m within the 1000 m tolerance.
