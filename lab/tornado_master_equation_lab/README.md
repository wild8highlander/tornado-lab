# tornado_master_equation_lab/ — conical master-formula laboratory

Independent research package that develops the **tornado master formula**
(`PHI-GYRE`) through a full step-by-step 3D pipeline. The canonical home of
the final formulas is [`../../lab/`](../../lab/README.md); the index of the
ensemble blocks is [`../../tasks/README.md`](../../tasks/README.md).

## The pipeline the package develops

1. **Conical trunk** `r_c(z)` instead of a constant-radius cylinder.
2. **Lateral cylinder operator** `S_cyl` that turns the trunk into a conical
   construction.
3. **Top-down piercing cylinder** `S_pierce` with counter-directed phase
   flows.
4. **Needles ("rivets and screws")** with parabolic particle lift and
   secondary vorticity sites at angles `π/30` (`6.0°`) and `π/1200`
   (`0.15°`).
5. **Mirror hyperbolas in `(x, y)`** (`Ψ_hyp(x,y,z) = Λ(z)xy`): streams from
   above (`xy > 0`) and below (`xy < 0`) entering the piercing cylinder,
   separating core amplification from lateral drift.
6. **Superimposed lattice operator** `A ∈ R^{3N×3N}`
   (`scipy.sparse.csr_matrix`) with its real eigenvalue spectrum and
   abscissa `σ_max`.

Further experiments extend the package: debris lift and throat thinning,
the three Newton laws on a coupled 6N matrix, EM diagnostics and an
empirical scorecard, a stretched ground-layer grid, and radar-profile
abscissa retention.

## Layout — one folder per experiment

Every folder holds the code, its committed run artifacts in `results/`, a
README explaining what the experiment computes, and a self-contained
`panel.html` that visualises the protocol offline.

| Folder | Experiment | Computes |
|---|---|---|
| [`research/`](research/README.md) | `research.py` | the full research sweep: three trunk configurations + twist-angle sensitivity |
| [`lab_3d/`](lab_3d/README.md) | `lab_3d.py` | the complete 3D scene: trunk, cylinders, hyperbolas, needles, lattice spectrum |
| [`debris_lift/`](debris_lift/README.md) | `debris_lift.py` | debris cloud, suspension viscosity, lift force, throat thinning |
| [`newton_audit/`](newton_audit/README.md) | `newton_audit.py` | the three Newton laws on the coupled 6N matrix |
| [`cinematic_scene/`](cinematic_scene/README.md) | `cinematic_scene.py` | cinematic MP4 comparison scene + poster |
| [`em_scorecard/`](em_scorecard/README.md) | `em_scorecard.py` | EM diagnostic layer + empirical scorecard |
| [`corner_flow/`](corner_flow/README.md) | `corner_flow.py` | stretched ground-layer experiment |
| [`radar_abscissa/`](radar_abscissa/README.md) | `radar_abscissa.py` | abscissa retention on radar-style profiles |
| [`sounding_balance/`](sounding_balance/README.md) | `sounding_balance.py` | steady momentum balance on the observed sounding |
| [`boundary_birth/`](boundary_birth/README.md) | `boundary_birth.py` | boundary-layer birth frames |
| [`cascade/`](cascade/README.md) | `cascade.py` | cascade experiment |
| [`dynamic_funnel/`](dynamic_funnel/README.md) | `dynamic_funnel.py` | dynamic funnel radius frames |
| [`resolved_needles/`](resolved_needles/README.md) | `resolved_needles.py` | needle-resolved trunk frames |
| [`screw/`](screw/README.md) | `screw.py` | mass-flux, tracking, exchange and cone-mode sweeps + trajectory viewer |
| [`sky/`](sky/README.md) | `sky.py` | sky-frame site statistics |
| [`wall_network/`](wall_network/README.md) | `wall_network.py` | wall-network model run + viewer |
| [`collective/`](collective/README.md) | `collective.py` | network / natural / regional frame protocols |
| [`collective_view/`](collective_view/README.md) | `collective_view.py` | merged offline view of the four frame protocols |
| [`app_reference/`](app_reference/README.md) | `app_reference.py` | SI conical reference values for the browser twin |
| [`atmospheric_fv_reference/`](atmospheric_fv_reference/README.md) | `atmospheric_fv_reference.py` | dry finite-volume reference for the browser port |
| [`conjugate_reference/`](conjugate_reference/README.md) | `conjugate_reference.py` | conjugate-operator reference for the browser twin |

## The library

[`master_lab/`](master_lab/) is the shared Python library of all experiments:
the conical configuration (`config.py`, `cone_profile.py`), the two cylinder
operators (`lateral_cylinder.py`, `piercing_cylinder.py`), the mirror
hyperbolas, the needle model, the lattice operator, the debris and Newton
modules, the EM diagnostics, the empirical benchmark, the wall-network and
connectivity models, and the radar/sounding ingest layers.

## Data

[`data/`](data/README.md) keeps the two synthetic radar envelopes and
documents the CSV format any real DOW/RaXPol profile can provide through
`radar_abscissa.py --csv`.

## Requirements

```
numpy
scipy
matplotlib
imageio  (only cinematic_scene)
```

Each experiment is run directly, e.g. `python3 research/research.py` from
this folder; every protocol is written next to the code that computes it.
