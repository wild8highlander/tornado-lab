# tornado_assembly/ — tornado assembly: φ-funnel, needles, b-correction, screws, rivets

Autonomous research package `research/tornado_assembly/`. It first assembles a
working structural tornado model (dimensionless / golden geometry), then
compares its numbers with the committed Newcastle–Moore 2013 empirical records,
KTLX radar data and the SPC catalog.

The package is self-contained: code, results, empirical copies, figures, the
report and integrity sums all live inside the folder. Committed protocols in
`lab/data/` are never modified.

## Quick run

```bash
# from the repository root
python3 research/tornado_assembly/scripts/phi_funnel.py
python3 research/tornado_assembly/scripts/needle_bends.py
python3 research/tornado_assembly/scripts/b_water.py
python3 research/tornado_assembly/scripts/screws_debris.py
python3 research/tornado_assembly/scripts/rivets_heating.py
python3 research/tornado_assembly/scripts/assemble_compare.py
python3 research/tornado_assembly/scripts/scale_tornado.py
python3 research/tornado_assembly/scripts/make_plots.py

cd research/tornado_assembly
python3 -m pytest tests -q
sha256sum -c SHA256SUMS.txt
```

Or all at once (order matters):

```bash
for s in phi_funnel needle_bends b_water screws_debris rivets_heating assemble_compare scale_tornado make_plots; do
  python3 research/tornado_assembly/scripts/$s.py || break
done
```

Requirements: Python 3.10+, `numpy`, `matplotlib` (plots), `pytest` (tests).

## Structure

```text
research/tornado_assembly/
├── README.md                     this file
├── REPORT.md                     full physics report and tables (RU, archival)
├── SHA256SUMS.txt                checksums of code, data, plots, README, REPORT
├── scripts/
│   ├── common.py                 constants, profiles, φ geometry, IO
│   ├── phi_funnel.py             block 1: φ-attractor, funnel, core, flow
│   ├── needle_bends.py           block 2: needles = bends / local trunk vortices
│   ├── b_water.py                block 3: b-correction and water fluxes
│   ├── screws_debris.py          block 4: screws and particle trajectories
│   ├── rivets_heating.py         block 5: rivets, headwind, heating
│   ├── assemble_compare.py       assembly, invariants, empirical comparison
│   ├── scale_tornado.py          block 6: scaling by the observed multiplier
│   └── make_plots.py             seven figures
├── data/
│   ├── phi_funnel.json           block 1
│   ├── needle_bends.json         block 2
│   ├── b_water.json              block 3
│   ├── screws_debris.json        block 4 + particle_trajectories.csv + sweep
│   ├── rivets_heating.json       block 5
│   ├── assembly_results.json     summary + 13 invariants
│   ├── comparison.csv            16 model–empirical pairs with comparable flags
│   ├── empirical_reference.json  extracted empirical values
│   ├── scaling.json, scaling_by_rating.csv, scaling_catalog_sample.csv
│   └── empirical_reference/      copies of committed empirical files
├── plots/                        01…07 PNG
├── tests/test_tornado_assembly.py    12 tests
└── SHA256SUMS.txt
```

## The physical picture in five blocks

1. **φ-attractor is the funnel.** `R_funnel = φ · R_core` exactly,
   `R_funnel/R_core = 1.618033988749895`, error `0.0`. The core occupies only
   `1/φ² = 0.381966` of the funnel area, the ring `1/φ = 0.618034`. The
   four-vortex geometry `13, 13, 21, 21` and `R1/R2 = φ` are recovered from
   `lab/solver.py`. The meridional streamfunction is zero inside the core, so
   inflowing air and lift live in the ring **around** the trunk.
2. **Needles are bends and local trunk vortices.** Funnel pressure drop reaches
   the walls through harmonics `m = 2, 4` of the four-vortex field:
   `ξ_m = m Δp_m R_c / (ρ κ²)`, `κ = 2Ω_c = 2V_max/R_c`. Results:
   `ξ₂ = 7.76 m`, `ξ₄ = 5.22 m`, total bend `12.98 m` (`0.242 R_c`); wall
   radius varies from `47.02` to `66.67 m`. These are not solid rods but wall
   shape and local vortices (`10.10` and `6.99 m/s`).
3. **b-correction concentrates and redirects water.**
   `b = 1/(4π + 2√3) = 0.062381194121`, `1/b = 16.030472`. Nodes: additive
   `sinβ = 0.75 − b = 0.687619` (`β = 43.44°`, `χ = 0.49926`, `n_res = 3.010` —
   resonance `k = 3`, step `336.18 m`); multiplicative
   `sinβ = 0.75(1 − b) = 0.703214` (`β = 44.69°`, `χ = 0.49997`). The tensor
   identity `η_lat + η_heave = 2` holds exactly. At air flow `717,614 kg/s` and
   declared condensate fraction `q_cond = 1 g/kg`, water flow is `717.6 kg/s`;
   the additive node raises the vertical redirected fraction by `20.5%`, lowers
   the lateral trunk load by `5.74%` and raises concentration in the resonance
   band `1.197×`.
4. **Screws are helical lift corridors for particles.** A three-start screw
   with `r_m = R_c(1 + π_L/2) = 56.50 m`; active step `336.18 m`. Dust, sand,
   soil clod and leaf particles start at the declared pickup height `z = 50 m`
   in the ring, move with quadratic drag in the Rankine + ring streamfunction
   field, pass the impermeable curved wall and rise above the trunk top
   (`195–203 m`) in `3.8–4.4 s`. The minimum wall clearance is positive
   (`8.1–11.9 m`); a local parabolic fit `z(s)` gives `R² = 0.997–0.99998`. A
   particle outside the funnel (`1.15 R_funnel`) is drawn inward by `17.2 m`
   and also lifts.
5. **Rivets: headwind, friction and heating.** `120` nodes (30 levels × 4).
   Relative speed `U_rel = U_head + V_max`, `Δp_stag = ½ρU_rel²`,
   `ΔT = r U_rel²/(2c_p)`, `r = Pr^(1/3) = 0.89211`, `Δw ≈ √(2 a_b H)`. For
   the 18Z bulk shear `26.49 m/s`: `U_rel = 49.74 m/s`, `Δp_stag = 1423 Pa`,
   `ΔT = 1.10 K`, `Δw = 3.48 m/s`, heat flux `354 W/m²`, power `20.1 MW`
   (`168 kW` per rivet). For surface wind `10.36 m/s`: `ΔT = 0.50 K`,
   `Δw = 2.35 m/s`. `CAPE/c_p` gives `3.30 K` (18Z) and `4.41 K` (12Z); this is
   another thermodynamic scale, not a friction measurement.

## Key numbers (`data/assembly_results.json`)

| Quantity | Value |
|---|---:|
| `R_core`, `R_funnel` | `53.686 m`, `86.866 m` |
| `R_funnel / R_core` | `1.618033988749895` (error `0`) |
| Core / ring area fractions | `0.381966` / `0.618034` |
| `H_trunk` | `168.660 m` |
| `V_max`, core circulation | `23.25 m/s`, `7842.69 m²/s` |
| Pressure deficit: centre / core edge / funnel / ring | `621.65 / 310.82 / 118.72 / 192.10 Pa` |
| Continuity residual (4th-order FV) | `2.50e-8 s⁻¹` (identity `0`) |
| Cyclostrophic residual | `2.00e-8` |
| Needle bends `ξ₂`, `ξ₄` | `7.76 m`, `5.22 m` |
| `b`, `1/b` | `0.062381194121`, `16.030472` |
| `n_res` base / additive / multiplicative | `2.514` / `3.010` / `2.882` |
| Water flow (at `q_cond = 1 g/kg`) | `717.6 kg/s` |
| Trunk load reduction (additive node) | `5.74%` |
| Maximum particle height | `195–203 m` |
| Rivet `ΔT`: surface / 18Z shear | `0.50 K` / `1.10 K` |
| Assembly invariants | `13/13 pass` |

## Scaling: its own multiplier for each tornado

Every tornado is unique. From an observed track (radar/SPC), take length `L`
and width `W` and compute one radial multiplier:

```text
λ_L = L / (v_storm · 2340 s)          # L0 = 22,289 m
λ_W = W / (2 R_funnel)                 # W0 = 173.7 m
λ_r = sqrt(λ_L · λ_W)                  # equal weights in log space
```

For the Moore track: `λ_L = 1.000`, `λ_W ≈ 10.000`, `λ_r ≈ 3.162`. Then
`R' = λ R`, `V' = λ^a V` (default `a = 1`), `p' = λ^(2a) p`,
`m' = λ^(2+a) m`. Structural ratios (φ, b, tensor trace) do not change with
scale. Over the SPC catalog (`70,687` single tracks) the mean `λ_r` rises with
rating: EF0 `0.12` … EF5 `2.81` (Spearman `0.49`); this is consistency, not
wind-speed validation.

## Comparison with empirical data — the honest boundary

`data/comparison.csv` contains 16 pairs; **all 16 are marked
`comparable=false`** with a concrete reason. The committed sample has no
measurements of funnel diameter, tangential wind at the axis or core pressure
deficit. It has damage-path width (`1737.36 m`), KTLX radial velocity
(`26.0 m/s`, along the beam at finite height, not tangential), CAPE
(`3316–4435 J/kg`), shear `25.9–26.5 m/s`, PWAT `25.9–32.6 mm`, and a catalog
of `73,458` tracks (`656` violent, `60` F5/EF5).

Therefore: damage width is not compared with funnel diameter as validation;
radial velocity is not turned into `V_max` without a forward operator; friction
`ΔT` is compared with `CAPE/c_p` only as context; duration `2340 s`, `R_core`
and `V_max` are scale anchors, not predictions; catalog statistics do not
confirm one structural model.

## Limitations

- The model is reduced-order and analytic-Lagrangian; it is not DNS/LES and not
  validation.
- The meridional streamfunction is an incompressible closure; it is zero in the
  core by construction, so this is not a full Navier–Stokes solution.
- Water flow depends on the declared `q_cond = 1 g/kg`; water vapour `q_v` is
  context only.
- Particles start at `z = 50 m` (top of the pickup layer); near-ground
  saltation is unresolved. The curved wall is an impermeable boundary.
- Heating and vortex "amplification" via `Δw` are algebra plus closures, not
  measurements.

## Tests and integrity

```bash
cd research/tornado_assembly
python3 -m pytest tests -q
sha256sum -c SHA256SUMS.txt
```

`SHA256SUMS.txt` covers code, data, plots, README and REPORT. Regenerate it
after intentional changes with:

```bash
find . -type f ! -name SHA256SUMS.txt ! -path '*/__pycache__/*' ! -path '*/.pytest_cache/*' | sort | xargs sha256sum > SHA256SUMS.txt
```
