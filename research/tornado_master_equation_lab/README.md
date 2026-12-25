# tornado_master_equation_lab/ — conical master-formula laboratory (v1–v8)

Independent research package that develops the **tornado master formula**
(`PHI-GYRE`) through a full step-by-step 3D pipeline:

1. **Conical trunk** `r_c(z)` instead of a constant-radius cylinder.
2. **Lateral cylinder operator** `S_cyl` that turns the trunk into a conical
   construction.
3. **Top-down piercing cylinder** `S_pierce` with counter-directed phase
   flows.
4. **Needles ("rivets and screws")** with parabolic particle lift and secondary
   vorticity sites at angles `π/30` (`6.0°`) and `π/1200` (`0.15°`).
5. **Mirror hyperbolas in `(x, y)`** (`Ψ_hyp(x,y,z) = Λ(z)xy`): streams from
   above (`xy>0`) and below (`xy<0`) entering the second (piercing) cylinder,
   separating two regimes — **core amplification/expansion** versus **lateral
   drift and needle erosion**.
6. **Superimposed lattice operator** `A ∈ R^{3N×3N}` (`scipy.sparse.csr_matrix`)
   with its real eigenvalue spectrum and abscissa `σ_max`.

Later modules extend the package to v7: debris lift and throat thinning, the
three Newton laws on a coupled 6N matrix, EM diagnostics and an empirical
scorecard, a stretched ground-layer grid, and radar-profile abscissa retention.

## Honest scope boundary

The package strictly separates:

- **Verified mathematical identities:**
  - exact axial vorticity `ζ(0,z) = 2√e·u_max(z)/r_c(z)` (restores the factor
    `√e ≈ 1.6487` missing in the original PDF);
  - cyclostrophic balance
    `Δp(r,z) = −(e ρ_s u_max²(z)/2) e^{−r²/r_c²(z)}`;
  - norm preservation of the corrected Rodrigues increment
    `ΔB_θ[u] = B_θ[u] − u`;
  - divergence-free 3D needle coupling via `δu = ∇ × A` (`~1e-16`);
  - exact 2D divergence-free mirror hyperbolas (`∂x ux + ∂y uy = 0`, `~1e-15`);
  - real spectrum of the sparse Jacobian matrix `A` with residual check
    `‖Av − λv‖/‖v‖`.
- **Research hypotheses / parameterizations (need real-data checks):**
  - the lateral cylinder envelope `W_cyl(r,z)` and the cone coupling
    `cyl_cone_coupling`;
  - the piercing descending channel profile `S_pierce`;
  - the preferred particle twist angles `π/30` and `π/1200` (the sweep shows a
    smooth linear response with no built-in resonance);
  - the needle survival index threshold `S_needle(z)` against lateral drift.

## Layout

```text
tornado_master_equation_lab/
├── README.md                  this file
├── RESEARCH_ROADMAP.md        five research directions inside the master formula (RU)
├── requirements.txt           numpy, scipy, matplotlib
├── master_lab/                library
│   ├── config.py              parameters and configuration
│   ├── master_equation.py     conical master formula evaluation and needle summary
│   ├── cone_profile.py        conical trunk profile
│   ├── lateral_cylinder.py    lateral cylinder operator S_cyl
│   ├── piercing_cylinder.py   piercing cylinder operator S_pierce
│   ├── needles_twist.py       3D parabolic needles and twist sensitivity
│   ├── mirror_hyperbolas.py   mirror hyperbola field and regimes
│   ├── lattice_operator_3d.py sparse 3N Jacobian, spectrum and abscissa
│   ├── lab_3d.py              full 3D laboratory (regimes A and B)
│   ├── debris_lift_module.py  dust cloud, effective viscosity, lift, pressure, throat thinning
│   ├── newton_balance.py      three Newton laws and coupled 6N matrix
│   ├── em_diagnostics.py      electromagnetic diagnostics
│   ├── empirical_benchmark.py empirical scorecard
│   ├── stretched_lattice_v6.py stretched ground-layer lattice
│   └── radar_profile_ingest.py radar profile CSV ingest
├── scripts/                   runnable drivers + export_app_reference.py (see table below)
├── data/                      radar-profile CSV format + synthetic envelopes (see data/README.md)
├── results/                   01–12 figures, protocols, twist sensitivity CSV
└── tests/                     31 tests (v1–v7 + app/conjugate/atmospheric reference guards)
```

## Scripts and outputs

Run every script from the repository root; outputs are written into `results/`.

| Script | What it computes | Outputs |
|---|---|---|
| `scripts/run_research.py` | Base run: cylinder, cone + lateral cylinder, full counterflow with needles; twist sensitivity sweep | `research_protocol.json`, `twist_sensitivity.csv`, `01_cone_and_lateral_cylinder.png`, `02_needles_parabolic_3d.png`, `03_twist_angle_sensitivity.png` |
| `scripts/run_3d_lab.py` | Full 3D lab: mirror hyperbolas + matrix operator + Regime A vs Regime B | `lab_3d_protocol.json`, `04_mirror_hyperbolas_xy.png`, `05_full_3d_lab_scene.png`, `06_lattice_spectrum_and_regimes.png` |
| `scripts/run_debris_lift_lab.py` | Dust cloud `C_dust`, effective viscosity `ν_eff`, lift force, lift pressure, throat thinning | `debris_lift_protocol.json`, `07_debris_cloud_and_throat_thinning.png` |
| `scripts/run_newton_audit.py` | Newton laws 1–3 and the coupled 6N air↔particle matrix | `newton_audit_protocol.json`, `08_newton_three_laws_audit.png` |
| `scripts/render_cinematic_scene.py` | Cinematic v5-vs-empirical motion scene | `09_cinematic_comparison.mp4`, `09_cinematic_poster.png` |
| `scripts/run_v5_full_benchmark.py` | v5 EM diagnostics + honest empirical scorecard | `v5_em_empirical_protocol.json`, `10_em_diagnostics_and_scorecard.png` |
| `scripts/run_v6_corner_flow_experiment.py` | v6 thin ground layer `z_trans = 20 m` with uniform vs stretched z grid | `v6_corner_flow_protocol.json`, `11_v6_stretched_ground_layer.png` |
| `scripts/run_v7_radar_abscissa.py` | v7 abscissa retention on radar profiles (DOW/RaXPol CSV) | `v7_radar_abscissa_protocol.json`, `12_v7_radar_profile_and_abscissa.png` |
| `scripts/export_app_reference.py` | Evaluates the conical SI functions for the browser port | `app/src/physics/master_equation.reference.ts`, `results/app_reference.json` |
| `scripts/export_conjugate_reference.py` | Evaluates `S_cyl`, `S_pierce`, counter-flow and `δu = ∇×A` for the browser port | `app/src/physics/conjugate_operators.reference.ts`, `results/conjugate_reference.json` |
| `scripts/export_atmospheric_fv_reference.py` | Evaluates the dry 8³ finite-volume core for the browser port | `app/src/physics/atmospheric_fv.reference.ts`, `results/atmospheric_fv_reference.json` |

```bash
python3 -m pip install -r research/tornado_master_equation_lab/requirements.txt

# from the repository root
python3 research/tornado_master_equation_lab/scripts/run_research.py
python3 research/tornado_master_equation_lab/scripts/run_3d_lab.py
python3 research/tornado_master_equation_lab/scripts/run_debris_lift_lab.py
python3 research/tornado_master_equation_lab/scripts/run_newton_audit.py
python3 research/tornado_master_equation_lab/scripts/render_cinematic_scene.py
python3 research/tornado_master_equation_lab/scripts/run_v5_full_benchmark.py
python3 research/tornado_master_equation_lab/scripts/run_v6_corner_flow_experiment.py
python3 research/tornado_master_equation_lab/scripts/run_v7_radar_abscissa.py

# browser-port reference (after any change to the conical formulas or defaults)
python3 research/tornado_master_equation_lab/scripts/export_app_reference.py

# tests (31)
cd research/tornado_master_equation_lab
PYTHONPATH=. python3 -m pytest tests -q
```

`run_v7_radar_abscissa.py --csv PATH` accepts a processed radar profile CSV
(format in [`data/README.md`](data/README.md)); the bundled synthetic envelopes
only exercise the pipeline. `RESEARCH_ROADMAP.md` (Russian) lists five open
research directions.

## Browser port and reference guard

The visual console in [`../../app/`](../../app/README.md) ports the conical SI
subsystem (`config.py`, `cone_profile.py`, `lateral_cylinder.py`,
`debris_lift_module.py`, `needles_twist.py`) to TypeScript.
`scripts/export_app_reference.py` evaluates the original Python functions for
the default control vector and four variants and writes
`app/src/physics/master_equation.reference.ts` plus `results/app_reference.json`.
`tests/test_app_reference.py` regenerates the payload and fails if either
committed file is stale; the TypeScript self-test compares 440 browser values
with the reference and checks the exact identities (including the `2√e` axial
vorticity against the legacy `2u_max/r_c` value).

## Module highlights

- **v3 debris lift** (`debris_lift_module.py`): dust cloud with pickup at the
  ground, upward lift and centrifugal ejection ("weak echo hole"); effective
  mixture viscosity `ν_eff = ν0(1 + k_ν C_dust)`; upward lift force from screw
  needles; pressure redistribution and thinning of the lower trunk near the
  ground.
- **v4 Newton audit** (`newton_balance.py`): inertia test
  `‖A_int 1_α‖_∞ = 0` along x, y, z; RMS load decomposition by acceleration
  contributions (advection/hyperbolas, pressure gradient, viscosity, Coriolis,
  needles/particles); action = reaction on the coupled 6N matrix with
  `1^T K_pair = 0` and `F_ab + F_ba = 0` to machine precision.
- **v5 EM diagnostics + scorecard**, **v6 stretched ground layer**, **v7 radar
  profiles**: see the scripts and the honest-boundary notes in each committed
  protocol (`honesty_notice`, `honest_finding` fields).

## Results files

- Figures `01_cone_and_lateral_cylinder.png` … `12_v7_radar_profile_and_abscissa.png`
- Protocols `research_protocol.json`, `lab_3d_protocol.json`,
  `debris_lift_protocol.json`, `newton_audit_protocol.json`,
  `v5_em_empirical_protocol.json`, `v6_corner_flow_protocol.json`,
  `v7_radar_abscissa_protocol.json`
- Data table `twist_sensitivity.csv`
- Browser reference `app_reference.json` (consumed by `app/src/physics/master_equation.reference.ts`)

## Limitations

The package is a theoretical/research construction. Verified identities are
tested; parameterizations and closures (lateral envelope, piercing profile,
twist angles, needle survival threshold, EM layer) are declared hypotheses, not
measurements of a real tornado. Radar envelopes in `data/` are synthetic unless
a user supplies real DOW/RaXPol/PAR CSV data. See the `honesty_notice` fields in
the committed protocols and the root [`../../docs/MODEL_SCOPE.md`](../../docs/MODEL_SCOPE.md).

## v8 — баланс давления по зондированию OUN (опционально)

Из корня репозитория:

```bash
python3 research/tornado_master_equation_lab/scripts/run_sounding_balance.py
python3 -m pytest research/tornado_master_equation_lab/tests/test_sounding_balance.py -q
```

Вызов `evaluate_si_conical_master(cfg, sounding_utc='2013-05-20T18:00:00Z')`
добавляет `sounding_balance`: `background`, `delta_p`, `metrics` и `r_funnel`.
Общие `delta_p_min_pa` и `r_funnel` используют новый расчёт. `cone` и
`cyclostrophic_residual_pa_per_m` остаются контролем чистого конуса. Без
`sounding_utc` поведение не меняется. Нельзя совмещать с `enable_c_hold`.

**Данные.** Из `empirical/data/curated/moore_soundings.csv` берутся уровни
OUN 72357 за 20 мая 2013, 12 или 18 UTC. Линейная интерполяция по высоте AGL
без экстраполяции. Из давления, температуры и отношения смеси w (кг/кг)
получаем `Tv=T(1+w/0.622)/(1+w)` и `ρ₀=p/(287.05 Tv)`. Это окружающая среда,
не измерение полей внутри торнадо. Ветер задаёт модель, не радиозонд.

**Уравнения.** Для полной скорости конуса, бокового и пронзающего цилиндров
задаём `D = u_r ∂r + u_z ∂z`. Считаем фон гидростатически компенсированным,
плотность фиксируем на уровне `ρ₀(z)`; это не перенос плотностной поправки T1.
В стационарном невязком приближении без Кориолиса и добавочной плавучести:

```text
F_r = ρ₀ (u_θ²/r − D u_r),    F_z = −ρ₀ D u_z
p' = argmin ∫ [(∂r p' − F_r)² + λ(∂z p' − F_z)²] r dr dz / ρ₀
```

`p'(R_max,z)=0`, на остальных границах естественные условия вариационной задачи.
На оси `F_r=0` по симметрии. Производные давления — разности между соседними
узлами, силы усредняются на рёбра. Вес — объём кольца, делённый на плотность.
Решается разреженная система нормальных уравнений. Исходный контроль —
неизменённое давление конуса, без навязывания ему нового условия на внешнем радиусе.

`results/v8_sounding_balance.json` сравнивает `λ=1` и `λ=2`. Второй вес выбран
по этим же расчётам для уменьшения обеих компонент, а не по внешней валидации.
В **оценке** `relative_joint` всегда `λ=1`: норма ошибки градиента делится на
норму F с теми же весами. `centred_relative_joint` проверяет результат центральными
разностями во внутренних узлах. RMS компонент в Па/м. Давление не может устранить
неградиентную часть F. Здесь не решаются непрерывность, азимутальный импульс,
энергия и эволюция во времени; уменьшение ошибки не доказывает устойчивость.

**Конденсация.** Вместо единственного порога 850 Па берётся приближение Bolton
`T_LCL=56+1/(1/(Td−56)+ln(T/Td)/800)` (K), далее сухая адиабата до насыщения:
`Δp_LCL=p[1−(T_LCL/T)^(1004/287.05)]`. Радиус — первое пересечение порога
от оси (линейная интерполяция). При 30 м/с оба профиля не дают связанного с осью
насыщения; ноль не означает отсутствия вихря. Это локальная диагностика, без
переноса конденсата и скрытой теплоты.
