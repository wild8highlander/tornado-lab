# Analytical validation report

Дата сохранённого прогона: 2026-12-21. Это numerical validation численной схемы,
а не валидация торнадо или φ/gyre-гипотезы.

## Scope

Валидационные режимы не используют φ-seed, Coriolis force или gyre kick.
Taylor–Green и ABC/Beltrami запускаются в спектральном 3D solve; Lamb–Oseen —
отдельный axisymmetric radial diffusion solve. General 3D Taylor–Green не
применяется как closed-form exact solution.

## Spectral benchmarks

Общие параметры сохранённого прогона: grid `16³`, `Re=20`, `ν=0.05`,
`dt=0.02`, 25 шагов, итоговое `t=0.5`.

| Benchmark | Exact solution used | Relative velocity L2 error | Energy relative error | Divergence max |
|---|---|---:|---:|---:|
| planar Taylor–Green embedded in 3D | `F=exp(-2νt)`, `u=cos(x)sin(y)F`, `v=-sin(x)cos(y)F`, `w=0` | `3.3383373663e-08` | `6.6766748517e-08` | `1.1501412887e-32` |
| genuine 3D ABC/Beltrami | `curl u=u`, `Δu=-u`, `u(t)=exp(-νt)u(0)` | `4.1697930859e-09` | `8.3395863149e-09` | `2.0084052725e-32` |

Для ABC additional invariant check `curl(u)=u` выполняется на начальном поле
до машинной точности. Для Taylor–Green это плоский invariant subspace, а не
утверждение о точном решении для общего 3D начального поля.

## Lamb–Oseen radial benchmark

Параметры: `Γ=1`, `ν=0.1`, `Rmax=8`, `n=512`, `t0=0.1`, `t1=0.3`,
`dt=0.0005` (400 Crank–Nicolson steps). Точные формулы:

```text
uθ = Γ/(2πr) [1-exp(-r²/(4νt))]
ωz = Γ/(4πνt) exp(-r²/(4νt)).
```

| Grid | Vorticity relative L2 error | Velocity relative L2 error |
|---:|---:|---:|
| 64 | `4.3896811120e-02` | `9.4236855819e-03` |
| 128 | `1.1864082820e-02` | `1.4741357473e-03` |
| 256 | `3.0160557691e-03` | `3.2714000232e-04` |
| 512 | `7.5679647446e-04` | `7.9537403503e-05` |

Последний observed order для завихрённости: `1.9946858323`; для скорости:
`2.0402028101`. Finite Dirichlet boundary находится на `Rmax=8`; его влияние
при этих параметрах пренебрежимо мало, но ограничение сохранено в JSON.

## Diagnostics and reproduction

- `divergence_max` контролирует проекцию Лера.
- `energy`, `enstrophy`, `dissipation` и точные значения сравниваются в
  `validation.current` API и в `validation_results.json`.
- `lamb_oseen_convergence.json` содержит все refinement runs.
- Полные профили и time series: `data/validation/*.csv`.

```bash
cd tornado-lab
python -m unittest discover -s tests -v
python validation.py --output data/validation \
  --grid 16 --re 20 --dt 0.02 --steps 25 --lamb-grid 512
```

Эти результаты подтверждают реализацию указанных аналитических задач. Они не
доказывают глобальную регулярность, универсальный золотой барьер, физику
торнадо или валидность φ/gyre-модели.
