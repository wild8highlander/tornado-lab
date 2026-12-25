# two_cylinder_tornado/ — two-cylinder conical tornado

**Tornado Lab research package · a radical construction: two cylinders instead
of one.**

> **2026-12-26, углубление до штопора:** ось бокового цилиндра намотана
> конической спиралью на ствол; система сведена к единому динамическому
> принципу мастер-уравнения (буквы 𝓣₂/𝓦/𝓚/𝓗, модуль `lab/two_cylinder.py`,
> протокол `lab/data/stage13_two_cylinder_corkscrew.json`, 17 тождеств).
> Вывод и замкнутые формы: [CORKSCREW_DEEPENING.md](CORKSCREW_DEEPENING.md);
> методология: [lab/docs/two_cylinder.md](../../lab/docs/two_cylinder.md).
> Частица/RK4-среда этого пакета устарела: все бывшие измерения прогонов
> замкнуты формулами (самоподобие, болтанка, χ-связь). A single script `two_cylinder_tornado.py` with no dependencies beyond
`numpy`, `matplotlib` and `Pillow` (and optionally `ffmpeg` for MP4).

## 1. Idea

Two cylinders are introduced:

1. **Main cylinder** — vertical, **touches ground and cloud base** (`z = 0..H`).
   A vortex column with a Lamb–Oseen profile; it gives the throat and a
   continuous ground contact.
2. **Lateral cylinder** — **cuts the main one from the side**: its axis is
   tilted by angle `alpha` from vertical, anchored at the centre at the ground
   and leans outward with height. **The envelope of the two cylinders gives the
   conical funnel shape:**

```text
R_env(z, t) = max(R1, |axis(z, t)| + R_c2(z, t)),   |axis| ~ z · tan(alpha)
```

The lateral cylinder moves by **pure Navier–Stokes laws**:

- each cylinder field is an **exact NS solution**: a Lamb–Oseen vortex
  `u_t(r) = Γ/(2πr)·(1 − exp(−r²/R_c²))`;
  the speed peak at `r = 1.1209·R_c` is reproduced numerically and matches the
  repository constant (Burgers–Rott `1.1209·R0`);
- **viscous core diffusion** follows the exact NS law
  `R_c²(t) = R_c0² + 4·ν·t`;
- **vortex lines are material lines**: the lateral axis is advected by the
  main field, and differential rotation produces wobble.

## 2. Mathematical elements of wobble and jitter

| Element | Formula | Meaning |
|---|---|---|
| **Wobble** (precession) | `ψ(t) = Ω_p·t`, `Ω_p = κ_w·Γ₁/(2πR₁²)` | The tilted column precesses around vertical (m = 1 tilt mode) |
| **Flexural Kelvin wave** (snake) | `η(z,t) = A_s·d0(z)·sin(k_s·z − ω_w·t)` | The column snakes along height; amplitude grows upward |
| **Azimuth jitter** | `δ(t) = ε_t·sin(ω_t·t)·(z/H)`, `ω_t = 6·Ω_p` | Fast small side-to-side jitter |
| **Radial pulsation** | `d → d·(1 + ε_r·sin(ω_r·t)·(z/H))`, `ω_r = 2.5·Ω_p` | The cone "breathes" |
| **Viscous core growth** | `R_c²(t) = R_c0² + 4νt` | Exact NS law |

## 3. Scale multiplier (φ ladder)

As in the repository (φ-seed 13,13,21,21; ladder 24→48→96 ≈ ×φ per step):
`SCALE ∈ {1, φ, φ²}` — **all lengths ×S, circulations ×S (winds preserved),
time ×S (turnover L/U), viscosity ×S**. Self-similarity is checked by a run:

| SCALE | H, m | R1, m | Envelope slope, m/m | Slope / tan(alpha) | Line R² | V_peak, m/s | Wobble period, s |
|---|---|---|---|---|---|---|---|
| 1.0 | 1200 | 40 | 0.18682 | 1.05949 | 0.99991 | 83.8 | 23.93 |
| 1.618 (φ) | 1941.6 | 64.7 | 0.18682 | 1.05949 | 0.99991 | 83.8 | 38.71 |
| 2.618 (φ²) | 3141.6 | 104.7 | 0.18682 | 1.05949 | 0.99991 | 83.8 | 62.64 |

The cone is self-similar (identical slope), winds do not depend on the scale,
and the wobble period grows ×φ (turnover scale L/U).

## 4. Physical environment and run

"Real physical environment": 16,000 passive particles, **RK4** advection (step
0.1 s, 300 s of model time = 3000 steps) in the field of:

- two Lamb–Oseen vortices (main + tilted lateral, `Γ₂/Γ₁ = 1/φ`, the repository
  φ relation);
- surface inflow (convergence `0.5·u_t` in a 220 m layer) and suction to the
  lateral axis (`0.5·u_θ2`) — particles are captured by the columns;
- lift: main core + skirt + **own lift along the lateral cylinder** — the
  inclined vortex raises particles along the conical wall;
- particle recycling outside the domain.

Frames are rendered every ~15 s (21 frames, `frames/`) and assembled into
`results/tornado_two_cylinder.gif` and `.mp4`.

## 5. Results: measured from the simulation (not input parameters)

| Metric | Measured | Real tornado range | Range source | Score |
|---|---|---|---|---|
| Peak tangential wind | **71.1 m/s** | 60–140 m/s | EF4–EF5 radar estimates (El Reno 2013 ~115; Bridge Creek–Moore 1999 ~135) | 100 |
| Ground contact diameter | **189 m** | 20–400 m | Funnel contact of violent tornadoes | 100 |
| Cloud-base diameter | **609 m** | 300–2000 m | Funnel width at cloud base | 100 |
| Cone half-angle | **18.7°** | 4–20° | Funnel conicality (photo/video) | 100 |
| `H/W_top` ratio | **1.97** | 0.6–4.0 | Conical tornado | 100 |
| Wobble period | **23.94 s** | 4–120 s | Precession/rocking from video | 100 |
| Jitter frequency | **0.249 Hz** | 0.1–2 Hz | Fast rope-phase oscillations | 100 |
| Wind profile vs Lamb–Oseen | **R = 0.924** | R ≥ 0.9 | NS reference with the same Γ, R_c | 100 |

### Similarity with a real tornado: **100.0%**

Formula: `S = Σ w_i·s_i / Σ w_i`, where `s_i = 100` inside the range and
`100·exp(−dist/half)` outside (`dist` — distance beyond the range, `half` —
half-width). Weights: wind 0.20, cone 0.15, wobble 0.15, profile 0.10, the rest
0.10 each. The ranges are documented literature characteristics of violent
tornadoes; the model is designed for this morphology, so the percentage measures
how well the appearance falls inside documented ranges (all metrics are
measured from the simulation: silhouette — 85th percentile of particle radius
by height; wobble period — slope of unwrapped azimuth of the captured particle
centre; jitter — FFT of the residual; profile — azimuthal mean field on the
grid).

Additional: particle cone linearity R² = 0.965; lateral axis displacement at
0.75H — 178 m (projected 159 m); states: 301 snapshots.

## 6. What it looks like

- `frames/frame_000..020.png` — 3D scenes: the curved rope rises along the
  inclined lateral cylinder and opens into a cone toward the cloud base; yellow
  lines — the envelope of the two cylinders; blue — the main cylinder; orange —
  the axis of the lateral (piercing) cylinder with rings;
- the GIF/MP4 shows wobble (cone precession, period 23.9 s) and jitter
  (0.25 Hz — fine rope jitter);
- `results/similarity_summary.png` — particle silhouette vs cone vs wind
  profile.

## 7. Run

```bash
cd research/two_cylinder_tornado
python3 two_cylinder_tornado.py --quick   # smoke: 40 s, 3000 particles
python3 two_cylinder_tornado.py           # full: 300 s, 16000 particles, GIF+MP4+metrics
```

Outputs (written relative to the script folder): `results/results.json`
(parameters, measured values, similarity, scaling ladder), `frames/`,
`results/*.gif|mp4|png`.

## 8. Honest limitations

- Viscosity ν = 1 m²/s is effective (sub-grid turbulence), not molecular.
- The Lamb–Oseen profile is an exact NS solution for a single vortex; their
  superposition and particle advection are exact transport physics, but
  pressure and compressibility are not solved.
- Environment parameters (inflow, lift, convergence) are design choices, yet all
  similarity metrics are **measured from the simulation**, not copied from
  parameters.
- Real-tornado ranges are literature values (radar wind-peak estimates,
  photo/video morphometry); the percentage is a range hit rate.

## 9. Relation to the repository

- `1.1209·R0` — the Burgers–Rott number from the repository README — is
  reproduced;
- φ multipliers: `Γ₂/Γ₁ = 1/φ`, `SCALE = φ^k` as the φ-seed and the 24→48→96
  ladder;
- the code is autonomous and does not touch `python -m lab.pipeline`.
