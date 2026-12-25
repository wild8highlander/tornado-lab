# Tornado Lab — visualization console (app/)

Standalone cinematic console for the physics of the repository.
Vite + React + three.js (TypeScript, strict).  **The storm scene is a
visualization; every number in the panels is computed in the browser from the
same formulas as the certified Python modules** — no magic constants.

## Physics twins (verified against the committed protocols)

| Browser twin | Python source | Selftest |
| --- | --- | --- |
| `src/physics/needles.ts` | `lab/pi_needles.py` (2.7) | reproduces the certificate γ = 1.3728838912813e-3 s⁻¹ to 1e-9 |
| `src/physics/vortex_core.ts` | `lab/vortex_core_stability.py` (2.8) | re-parses `lab/data/stage11_vortex_core.json` and asserts every per-mode growth rate to 1e-12 |
| `src/physics/lattice_eigen.ts` | `lab/lattice_eigen.py` (2.10) | re-parses `lab/data/stage2_lattice_eigen.json` |
| `src/physics/analytical_invariants.selftest.ts` | `research/analytical_study/` (2.11 addendum) | asserts the exact analytical consequences of 2.7/2.8: scale invariance of γ/S_θ, Q₁ ≈ 936.9, golden-step multipole suppression, the screw trace invariant η_lat + η_heave = 2, and Q₁ invariance under a trunk flare |

```bash
cd app
npm ci                # install from the lockfile
npm run selftest      # twins + analytical invariants against the committed Python protocols
npm run build         # tsc --noEmit && vite build
npm run dev           # http://localhost:5173
```

## Layout

| Path | Role |
|---|---|
| `index.html`, `src/main.tsx` | Entry page and React root |
| `src/components/LabApp.tsx` | Certified panels, controls, RU/EN text and metrics |
| `src/components/SceneCanvas.tsx` | Canvas mount and camera/render loop |
| `src/scene/` | Procedural three.js scene: funnel, environment, vortex field, weather, textures, ground swirl, certified overlay |
| `src/physics/*.ts` | Certified browser twins of the Python modules; each has a `*.selftest.ts` run by `npm run selftest` |
| `src/i18n.ts`, `src/styles.css` | Interface strings (RU/EN) and styles |
| `public/` | Sprite/texture assets (`baku/` funnel and sky sprites, Perlin noise) |
| `package.json`, `package-lock.json`, `vite.config.ts`, `tsconfig.json` | Toolchain and strict TypeScript configuration |

The numerical laboratory behind these twins is documented in
[`../lab/README.md`](../lab/README.md); the repository overview is
[`../README.md`](../README.md).

## What is in the scene

- **Funnel**: dark shell + emissive dust core + mist sheath — a GLSL port of
  the official three.js *vfx tornado* example technique
  (`examples/webgpu_tsl_vfx_tornado.html`, MIT), extended with trunk-wander
  bending (2.3b language: wander max 405.6 m / mean 251.7 m).
- **Environment**: storm sky dome, cloud deck, wall cloud, horizon banks,
  procedural dirt ground with exponential fog.
- **Vortex field**: dust sheath and instanced tumbling debris on the Rankine
  rotation profile (solid body inside the core, Ω ∝ 1/r² outside) — the same
  family the 2.6 constructed state and the 2.7 gauge use.
- **Weather**: shear-tilted rain streaks; lightning scheduler (renewal process,
  3–9 s) driving point-light pulses and bloom spikes.
- **Certified overlays**: the needle antenna (30 stations × n_θ, golden collar
  step 458/1200, length π/30·R_c), the Moore track ruler (true metres along
  track), and the ghost trunk (Goldstone mode, linear drift) vs the live trunk
  (decay e^{−γt}, offset (w₀/γ)(1 − e^{−γt})).  Radar mode hides the steel —
  the antenna's first angular moment is zero, so it is invisible to the radar
  comparison — and switches to a nadir view.
- **Camera**: orbit + slow auto-rotate in the lab view, storm chase along the
  track while the run plays, gentle shake; honours `prefers-reduced-motion`.

## Honesty notes

- The scene never feeds the physics: it only *draws* the certified laws.
- Cₙ = 1 is a declared closure, not a measurement on Moore.
- R_c is the couplet proxy (half the KTLX separation), not a damage width; P4
  stays open.
- The 2.8 modal closure σ_m = g₀ − ν(k²+m²) − d_m + cross_m is the declared
  reduced-order harness of `lab/vortex_core_stability.py`; the scenario
  ranking is not evidence about real tornadoes.
- Bundled `public/perlin-rgb-256.png` comes from the MIT-licensed three.js
  example repository (`examples/textures/noises/perlin`).
