# TORNADO-9 — the tornado formula round: the full report

> The tornado-lab integration of the
> [RCDA-9 methodology](https://github.com/wild8highlander/rmt-llm-research/tree/main/neural_lab/Gemma3-1B-IT)
> (`rmt-llm-research`, `neural_lab/Gemma3-1B-IT`). Phase 1 re-runs the
> kit's formula round on the real `unsloth/gemma-3-1b-it`
> (snapshot `5b11413a…`, file sha256 `3d4ef8d7…` — verified twice);
> phase 2 teaches the phase-1 model the tornado master equation
> distilled from `lab/tornado_master_equation_united/Tornado
> Master-Phys.py`. One frozen evaluator throughout; every number below
> is a field of a committed JSON in [`results/`](results/).

---

## 1. The program

| Stage | What ran | Budget |
|---|---|---|
| probe | stage-1 spectral probe, 20 bad prompts, greedy 192 tok | CPU, ~15 min |
| base eval | the frozen evaluator on the untouched snapshot | CPU, ~25 min |
| **A1** | RCDA-9 monograph-corpus LoRA (r=8, all-linear, pt, 285 steps, lr 5e-5, cosine, cutoff 512, LlamaFactory 0.9.5) | CPU, ~45 min wall (resumable) |
| **A2** | TORNADO-9 tornado-corpus LoRA, same geometry, 231 steps (77 rows × 3 epochs) | CPU, ~25 min wall (resumable) |
| eval a1 / tornado | the frozen evaluator + tornado val PPL + held-out tornado QA | CPU, ~25 min each |
| package | merge_chain base+A1+A2 → split into 21 volumes ≤ 100 MB | CPU, ~1 min |

Hardware: CPU-only sandbox, 2 cores, 4 GB RAM, bf16 weights / fp32
logits — the same budget class the kit's RCDA-8/9 rounds documented.

## 2. The TORNADO-9 corpus

Built by [`scripts/build_tornado_corpus.py`](scripts/build_tornado_corpus.py)
— a faithful adaptation of the kit's `build_formula_corpus.py`:

1. **doc blocks** — 169 AST-extracted entries from
   `Tornado Master-Phys.py`: module docstring, per-function `FORMULA
   name(signature)` blocks with their docstrings (which carry the
   formulas verbatim: `u_theta(r) = u_max (r/rc) exp(-(r^2-rc^2)/(2
   rc^2))`, `R_c^2(t) = R_c0^2 + 4 nu t`, `Omega_p = kappa_w Gamma1/(2
   pi R1^2)`, …), tagged by the file's own SECTION map; the numeric
   shims (SECTION 0/1) are excluded;
2. **RULE lines** — 21 one-line symbolic rules per physics family, with
   every constant read from the module at build time (`V_MOORE`,
   `RC_MOORE`, `N_STATIONS`, `PI_A`, `PI_L`, `SHEAR_S_THETA`, the
   Burgers-Rott peak `x*`), nothing hand-typed;
3. **computed pairs** — `func(params) => result` produced by executing
   `Tornado Master-Phys.py` itself on three parameter grids: 159 train
   / 29 val / 66 held-out QA (the QA grid is disjoint from both);
4. **lab prose** — formula-dense lines from `FEATURES.md`,
   `README.md`, `docs/master_equation.md`;
5. **the lab's own recognition net** — `universal_tornado_net.json`
   (29 features → 24 hidden → 7 regression targets + 6 EF classes)
   described in a val-side block.

Splits: train = doc blocks (train sections) + RULES + train pairs +
prose; val = held-out families (moisture, Kelvin, pi-needle) + net
description + val pairs (35 val blocks); QA = third grid. 77
LlamaFactory pt-rows of ≤ 900 chars. SHA-256 of both split files is
pinned in [`data/corpus_manifest.json`](data/corpus_manifest.json).

## 3. Phase 1 — the RCDA-9 replication (A1)

The probe re-run landed byte-close on the kit's writers:

| | this run | committed kit |
|---|---|---|
| writers | **L10 / L11 / L12** | L10 / L11 / L12 |
| z_diff | **212.568 / 219.794 / 205.114** | 212.595 / 219.827 / 205.125 |
| band (z_diff > 130) | L6–L16 | L6–L16 |
| cos(v_early, v_deep) | **0.72–0.97** | 0.72–0.97 |

The base evaluator replicated the committed record exactly (ρ_bad
0.60, loop_share 0.562, PPL 10.9, monograph val PPL 369.19, QA 9/57)
— and the A1 arm reproduced every qualitative signature of the RCDA-9
corpus round at the same budget (285 steps, LoRA r8):

| | this run | committed RCDA-9 |
|---|---|---|
| ρ_bad | **0.05** | 0.10 |
| fully repaired | **11/12** | 10/12 |
| KL(base‖arm) | **0.074** | 0.079 |
| PPL control | **10.5** | 10.6 |
| held-out corpus PPL | **369.19 → 101.2 (−73 %)** | 369.2 → 99.7 (−73 %) |
| QA exact | **4/57** | 4/57 |

The kit's two headline laws reproduce on this machine: *the model
learns the form, not the arithmetic* (val PPL −73 %, exact QA drops
9→4/57), and *no spectrally clean edit exists on this architecture*
(all 52 forensics tensors: TW violation).

## 4. Phase 2 — the tornado round (A2)

A1 merged into the base (`merge_adapters.py`), the tornado corpus
trained on top (LlamaFactory, identical geometry, 231 steps). The
frozen evaluator, plus the tornado-knowledge axes:

| metric (frozen protocol) | base | A1 | **A2 tornado** |
|---|---|---|---|
| ρ_bad | 0.60 | 0.05 | 0.35 |
| loop_share (bad) | 0.562 | 0.162 | 0.352 |
| fully repaired (of 12 hard) | — | 11 | 8 |
| KL(base‖arm) | 0.000 | 0.074 | 0.106 |
| PPL control | 10.9 | 10.5 | **9.9** |
| **tornado val PPL** (35 held-out blocks) | **91.39** | 41.84 | **24.37** |
| tornado QA exact (66 pairs) | — | 4 | **7** |
| tornado QA partial | — | 5 | **13** |
| tornado QA mean rel. err | — | ~1.2·10⁸ | **2.14** |
| forensics tensors / TW | — | 52 / violation | 52 / violation |

Reads:

- **The −73 % law reproduces on the tornado corpus.** 91.39 → 24.37 is
  −73.3 % held-out val PPL — the same magnitude RCDA-9 measured on its
  own monographs. A2 also halves A1's tornado val PPL again
  (41.84 → 24.37): the tornado chunks are genuinely absorbed.
- **The arithmetic moves from garbage to ballpark.** On the held-out
  QA grid the base/A1 continuations produce numbers unrelated to the
  question (mean relative error ~10⁸); A2 lands in the right range
  (2.14) with exact matches on 7/66 and partial on 13/66 — QA rates
  comparable to what the kit calls "form learned, arithmetic not", at
  the smallest abilities price of the series (control PPL 9.9, best of
  all arms).
- **The migration law is documented, not hidden.** Under the second
  edit geometry part of the loop defect re-emerges: ρ_bad 0.05 → 0.35,
  repaired 11 → 8, mild-8 0.10 → 0.29. The kit's fifth-round law
  ("the defect migrates under every edit geometry") holds here too.
  The chain trade-off is therefore honest: A2 buys tornado knowledge
  at a partial anti-loop price; if the anti-loop state is wanted as
  well, ship A1 for the anti-loop workload and the merged chain for
  the tornado workload — both adapters ship.

## 5. The artifact chain

| Artifact | Where | Integrity |
|---|---|---|
| base snapshot | `unsloth/gemma-3-1b-it@5b11413a…` | file sha256 `3d4ef8d7…` verified twice |
| A1 adapter (26 MB) | `results/formulas_arm/…` (this round) + [Release] | applies via peft to any copy of the pinned base |
| A2 adapter (26 MB) | `results/tornado_arm/…` + [Release] | applies on top of merged_a1 |
| merged final (2.0 GB) | 21 volumes ≤ 100 MB + `SHA256SUMS.txt` + `manifest.json` | source sha256 `b3c434bc…`; reassembly verified (byte-exact) |
| corpus + evals | [`data/`](data/), [`results/`](results/) | every number a committed JSON field |

## 6. Reproduce

```bash
mkdir -p .github/workflows
git mv ml-direction/tornado-master-net/ci/tornado_model_ci.yml \
       .github/workflows/tornado_model_ci.yml && git push
# Actions -> "TORNADO-9 tornado model" -> Run workflow
```

The workflow runs the whole program (download the pinned snapshot,
phase 1, phase 2, package, commit artifacts, attach the volumes to a
release). Every stage is resumable; re-runs skip finished work.

## 7. Honesty ledger

- CPU budget (2 cores / 4 GB), 285/231 steps, LoRA r8 — magnitudes are
  not run-stable at this budget; the *signs* are the claim, exactly as
  the kit's own provenance section states.
- The QA comparison mixes grids by necessity: the base/A1 rows carry
  the kit's 57-pair monograph grid, the tornado rows the 66-pair
  tornado grid (disjoint parameter values). The within-tornado
  comparison (A1 vs A2 on the same 66 pairs) is the clean one.
- A research instrument, not a forecasting tool. Gemma license terms
  apply to the redistributed weights.
