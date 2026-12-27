# 🌪️ Tornado Master-Net — Gemma3-1B-IT trained on the tornado master equation

> The first trained model of the [`ml-direction`](../README.md): the
> [RCDA-9 methodology](https://github.com/wild8highlander/rmt-llm-research/tree/main/neural_lab/Gemma3-1B-IT)
> applied to **this** laboratory on the real `unsloth/gemma-3-1b-it`
> (snapshot `5b11413a10db4e486ef16a20101fd028f8f2499c`, sha256
> `3d4ef8d7…` — verified). Two LoRA arms in a chain, one frozen
> evaluator, and the final merged model shipped as a self-assembling
> split-volume archive — 21 volumes, each ≤ 100 MB, every byte SHA-256
> pinned. Full report: [`REPORT.md`](REPORT.md).

---

## The two-phase program

```
PHASE 1 (rmt-llm-research methodology)         PHASE 2 (this repo, TORNADO-9)
─────────────────────────────────────          ─────────────────────────────────
spectral probe on the real Gemma               tornado formula corpus distilled
  → writers L10/L11/L12 replicated             from Tornado Master-Phys.py
base evaluator                                 merge base + A1 → merged_a1
  → ρ_bad 0.60, PPL 10.9, QA 9/57              LoRA A2 on the tornado corpus
RCDA-9 monograph-corpus LoRA (A1)              evaluator: base / a1 / tornado
  → 285 steps, resumable                       merge_chain base+A1+A2 → final
full evaluator on A1                           split volumes ≤ 100 MB + SHA256
```

The phase-1 arm (A1) is the kit's own RCDA-9 formula round re-run
end-to-end — it makes the base model **more effective** (the anti-loop
intervention). The phase-2 arm (A2) then teaches the resulting model the
**tornado master equation**: 77 semantic chunks distilled from
`lab/tornado_master_equation_united/Tornado Master-Phys.py` (234 public
symbols, SECTION-tagged), 21 RULE lines with module-read constants, 159
computed pairs `func(params) => result` produced by executing the physics
file itself, plus formula-dense prose from the lab documents and a
description of `universal_tornado_net.json`.

## The measured record (one evaluator, one protocol)

The frozen protocol: 20 bad + 20 good prompts, raw completion, greedy 192
tokens, 4-gram loop threshold 0.5; KL and PPL on 5 control texts; tornado
val PPL on 35 held-out blocks; QA on held-out parameter grids (66 tornado
pairs; 57 monograph pairs for the base/phase-1 reference rows).

| metric | base | A1 (phase 1) | A2 tornado (phase 2) |
|---|---|---|---|
| ρ_bad | 0.60 | **0.05** | 0.35 |
| loop_share (bad) | 0.562 | **0.162** | 0.352 |
| fully repaired (of 12 hard) | — | **11** | 8 |
| KL(base‖arm) | 0.000 | **0.074** | 0.106 |
| PPL control | 10.9 | 10.5 | **9.9** |
| tornado val PPL (35 blocks) | 91.39 | 41.84 | **24.37** |
| tornado QA exact | — | 4/66 | **7/66** |
| tornado QA partial | — | 5/66 | **13/66** |
| tornado QA mean rel. err | — | ~1.2·10⁸ | **2.14** |

Reads:

- **Phase 1 replicates RCDA-9** on this machine: ρ_bad 0.60 → 0.05,
  11/12 repaired, KL 0.074, PPL 10.5, held-out corpus PPL −73 %, QA
  4/57 — the committed kit numbers were genuine.
- **The −73 % law reproduces on the tornado corpus**: tornado val PPL
  91.39 → 24.37 (−73.3 %) — the same magnitude the kit measured on its
  monographs. The model learns the *form* of the tornado theory.
- **The arithmetic moves from garbage to ballpark**: QA mean relative
  error collapses from ~10⁸ (base/A1: numbers unrelated to the question)
  to 2.14 (A2: answers in the right range, exact match 7/66).
- **The migration law is documented, not hidden**: part of the loop
  defect re-emerges under the second edit (ρ_bad 0.05 → 0.35, repaired
  11 → 8) — exactly the defect-migration behaviour the kit records for
  every edit geometry; control PPL still improves (9.9, best of all
  arms). The chain trade-off is honest: A2 buys tornado knowledge at a
  partial anti-loop price.

Every number is a field of a committed JSON under
[`results/`](results/) — nothing hand-typed.

## What lives here

| Path | Contents |
|---|---|
| [`data/`](data/) | the TORNADO-9 formula corpus: val split, held-out QA, stats, manifest (SHA-256 pinned; train files regenerate via `scripts/build_tornado_corpus.py`) |
| [`configs/`](configs/) | LlamaFactory LoRA config (RCDA-9 geometry: r=8, all-linear, pt-stage) |
| [`scripts/`](scripts/) | corpus builder, pipelines, merge + chain-merge, split, assembler, evaluator runners |
| [`results/`](results/) | probe + evaluator JSONs for base / a1 / tornado arms, cross-arm summary |
| [`model_volumes/volumes/`](model_volumes/volumes/) | `manifest.json` + `SHA256SUMS.txt` (the 21 volumes themselves ship in the GitHub Release) |
| [`ci/tornado_model_ci.yml`](ci/tornado_model_ci.yml) | the one-click reproducible run (see below) |

## The split-volume model (≤ 100 MB per volume)

The merged final model (base + A1 + A2, bf16, 1 999 811 208 bytes,
sha256 `b3c434bc…`) is distributed as byte volumes — the same
self-assembling pattern as the kit's `Model — Z`:

```text
model.vol000 … model.vol020      (20 × 95 MB + 7.5 MB tail)
aux.tokenizer.json, aux.tokenizer_config.json
SHA256SUMS.txt                   sha256 of every volume
manifest.json                    sizes, order, provenance
```

Reassemble and load (two commands):

```bash
python3 scripts/assemble.py --volumes model_volumes/volumes/ --out merged/
# or, without touching a blob:
python3 -c "import sys; sys.path.insert(0,'scripts'); \
  from assemble import load_tornado_model; \
  model, tok = load_tornado_model('model_volumes/volumes/')"
```

Then use it for tornado formula study:

```python
ids = tok("design_circulation(radius=300, u_max=60, rc=50) =>",
          return_tensors="pt").input_ids
out = model.generate(ids, max_new_tokens=24, do_sample=False)
print(tok.decode(out[0][ids.shape[1]:], skip_special_tokens=True))
```

The volumes ship with the [GitHub Release](../../releases) created by the
CI workflow (the repository stays light); `SHA256SUMS.txt` and
`manifest.json` are committed here for verification. The two LoRA
adapters alone (A1, A2 — ~26 MB each) also apply directly to any copy of
the pinned base snapshot via `peft`.

## Reproduce in one click

Move the workflow into place (the authoring app cannot write
`.github/workflows/`), then run it from the Actions tab:

```bash
mkdir -p .github/workflows
git mv ml-direction/tornado-master-net/ci/tornado_model_ci.yml \
       .github/workflows/tornado_model_ci.yml
git commit -m "TORNADO-9: activate the CI workflow" && git push
# Actions -> "TORNADO-9 tornado model" -> Run workflow  (~3.5-4.5 h, CPU)
```

Or locally:

```bash
export LAB1_DIR=/tmp/t9-lab1 NET_DIR=$PWD   # + GEMMA_MODEL at the base snapshot
bash scripts/run_phase1.sh                  # probe + base eval + A1 + eval
bash scripts/run_phase2.sh                  # tornado corpus + A2 + evals + volumes
```

## Provenance & honesty

- The base snapshot is hash-pinned (`5b11413a…`, file sha256
  `3d4ef8d7…` — re-verified byte-exact on this machine); the probe
  re-run replicated the kit's writers (L10/L11/L12, z_diff 212.6 /
  219.8 / 205.1) and the base evaluator replicated ρ_bad 0.60 / PPL
  10.9 / monograph val PPL 369.2 / QA 9-57 — the historical numbers are
  genuine.
- Budget honesty: 285/231 training steps, LoRA r8 all-linear, CPU-only
  box (2 cores / 4 GB RAM, no GPU). Effect sizes at CPU budget are
  run-dependent; the evaluator JSONs are the record, magnitudes are not
  run-stable — the signs are the claim.
- The tornado QA numbers are measured on a held-out parameter grid the
  arms never saw. A research instrument, not a forecasting tool.
- Gemma license terms apply to the redistributed weights.
