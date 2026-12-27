#!/usr/bin/env bash
# run_phase1.sh — PHASE 1 of the TORNADO-9 program inside the CI runner
# (also runnable locally): the RCDA-9 methodology of rmt-llm-research
# applied to the real Gemma3-1B-IT, using the kit's own monograph corpus.
# Every stage is resumable; re-running skips finished work.
set -euo pipefail

LAB1_DIR="${LAB1_DIR:?set LAB1_DIR to the phase-1 round dir}"
KIT="${KIT_DIR:-}"
if [ -z "$KIT" ]; then
  # locate the kit inside a cloned rmt-llm-research
  KIT=$(find . -maxdepth 4 -type d -name "R - CDA — 8" | head -1)
fi

mkdir -p "$LAB1_DIR/scripts" "$LAB1_DIR/configs" "$LAB1_DIR/data"
cp "$KIT"/scripts/*.py "$LAB1_DIR/scripts/"
cp "$KIT"/configs/*.yaml "$LAB1_DIR/configs/"
cp "$KIT"/data/* "$LAB1_DIR/data/"

cd "$LAB1_DIR"
for stage in probe base_eval formulas_train eval_formulas summary; do
  echo "== PHASE1 stage: $stage =="
  python3 scripts/pipeline.py --stage "$stage"
done

echo "PHASE1_DONE"
