#!/usr/bin/env bash
# run_phase2.sh — PHASE 2 of the TORNADO-9 program: the tornado-lab
# integration. Expects PHASE 1 artifacts (A1 adapter + base eval + probe)
# and this repo's TORNADO-9 round dir (corpus + configs + scripts).
# Fetches the evaluator toolkit from rmt-llm-research (single source of
# truth) and patches the two data filenames for the tornado round.
# Every stage is resumable; re-running skips finished work.
set -euo pipefail

NET_DIR="${NET_DIR:?set NET_DIR to ml-direction/tornado-master-net}"
KIT="${KIT_DIR:-}"
if [ -z "$KIT" ]; then
  if [ ! -d "$NET_DIR/../../.kit/rmt-llm-research" ]; then
    git clone --depth 1 https://github.com/wild8highlander/rmt-llm-research.git \
      "$NET_DIR/../../.kit/rmt-llm-research"
  fi
  KIT=$(find "$NET_DIR/../../.kit/rmt-llm-research" -maxdepth 5 -type d -name "R - CDA — 8" | head -1)
fi

# the evaluator toolkit (rcda9_lab + stage4_eval + marchenko_pastur)
cp "$KIT/scripts/rcda9_lab.py" "$NET_DIR/scripts/rcda9_lab.py"
cp "$KIT/scripts/stage4_eval.py" "$NET_DIR/scripts/stage4_eval.py"
cp "$KIT/scripts/marchenko_pastur.py" "$NET_DIR/scripts/marchenko_pastur.py"
sed -i 's/"formula_qa_heldout.jsonl"/"tornado_qa_heldout.jsonl"/;
        s/"formula_corpus_val.txt"/"tornado_corpus_val.txt"/' \
    "$NET_DIR/scripts/rcda9_lab.py"

cd "$NET_DIR"
for stage in corpus merge_a1 train eval_a1 eval_tornado summary package; do
  echo "== PHASE2 stage: $stage =="
  python3 scripts/tornado_pipeline.py --stage "$stage"
done

echo "PHASE2_DONE"
