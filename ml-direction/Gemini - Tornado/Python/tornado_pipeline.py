#!/usr/bin/env python3
"""tornado_pipeline.py — the TORNADO-9 phase-2 orchestrator (resumable).

Chain of the two-phase training program:

  PHASE 1 (rmt-llm-research methodology, lab1/):
    base -> [RCDA-9 monograph-corpus LoRA A1] -> part9_eval_{base,formulas}
    (run by lab1/scripts/pipeline.py --stage probe --stage base_eval
     --stage formulas_train --stage eval_formulas --stage summary)

  PHASE 2 (tornado-lab integration, this file, resumable stages):
    1. corpus   — rebuild check of the TORNADO-9 corpus (build_tornado_corpus)
    2. merge_a1 — merge base + A1 -> merged_a1 (merge_adapters.py)
    3. train    — llamafactory LoRA A2 on the tornado corpus (resume-safe)
    4. eval_a1  — stage4_eval.py --tag a1    (A1 on base, tornado val/QA)
    5. eval_tor — stage4_eval.py --tag tornado --model merged_a1 --lora A2
    6. summary  — summary_tornado.json (base vs a1 vs tornado)
    7. package  — merge final + split volumes <= 100 MB + SHA256SUMS

Usage: python3 scripts/tornado_pipeline.py [--stage NAME]
"""
from __future__ import annotations

import argparse
import glob
import json
import os
import subprocess
import sys
from pathlib import Path

WORK = Path(__file__).resolve().parent.parent
RES = WORK / "results"
LAB1 = Path(os.environ.get("LAB1_DIR", "/home/z/my-project/work/lab1"))
BASE = os.environ.get(
    "GEMMA_MODEL",
    "/home/z/.cache/hf/hub/models--unsloth--gemma-3-1b-it/snapshots/"
    "5b11413a10db4e486ef16a20101fd028f8f2499c")
MERGED_A1 = WORK / "merged_a1"
MERGED_FINAL = WORK / "merged_final"
A1_DIR = LAB1 / "results" / "formulas_arm" / "gemma3_formula_lora"
A2_DIR = RES / "tornado_arm" / "gemma3_tornado_lora"
PY = sys.executable


def sh(cmd, timeout=None):
    print(f"\n=== RUN: {' '.join(map(str, cmd))}", flush=True)
    sys.stdout.flush()
    env = dict(os.environ)
    env.setdefault("HF_HOME", "/home/z/.cache/hf")
    env.setdefault("HF_HUB_OFFLINE", "1")
    env.setdefault("TOKENIZERS_PARALLELISM", "false")
    r = subprocess.run(cmd, cwd=WORK, env=env)
    return r.returncode


def latest_ckpt(out_dir: Path):
    cks = sorted(glob.glob(str(out_dir / "checkpoint-*")),
                 key=lambda p: int(p.rsplit("-", 1)[-1]))
    return cks[-1] if cks else None


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", default=None)
    args = ap.parse_args()

    def stage(name):
        return args.stage in (None, name)

    # 1. corpus --------------------------------------------------------------
    if stage("corpus") and not (WORK / "data" / "tornado_corpus.jsonl").exists():
        sh([PY, str(WORK / "scripts" / "build_tornado_corpus.py")])

    # 2. merge A1 ------------------------------------------------------------
    if stage("merge_a1") and A1_DIR.exists() and \
            not (MERGED_A1 / "model.safetensors").exists():
        sh([PY, "scripts/merge_adapters.py", "--base", BASE,
            "--adapter", str(A1_DIR), "--out", str(MERGED_A1)])

    # 3. tornado LoRA A2 (llamafactory, auto-resume) --------------------------
    a2_done = (A2_DIR / "adapter_model.safetensors").exists()
    if stage("train") and not a2_done and (MERGED_A1 / "model.safetensors").exists():
        cmd = ["llamafactory-cli", "train", "configs/sft_tornado_cpu.yaml",
               f"model_name_or_path={MERGED_A1}"]
        ck = latest_ckpt(A2_DIR)
        if ck:
            cmd += [f"resume_from_checkpoint={ck}"]
        sh(cmd)
        a2_done = (A2_DIR / "adapter_model.safetensors").exists()

    # 4. eval a1 (A1 alone on the base, against tornado val/QA) ---------------
    if stage("eval_a1") and A1_DIR.exists() and \
            not (RES / "part9_eval_a1.json").exists():
        sh([PY, "scripts/stage4_eval.py", "--tag", "a1",
            "--lora", str(A1_DIR)])

    # 5. eval tornado (A2 on merged_a1) ---------------------------------------
    if stage("eval_tornado") and a2_done and \
            not (RES / "part9_eval_tornado.json").exists():
        sh([PY, "scripts/stage4_eval.py", "--tag", "tornado",
            "--model", str(MERGED_A1), "--lora", str(A2_DIR)])

    # 6. summary --------------------------------------------------------------
    if stage("summary"):
        ok = (RES / "part9_eval_base.json").exists() and \
             (RES / "part9_eval_a1.json").exists() and \
             (RES / "part9_eval_tornado.json").exists()
        if ok and not (RES / "summary_tornado.json").exists():
            sh([PY, "scripts/summary_tornado.py"])

    # 7. package --------------------------------------------------------------
    if stage("package") and (RES / "summary_tornado.json").exists():
        if not (MERGED_FINAL / "model.safetensors").exists():
            # one-pass chain merge: base + A1 + A2 -> merged_final
            # (halves the peak disk vs the two-step chain)
            sh([PY, "scripts/merge_chain.py", "--base", BASE,
                "--adapters", str(A1_DIR), str(A2_DIR),
                "--out", str(MERGED_FINAL)])
            # the intermediate snapshot is no longer needed
            if (MERGED_A1 / "model.safetensors").exists() and \
                    (MERGED_FINAL / "model.safetensors").exists():
                import shutil
                shutil.rmtree(MERGED_A1, ignore_errors=True)
                print("[package] freed merged_a1 (chain merge keeps only "
                      "the final snapshot)", flush=True)
        vol = WORK / "model_volumes"
        if not (vol / "volumes" / "SHA256SUMS.txt").exists():
            sh([PY, "scripts/split_model.py", "--model", str(MERGED_FINAL),
                "--out", str(vol)])

    state = {
        "corpus": (WORK / "data" / "tornado_corpus.jsonl").exists(),
        "merged_a1_or_final":
            (MERGED_A1 / "model.safetensors").exists()
            or (MERGED_FINAL / "model.safetensors").exists(),
        "a2_adapter": (A2_DIR / "adapter_model.safetensors").exists()
        if A2_DIR.exists() else False,
        "eval_a1": (RES / "part9_eval_a1.json").exists(),
        "eval_tornado": (RES / "part9_eval_tornado.json").exists(),
        "summary": (RES / "summary_tornado.json").exists(),
        "volumes": (WORK / "model_volumes" / "volumes" / "SHA256SUMS.txt").exists(),
    }
    print("\nSTATE: " + json.dumps(state), flush=True)
    if all(state.values()):
        print("TORNADO_PIPELINE_DONE", flush=True)


if __name__ == "__main__":
    main()
