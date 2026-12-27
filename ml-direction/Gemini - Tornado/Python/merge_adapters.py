#!/usr/bin/env python3
"""merge_adapters.py — build the merged snapshots of the TORNADO-9 chain.

Chain: base (unsloth/gemma-3-1b-it) --merge A1--> merged_a1 --merge A2--> merged_final

  A1 = phase-1 RCDA-9 monograph-corpus LoRA (the rmt-llm-research arm,
       trained by lab1/scripts/pipeline.py --stage formulas_train)
  A2 = phase-2 tornado-corpus LoRA (trained on top of merged_a1)

Usage:
  merge_adapters.py --base BASE_DIR --adapter A1_DIR --out merged_a1
  merge_adapters.py --base merged_a1 --adapter A2_DIR --out merged_final
"""
from __future__ import annotations

import argparse
import json
import shutil
import time
from pathlib import Path


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--base", required=True)
    ap.add_argument("--adapter", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--dtype", default="bfloat16")
    args = ap.parse_args()

    import torch
    from peft import PeftModel
    from transformers import AutoModelForCausalLM, AutoTokenizer

    t0 = time.time()
    print(f"[merge] base={args.base} adapter={args.adapter} -> {args.out}",
          flush=True)
    model = AutoModelForCausalLM.from_pretrained(args.base,
                                                 dtype=getattr(torch, args.dtype))
    model = PeftModel.from_pretrained(model, args.adapter)
    model = model.merge_and_unload()
    out = Path(args.out)
    model.save_pretrained(out, safe_serialization=True)
    tok = AutoTokenizer.from_pretrained(args.base)
    tok.save_pretrained(out)
    # provenance
    prov = {
        "base": str(args.base),
        "adapter": str(args.adapter),
        "dtype": args.dtype,
        "params": int(sum(p.numel() for p in model.parameters())),
        "merged_at": time.strftime("%Y-%m-%dT%H:%M:%S"),
    }
    (out / "merge_provenance.json").write_text(
        json.dumps(prov, indent=1), encoding="utf-8")
    size = (out / "model.safetensors").stat().st_size
    print(f"[merge] done in {time.time()-t0:.0f}s — {size/1e9:.2f} GB",
          flush=True)


if __name__ == "__main__":
    main()
