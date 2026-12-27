#!/usr/bin/env python3
"""merge_chain.py — build the final tornado model in ONE pass (disk-lean).

base -> +A1 (monograph-corpus LoRA) -> +A2 (tornado-corpus LoRA) -> merged_final

Applying both adapters sequentially to the untouched base is exactly
equivalent to merge(base+A1) then merge(+A2), but writes a single
model.safetensors — half the peak disk of the two-step chain.
"""
from __future__ import annotations

import argparse
import json
import time
from pathlib import Path


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--base", required=True)
    ap.add_argument("--adapters", nargs="+", required=True,
                    help="adapter dirs applied in order")
    ap.add_argument("--out", required=True)
    ap.add_argument("--dtype", default="bfloat16")
    args = ap.parse_args()

    import torch
    from peft import PeftModel
    from transformers import AutoModelForCausalLM, AutoTokenizer

    t0 = time.time()
    print(f"[merge-chain] base={args.base}", flush=True)
    for i, a in enumerate(args.adapters):
        print(f"[merge-chain]   +adapter[{i}]={a}", flush=True)
    model = AutoModelForCausalLM.from_pretrained(
        args.base, dtype=getattr(torch, args.dtype))
    for a in args.adapters:
        model = PeftModel.from_pretrained(model, a)
        model = model.merge_and_unload()
    out = Path(args.out)
    model.save_pretrained(out, safe_serialization=True)
    tok = AutoTokenizer.from_pretrained(args.base)
    tok.save_pretrained(out)
    prov = {
        "base": str(args.base),
        "adapters_in_order": list(args.adapters),
        "dtype": args.dtype,
        "params": int(sum(p.numel() for p in model.parameters())),
        "merged_at": time.strftime("%Y-%m-%dT%H:%M:%S"),
    }
    (out / "merge_provenance.json").write_text(
        json.dumps(prov, indent=1), encoding="utf-8")
    size = (out / "model.safetensors").stat().st_size
    print(f"[merge-chain] done in {time.time()-t0:.0f}s — {size/1e9:.2f} GB",
          flush=True)


if __name__ == "__main__":
    main()
