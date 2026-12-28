#!/usr/bin/env python3
"""verify_merge.py: prove which LoRA adapters are already inside the weights.

    python train_kit/verify_merge.py --model train_kit/work/merged

Downloads the pinned base (unsloth/gemma-3-1b-it), recomputes
base -> +A1 -> +A2 with the exact bf16 rounding PEFT uses, and compares
every element with the shipped weights. It also fits W - W_base against
the two LoRA deltas (c1, c2). For a single merge, c1 and c2 are close to 1;
for a double merge they are close to 2.

Result on the repository's Model/: 100% of elements bit-exact. Both
adapters are merged exactly once.
"""
from __future__ import annotations

import argparse
from pathlib import Path

from kit_common import (ADAPTERS, BASE_REPO, BASE_REVISION, BASE_SHA256,
                        WORK_DIR, read_json, sha256_of, write_json)


def lora_delta(adapter: dict, module: str, scale: float):
    a = adapter[f"base_model.model.{module}.lora_A.weight"].float()
    b = adapter[f"base_model.model.{module}.lora_B.weight"].float()
    return scale * (b @ a)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--model", type=Path, default=WORK_DIR / "merged")
    ap.add_argument("--base-dir", type=Path, default=WORK_DIR / "base")
    args = ap.parse_args()

    import torch
    from huggingface_hub import hf_hub_download
    from safetensors.torch import load_file

    base_file = Path(hf_hub_download(BASE_REPO, "model.safetensors",
                                     revision=BASE_REVISION,
                                     local_dir=args.base_dir))
    if sha256_of(base_file) != BASE_SHA256:
        raise ValueError("downloaded base sha256 does not match the pinned one")

    base = load_file(base_file)
    merged = load_file(args.model / "model.safetensors")
    adapters, scales = {}, {}
    for name, info in ADAPTERS.items():
        cfg = read_json(info["config"])
        adapters[name] = load_file(info["weights"])
        scales[name] = cfg["lora_alpha"] / cfg["r"]

    modules = sorted({k.split(".lora_")[0][len("base_model.model."):]
                      for k in adapters["A1"]})
    exact = total = 0
    coefs = []
    for module in modules:
        key = module + ".weight"
        w0, w = base[key], merged[key]
        d1 = lora_delta(adapters["A1"], module, scales["A1"])
        d2 = lora_delta(adapters["A2"], module, scales["A2"])
        replay = ((w0.float() + d1).to(torch.bfloat16).float() + d2).to(torch.bfloat16)
        exact += (replay == w).sum().item()
        total += w.numel()
        obs = (w.float() - w0.float()).flatten()
        x = torch.stack([d1.flatten(), d2.flatten()], 1)
        coefs.append(torch.linalg.lstsq(x, obs.unsqueeze(1)).solution.flatten())

    untouched = [k for k in merged
                 if not torch.equal(merged[k], base[k])
                 and k not in {m + ".weight" for m in modules}]
    c = torch.stack(coefs)
    report = {
        "lora_modules": len(modules),
        "bit_exact_vs_base_plus_A1_plus_A2": round(exact / total, 6),
        "fit_coef_A1_mean": round(c[:, 0].mean().item(), 3),
        "fit_coef_A2_mean": round(c[:, 1].mean().item(), 3),
        "changed_non_lora_tensors": untouched,
    }
    report["verdict"] = (
        "MERGED_ONCE: A1 and A2 are already inside the weights; do not merge them again"
        if report["bit_exact_vs_base_plus_A1_plus_A2"] > 0.999
        else "NOT_MATCHING: inspect before merging")
    write_json(args.model / "verify_merge_report.json", report)
    for k, v in report.items():
        print(f"[verify] {k}: {v}")


if __name__ == "__main__":
    main()
