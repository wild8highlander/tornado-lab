#!/usr/bin/env python3
"""expand_model.py: grow the parameter count with identity-initialized blocks.

    python train_kit/expand_model.py --model train_kit/work/merged \
        --out train_kit/work/expanded --add-layers 8

Uses block expansion (as in LLaMA Pro). The model's 26 decoder layers are
split into N groups, and after each group a copy of the group's last layer
is inserted. Its two post-norm gains are set to -1. Gemma3's RMSNorm scales
by (1 + weight), so both sub-layer outputs are exactly 0 and every new block
starts as an exact identity: the expanded model produces the SAME logits
as the original (check it with --check). Training then fills in the new
capacity without destroying the knowledge from A1/A2.

Sliding/full attention types are written explicitly into config.layer_types
so that the original layers keep their attention type after renumbering.

Each new layer adds ~26.8M parameters (8 layers: 1.0B -> ~1.21B).
Works on raw safetensors, so it needs no GPU and little RAM.
"""
from __future__ import annotations

import argparse
import re
import shutil
from pathlib import Path

from kit_common import WORK_DIR, read_json, write_json

# Gemma RMSNorm multiplies by (1 + weight). weight = -1 on both post-norms
# makes the block output exactly 0, so the block is an identity. Zeroing
# o_proj/down_proj does NOT work: the post-norm rescales any tiny update back
# to full magnitude, and the first optimizer step destroys the model.
GATED_NORMS = ("post_attention_layernorm.weight", "post_feedforward_layernorm.weight")
LAYER_RE = re.compile(r"^model\.layers\.(\d+)\.(.+)$")


def insertion_points(n_layers: int, n_new: int) -> list[int]:
    """Indices of the original layers after which a new block is inserted."""
    return [((g + 1) * n_layers) // n_new - 1 for g in range(n_new)]


def expand(model_dir: Path, out: Path, n_new: int) -> dict:
    import torch
    from safetensors.torch import load_file, save_file
    from transformers import AutoConfig

    cfg = AutoConfig.from_pretrained(model_dir)
    n_layers = cfg.num_hidden_layers
    old_types = list(cfg.layer_types)
    after = set(insertion_points(n_layers, n_new))

    state = load_file(model_dir / "model.safetensors")
    per_layer: dict[int, dict[str, torch.Tensor]] = {}
    new_state: dict[str, torch.Tensor] = {}
    for key, tensor in state.items():
        m = LAYER_RE.match(key)
        if m:
            per_layer.setdefault(int(m.group(1)), {})[m.group(2)] = tensor
        else:
            new_state[key] = tensor

    new_types, origin, j = [], [], 0
    for i in range(n_layers):
        for name, t in per_layer[i].items():
            new_state[f"model.layers.{j}.{name}"] = t
        new_types.append(old_types[i])
        origin.append(f"orig:{i}")
        j += 1
        if i in after:
            for name, t in per_layer[i].items():
                copy = torch.full_like(t, -1.0) if name in GATED_NORMS else t.clone()
                new_state[f"model.layers.{j}.{name}"] = copy
            new_types.append(old_types[i])
            origin.append(f"new:copy_of_{i}")
            j += 1

    out.mkdir(parents=True, exist_ok=True)
    save_file({k: v.contiguous() for k, v in new_state.items()},
              out / "model.safetensors", metadata={"format": "pt"})
    for f in model_dir.iterdir():
        if f.name not in {"model.safetensors", "config.json"} and f.is_file():
            shutil.copyfile(f, out / f.name)

    raw_cfg = read_json(model_dir / "config.json")
    raw_cfg["num_hidden_layers"] = j
    raw_cfg["layer_types"] = new_types
    raw_cfg.pop("sliding_window_pattern", None)
    write_json(out / "config.json", raw_cfg)

    old_params = sum(t.numel() for t in state.values())
    new_params = sum(t.numel() for t in new_state.values())
    new_idx = [k for k, o in enumerate(origin) if o.startswith("new")]
    info = {
        "method": "block expansion, identity init (post-norm gain 1+w = 0)",
        "source": str(model_dir),
        "layers_before": n_layers,
        "layers_after": j,
        "new_layer_indices": new_idx,
        "layer_origin": origin,
        "params_before": old_params,
        "params_after": new_params,
    }
    write_json(out / "expansion.json", info)
    print(f"[expand] layers {n_layers} -> {j}; params "
          f"{old_params / 1e9:.3f}B -> {new_params / 1e9:.3f}B")
    print(f"[expand] new (trainable) layers: {new_idx}")
    return info


def check_identity(model_dir: Path, expanded_dir: Path) -> None:
    import torch
    from transformers import AutoModelForCausalLM, AutoTokenizer

    tok = AutoTokenizer.from_pretrained(model_dir)
    text = "design_core_vorticity(u_max=40.0, rc=45.0) => zeta0 ="
    ids = tok(text, return_tensors="pt")
    logits = []
    for d in (model_dir, expanded_dir):
        m = AutoModelForCausalLM.from_pretrained(d, dtype=torch.bfloat16)
        m.eval()
        with torch.no_grad():
            logits.append(m(**ids).logits.float())
        del m
    diff = (logits[0] - logits[1]).abs().max().item()
    print(f"[expand] identity check: max |logit diff| = {diff:.3e}")
    if diff > 1e-3:
        raise SystemExit("[expand] expanded model is NOT identical to the source")
    print("[expand] OK: expanded model reproduces the original exactly")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--model", type=Path, default=WORK_DIR / "merged")
    ap.add_argument("--out", type=Path, default=WORK_DIR / "expanded")
    ap.add_argument("--add-layers", type=int, default=8)
    ap.add_argument("--check", action="store_true",
                    help="verify that logits are unchanged (loads both models)")
    args = ap.parse_args()
    expand(args.model, args.out, args.add_layers)
    if args.check:
        check_identity(args.model, args.out)


if __name__ == "__main__":
    main()
