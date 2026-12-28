"""Shared paths and helpers for the Tornado training kit.

The kit lives in `ml-direction/Gemini - Tornado/train_kit/` and reads the
repository layout next to it:

    ../Model/model.volNNN          merged weights (base + A1 + A2), byte slices
    ../JSON/aux.*.json             config / tokenizer / generation config
    ../JSON/jsonl/*.jsonl          corpora and evaluation sets
    ../Lora files/*.safetensors    the two LoRA adapters (already merged)
"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

KIT_DIR = Path(__file__).resolve().parent
ROUND_DIR = KIT_DIR.parent
VOLUMES_DIR = ROUND_DIR / "Model"
JSON_DIR = ROUND_DIR / "JSON"
JSONL_DIR = JSON_DIR / "jsonl"
LORA_DIR = ROUND_DIR / "Lora files"
WORK_DIR = KIT_DIR / "work"
DATA_DIR = KIT_DIR / "data"

BASE_REPO = "unsloth/gemma-3-1b-it"
BASE_REVISION = "5b11413a10db4e486ef16a20101fd028f8f2499c"
BASE_SHA256 = "3d4ef8d71c14db7e448a09ebe891cfb6bf32c57a9b44499ae0d1c098e48516b6"
MERGED_SHA256 = "b3c434bcf95d5f5da9b958dd8b01f5617876fd6f108c0d0db0fd937f9506d4c2"

ADAPTERS = {
    "A1": {
        "weights": LORA_DIR / "adapter_model.safetensors",
        "config": JSON_DIR / "adapter_config.json",
        "role": "RCDA-9 monograph corpus (trained on the base)",
    },
    "A2": {
        "weights": LORA_DIR / "adapter_model (1).safetensors",
        "config": JSON_DIR / "adapter_config (1).json",
        "role": "tornado corpus (trained on base + A1)",
    },
}


def sha256_of(path: Path, buf: int = 1 << 22) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(buf), b""):
            h.update(chunk)
    return h.hexdigest()


def read_json(path: Path) -> dict:
    return json.loads(Path(path).read_text(encoding="utf-8"))


def write_json(path: Path, data: dict) -> None:
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    Path(path).write_text(json.dumps(data, indent=1, ensure_ascii=False),
                          encoding="utf-8")


def pick_device_dtype(requested: str = "auto"):
    """bf16 on GPUs that support it (L4, A10G, A100, L40S), fp32 elsewhere.

    The free T4 has no native bf16, and Gemma3 overflows in fp16, so fp32
    is the safe choice there.
    """
    import torch

    if torch.cuda.is_available():
        device = "cuda"
    elif getattr(torch.backends, "mps", None) and torch.backends.mps.is_available():
        device = "mps"
    else:
        device = "cpu"
    if requested != "auto":
        return device, getattr(torch, requested)
    if device == "cuda" and torch.cuda.is_bf16_supported():
        return device, torch.bfloat16
    return device, torch.float32
