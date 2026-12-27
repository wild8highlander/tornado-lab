#!/usr/bin/env python3
"""split_model.py — split a merged model snapshot into volumes <= 100 MB.

The TORNADO-9 split-volume archive (the Model-Z pattern of
rmt-llm-research, applied to the tornado model):

  volumes/model.vol000 .. model.volNNN   raw byte slices (<= --vol-mb MB)
  volumes/aux.<name>                     small config/tokenizer files
  volumes/SHA256SUMS.txt                 sha256 of every volume
  volumes/manifest.json                  sizes, order, totals, provenance

Assembly is one command:
  python3 assemble.py --volumes volumes/ --out merged_model/
"""
from __future__ import annotations

import argparse
import hashlib
import json
import time
from pathlib import Path

SMALL_FILES = ["config.json", "generation_config.json",
               "special_tokens_map.json", "added_tokens.json",
               "chat_template.jinja", "merge_provenance.json"]
TOKENIZER_FILES = ["tokenizer.json", "tokenizer.model",
                   "tokenizer_config.json"]


def sha256_of(path: Path, buf: int = 1 << 20) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while True:
            b = f.read(buf)
            if not b:
                break
            h.update(b)
    return h.hexdigest()


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--model", required=True, help="merged snapshot dir")
    ap.add_argument("--out", required=True, help="volumes output dir")
    ap.add_argument("--vol-mb", type=int, default=95,
                    help="max volume size in MB (GitHub-safe: < 100)")
    args = ap.parse_args()

    model = Path(args.model)
    out = Path(args.out) / "volumes"
    out.mkdir(parents=True, exist_ok=True)
    big = model / "model.safetensors"
    total = big.stat().st_size
    vol_bytes = args.vol_mb * 1024 * 1024
    n_vols = (total + vol_bytes - 1) // vol_bytes

    sums = []
    t0 = time.time()
    with open(big, "rb") as f:
        done = 0
        for i in range(n_vols):
            chunk = f.read(vol_bytes)
            name = f"model.vol{i:03d}"
            (out / name).write_bytes(chunk)
            digest = sha256_of(out / name)
            sums.append(f"{digest}  {name}  {len(chunk)}")
            done += len(chunk)
            print(f"[split] {name}: {len(chunk)/1e6:.1f} MB "
                  f"({done/1e9:.2f}/{total/1e9:.2f} GB)", flush=True)

    # every small file rides along as its own aux volume (all <= 100 MB):
    # the tokenizer plus the config side transformers needs on load
    for name in TOKENIZER_FILES + SMALL_FILES:
        src = model / name
        if src.exists() and 0 < src.stat().st_size <= vol_bytes:
            dst = out / f"aux.{name}"
            payload = src.read_bytes()
            dst.write_bytes(payload)
            sums.append(f"{sha256_of(dst)}  aux.{name}  {len(payload)}")

    (out / "SHA256SUMS.txt").write_text("\n".join(sums) + "\n", encoding="utf-8")
    manifest = {
        "archive": "tornado-master-net split-volume model",
        "pattern": "model.volNNN byte slices, concatenated in order",
        "n_volumes": int(n_vols),
        "source": str(model),
        "source_sha256": sha256_of(big),
        "source_bytes": total,
        "vol_mb": args.vol_mb,
        "assembler": "assemble.py",
        "built_at": time.strftime("%Y-%m-%dT%H:%M:%S"),
        "small_files": [f for f in SMALL_FILES if (model / f).exists()],
        "note": "aux.* volumes carry the small config/tokenizer files; "
                "concatenate model.volNNN in order, then restore aux.* "
                "as their bare names",
    }
    (out / "manifest.json").write_text(
        json.dumps(manifest, indent=1), encoding="utf-8")
    print(f"[split] done: {n_vols} volumes in {time.time()-t0:.0f}s", flush=True)


if __name__ == "__main__":
    main()
