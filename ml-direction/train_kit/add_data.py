#!/usr/bin/env python3
"""add_data.py: validate new training data and add it to train_kit/data/.

    python train_kit/add_data.py my_new_facts.jsonl --name tornado_round2
    python train_kit/add_data.py notes.txt                      # blank-line blocks
    python train_kit/add_data.py --text "f(x=1) => y = 2"       # one quick example

Removes examples that already exist (in the original corpus or earlier
additions) and updates data/manifest.json with sha256 and counts, so
every training round is reproducible.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import time
from pathlib import Path

from kit_common import DATA_DIR, JSONL_DIR, read_json, sha256_of, write_json


def normalize(path: Path) -> list[dict]:
    if path.suffix == ".txt":
        blocks = [b.strip() for b in path.read_text(encoding="utf-8").split("\n\n")]
        return [{"text": b} for b in blocks if b]
    recs = []
    for n, line in enumerate(path.read_text(encoding="utf-8").splitlines(), 1):
        if not line.strip():
            continue
        rec = json.loads(line)
        ok = (isinstance(rec.get("text"), str)
              or isinstance(rec.get("messages"), list)
              or ("prompt" in rec and "response" in rec))
        if not ok:
            raise SystemExit(f"{path}:{n}: need 'text', 'messages' or 'prompt'+'response'")
        recs.append(rec)
    return recs


def key(rec: dict) -> str:
    return hashlib.sha256(json.dumps(rec, sort_keys=True, ensure_ascii=False).encode()).hexdigest()


def existing_keys() -> set[str]:
    keys = set()
    sources = [JSONL_DIR / "tornado_corpus.jsonl", *DATA_DIR.glob("*.jsonl")]
    for f in sources:
        if f.exists():
            for line in f.read_text(encoding="utf-8").splitlines():
                if line.strip():
                    keys.add(key(json.loads(line)))
    return keys


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("files", type=Path, nargs="*")
    ap.add_argument("--text", action="append", default=[])
    ap.add_argument("--name", default=None, help="output file stem")
    args = ap.parse_args()

    recs = [{"text": t} for t in args.text]
    for f in args.files:
        recs += normalize(f)
    known = existing_keys()
    fresh, seen = [], set()
    for r in recs:
        k = key(r)
        if k not in known and k not in seen:
            seen.add(k)
            fresh.append(r)
    if not fresh:
        print("[add_data] nothing new to add")
        return

    DATA_DIR.mkdir(parents=True, exist_ok=True)
    stem = args.name or f"added_{time.strftime('%Y%m%d_%H%M%S')}"
    out = DATA_DIR / f"{stem}.jsonl"
    with open(out, "a", encoding="utf-8") as w:
        for r in fresh:
            w.write(json.dumps(r, ensure_ascii=False) + "\n")

    manifest_path = DATA_DIR / "manifest.json"
    manifest = read_json(manifest_path) if manifest_path.exists() else {"files": {}}
    manifest["files"][out.name] = {
        "examples": sum(1 for line in out.read_text(encoding="utf-8").splitlines() if line.strip()),
        "sha256": sha256_of(out),
        "updated_at": time.strftime("%Y-%m-%dT%H:%M:%S"),
    }
    write_json(manifest_path, manifest)
    print(f"[add_data] +{len(fresh)} new examples -> {out} "
          f"({len(recs) - len(fresh)} duplicates skipped)")


if __name__ == "__main__":
    main()
