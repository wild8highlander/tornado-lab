"""Dataset loading for the Tornado kit.

Accepted record formats (one JSON object per line in .jsonl, or plain .txt):

    {"text": "..."}                                  raw completion (pt stage)
    {"prompt": "...", "response": "..."}             rendered via chat template
    {"messages": [{"role": "user", "content": "..."},
                  {"role": "assistant", "content": "..."}]}
    .txt files: blocks separated by a blank line, each block one example
"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path


def iter_files(paths: list[Path]) -> list[Path]:
    files: list[Path] = []
    for p in paths:
        p = Path(p)
        if p.is_dir():
            files += sorted(x for x in p.rglob("*") if x.suffix in {".jsonl", ".txt"})
        elif p.exists():
            files.append(p)
        else:
            raise FileNotFoundError(p)
    return files


def record_to_text(rec: dict, tokenizer) -> str | None:
    if isinstance(rec.get("text"), str):
        return rec["text"]
    messages = rec.get("messages")
    if messages is None and "prompt" in rec and "response" in rec:
        messages = [{"role": "user", "content": rec["prompt"]},
                    {"role": "assistant", "content": rec["response"]}]
    if messages:
        return tokenizer.apply_chat_template(messages, tokenize=False)
    return None


def load_texts(paths: list[Path], tokenizer) -> list[str]:
    texts: list[str] = []
    seen: set[str] = set()
    for f in iter_files(paths):
        if f.suffix == ".txt":
            raw = f.read_text(encoding="utf-8")
            items = [b.strip() for b in raw.split("\n\n") if b.strip()]
        else:
            items = []
            for n, line in enumerate(f.read_text(encoding="utf-8").splitlines(), 1):
                if not line.strip():
                    continue
                try:
                    text = record_to_text(json.loads(line), tokenizer)
                except json.JSONDecodeError as e:
                    raise ValueError(f"{f}:{n}: invalid JSON ({e})") from e
                if text is None:
                    raise ValueError(f"{f}:{n}: need 'text', 'messages' or 'prompt'+'response'")
                items.append(text)
        for t in items:
            h = hashlib.sha256(t.encode()).hexdigest()
            if h not in seen:
                seen.add(h)
                texts.append(t)
    return texts


def tokenize_dataset(texts: list[str], tokenizer, cutoff: int):
    from datasets import Dataset

    def tok(batch):
        out = tokenizer(batch["text"], truncation=True, max_length=cutoff,
                        add_special_tokens=True)
        out["labels"] = [ids.copy() for ids in out["input_ids"]]
        return out

    ds = Dataset.from_dict({"text": texts})
    return ds.map(tok, batched=True, remove_columns=["text"])
