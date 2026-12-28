#!/usr/bin/env python3
"""train.py: continue training the Tornado model on old + new data.

Modes:
  blocks  train ONLY the blocks added by expand_model.py; the original
          26 layers (with A1 + A2) stay frozen, so old knowledge is kept.
          Fits a free T4 (16 GB). Default.
  lora    LoRA on all linear layers, merged into the weights at the end
          (out/merged). The adapter is also kept in out/adapter.
  full    all decoder layers (embeddings frozen unless --train-embeddings).
          Needs a 24 GB+ bf16 GPU (L4/A10G/L40S).

    python train_kit/train.py --model train_kit/work/expanded \
        --out train_kit/work/run1 --mode blocks

Resumable: re-run with --resume to continue from the last checkpoint after
a Colab/Kaggle disconnect.
"""
from __future__ import annotations

import argparse
import math
import time
from pathlib import Path

from kit_common import (DATA_DIR, JSONL_DIR, WORK_DIR, pick_device_dtype,
                        read_json, write_json)
from kit_data import load_texts, tokenize_dataset

DEFAULT_LR = {"blocks": 1e-4, "lora": 5e-5, "full": 1e-5}


def parse_args():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--model", type=Path, default=WORK_DIR / "expanded")
    ap.add_argument("--out", type=Path, default=WORK_DIR / "run")
    ap.add_argument("--mode", choices=["blocks", "lora", "full"], default="blocks")
    ap.add_argument("--data", type=Path, nargs="+",
                    default=[JSONL_DIR / "tornado_corpus.jsonl", DATA_DIR],
                    help="files or folders (.jsonl/.txt); new data goes in train_kit/data/")
    ap.add_argument("--val", type=Path, nargs="*",
                    default=[JSONL_DIR / "tornado_qa_heldout.jsonl"])
    ap.add_argument("--epochs", type=float, default=3.0)
    ap.add_argument("--max-steps", type=int, default=-1)
    ap.add_argument("--lr", type=float, default=None)
    ap.add_argument("--cutoff", type=int, default=512)
    ap.add_argument("--batch", type=int, default=1)
    ap.add_argument("--grad-accum", type=int, default=8)
    ap.add_argument("--save-steps", type=int, default=50)
    ap.add_argument("--dtype", default="auto", help="auto | bfloat16 | float32")
    ap.add_argument("--lora-r", type=int, default=8)
    ap.add_argument("--lora-alpha", type=int, default=16)
    ap.add_argument("--train-embeddings", action="store_true")
    ap.add_argument("--no-grad-checkpointing", action="store_true")
    ap.add_argument("--resume", action="store_true")
    ap.add_argument("--push-to-hub", default=None,
                    help="optional HF repo id, e.g. user/tornado-1.2b (needs HF_TOKEN)")
    return ap.parse_args()


def mark_trainable(model, mode: str, model_dir: Path, train_embeddings: bool,
                   upcast: bool):
    import torch

    if mode == "blocks":
        info_path = model_dir / "expansion.json"
        if not info_path.exists():
            raise SystemExit("blocks mode needs a model from expand_model.py "
                             "(expansion.json not found)")
        new_idx = set(read_json(info_path)["new_layer_indices"])
        for name, p in model.named_parameters():
            parts = name.split(".")
            is_new = (len(parts) > 3 and parts[1] == "layers"
                      and int(parts[2]) in new_idx)
            p.requires_grad = is_new
    elif mode == "full":
        for name, p in model.named_parameters():
            p.requires_grad = train_embeddings or "embed_tokens" not in name
    if not upcast:
        return
    for p in model.parameters():
        if p.requires_grad and p.dtype != torch.float32:
            p.data = p.data.float()


def main() -> None:
    args = parse_args()
    import torch
    from transformers import (AutoModelForCausalLM, AutoTokenizer,
                              DataCollatorForSeq2Seq, Trainer,
                              TrainingArguments)

    device, dtype = pick_device_dtype(args.dtype)
    if device != "cuda" and dtype == torch.bfloat16:
        # Pure-bf16 optimizer steps round small updates to zero (the -1 norm
        # gates of new blocks never move), so non-CUDA training runs in fp32.
        print("[train] bf16 without CUDA would silently drop updates; using float32")
        dtype = torch.float32
    # On CUDA with bf16: frozen weights stay bf16, trainable ones are fp32 and
    # autocast handles the mix. Elsewhere everything stays in one dtype.
    mixed_bf16 = device == "cuda" and dtype == torch.bfloat16
    print(f"[train] device={device} dtype={dtype} mode={args.mode}")
    tok = AutoTokenizer.from_pretrained(args.model)
    tok.padding_side = "right"

    train_texts = load_texts(args.data, tok)
    val_texts = load_texts(args.val, tok) if args.val else []
    print(f"[train] {len(train_texts)} train / {len(val_texts)} val examples")
    train_ds = tokenize_dataset(train_texts, tok, args.cutoff)
    val_ds = tokenize_dataset(val_texts, tok, args.cutoff) if val_texts else None

    model = AutoModelForCausalLM.from_pretrained(
        args.model, dtype=dtype, attn_implementation="eager")
    if args.mode == "lora":
        from peft import LoraConfig, get_peft_model
        model = get_peft_model(model, LoraConfig(
            r=args.lora_r, lora_alpha=args.lora_alpha, lora_dropout=0.0,
            target_modules=["q_proj", "k_proj", "v_proj", "o_proj",
                            "gate_proj", "up_proj", "down_proj"],
            task_type="CAUSAL_LM"))
    else:
        mark_trainable(model, args.mode, args.model, args.train_embeddings,
                       upcast=mixed_bf16)

    n_train = sum(p.numel() for p in model.parameters() if p.requires_grad)
    n_all = sum(p.numel() for p in model.parameters())
    print(f"[train] trainable {n_train / 1e6:.1f}M of {n_all / 1e6:.1f}M params")

    use_gc = device == "cuda" and not args.no_grad_checkpointing
    if use_gc:
        model.enable_input_require_grads()

    targs = TrainingArguments(
        output_dir=str(args.out / "checkpoints"),
        per_device_train_batch_size=args.batch,
        per_device_eval_batch_size=args.batch,
        gradient_accumulation_steps=args.grad_accum,
        learning_rate=args.lr or DEFAULT_LR[args.mode],
        num_train_epochs=args.epochs,
        max_steps=args.max_steps,
        lr_scheduler_type="cosine",
        warmup_steps=0.05,
        logging_steps=5,
        save_steps=args.save_steps,
        save_total_limit=2,
        eval_strategy="epoch" if val_ds is not None else "no",
        bf16=mixed_bf16,
        use_cpu=device == "cpu",
        gradient_checkpointing=use_gc,
        gradient_checkpointing_kwargs={"use_reentrant": False} if use_gc else None,
        report_to="none",
        seed=42,
    )
    trainer = Trainer(model=model, args=targs, train_dataset=train_ds,
                      eval_dataset=val_ds, processing_class=tok,
                      data_collator=DataCollatorForSeq2Seq(tok, padding=True))

    last_ckpt = None
    if args.resume and (args.out / "checkpoints").exists():
        ckpts = sorted((args.out / "checkpoints").glob("checkpoint-*"),
                       key=lambda p: int(p.name.split("-")[1]))
        last_ckpt = str(ckpts[-1]) if ckpts else None
        print(f"[train] resuming from {last_ckpt}")

    t0 = time.time()
    result = trainer.train(resume_from_checkpoint=last_ckpt)
    metrics = dict(result.metrics)
    if val_ds is not None:
        ev = trainer.evaluate()
        metrics.update(ev)
        metrics["val_ppl"] = math.exp(min(ev["eval_loss"], 50))

    final = args.out / "final"
    if args.mode == "lora":
        model.save_pretrained(args.out / "adapter")
        model = model.merge_and_unload()
    model = model.to(torch.bfloat16)
    model.save_pretrained(final, safe_serialization=True)
    tok.padding_side = "left"
    tok.save_pretrained(final)
    for extra in ("expansion.json", "merge_provenance.json", "chat_template.jinja"):
        src = args.model / extra
        if src.exists() and not (final / extra).exists():
            (final / extra).write_bytes(src.read_bytes())

    info = {
        "source_model": str(args.model),
        "mode": args.mode,
        "data": [str(p) for p in args.data],
        "train_examples": len(train_texts),
        "trainable_params": n_train,
        "total_params": n_all,
        "seconds": round(time.time() - t0),
        "metrics": metrics,
        "finished_at": time.strftime("%Y-%m-%dT%H:%M:%S"),
    }
    write_json(final / "training_info.json", info)
    print(f"[train] saved merged weights -> {final}")
    print(f"[train] metrics: {metrics}")

    if args.push_to_hub:
        from transformers import AutoModelForCausalLM as M
        M.from_pretrained(final).push_to_hub(args.push_to_hub, private=True)
        tok.push_to_hub(args.push_to_hub, private=True)
        print(f"[train] pushed to https://huggingface.co/{args.push_to_hub}")


if __name__ == "__main__":
    main()
