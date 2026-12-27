#!/usr/bin/env python3
"""summary_tornado.py — the cross-arm summary of the TORNADO-9 round.

Reads part9_eval_{base,a1,tornado}.json and writes results/summary_tornado.json:
the one table the README and the report read.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import rcda9_lab as L                                          # noqa: E402


def main() -> None:
    res = L.RESULTS_DIR
    tags = ("base", "a1", "tornado")
    ev = {}
    for t in tags:
        p = res / f"part9_eval_{t}.json"
        if p.exists():
            ev[t] = json.loads(p.read_text(encoding="utf-8"))
    if len(ev) < 2:
        print("not enough arm evals yet — nothing to summarise", flush=True)
        return

    summary = {
        "round": "TORNADO-9 formula round (tornado-lab integration)",
        "model": L.MODEL_SNAPSHOT,
        "chain": "base -> A1 (RCDA-9 monograph corpus) -> A2 (tornado corpus)",
        "arms": {},
    }
    for t, e in ev.items():
        fk = e.get("formula_knowledge", {})
        summary["arms"][t] = {
            "rho_bad": e["rho_bad"],
            "rho_good": e["rho_good"],
            "loop_share_mean_bad": e["loop_share_mean_bad"],
            "loop_waste_mean_bad": e["loop_waste_mean_bad"],
            "hard12_loop_share": (round(float(np.mean(e["hard12_loop_share"])), 3)
                                  if e.get("hard12_loop_share") else None),
            "mild8_loop_share": (round(float(np.mean(e["mild8_loop_share"])), 3)
                                 if e.get("mild8_loop_share") else None),
            "prompts_fully_repaired": e.get("prompts_fully_repaired"),
            "kl_ctrl_mean": e["kl_ctrl_mean"],
            "ppl_control_mean": e["ppl_control_mean"],
            "tornado_val_ppl": fk.get("corpus_val_ppl"),
            "qa_exact": fk.get("qa_exact"),
            "qa_pairs": fk.get("qa_pairs"),
            "qa_exact_rate": fk.get("qa_exact_rate"),
            "qa_partial_rate": fk.get("qa_partial_rate"),
            "qa_mean_rel_err": fk.get("qa_mean_rel_err"),
            "forensics_tensors": len(e.get("lora_forensics", {})),
        }

    notes = []
    if "tornado" in ev and "base" in ev:
        d = ev["tornado"]["ppl_control_mean"] - ev["base"]["ppl_control_mean"]
        notes.append(f"tornado arm control-PPL drift: {d:+.1f}")
        fk_t = ev["tornado"].get("formula_knowledge", {})
        fk_b = ev["base"].get("formula_knowledge", {})
        if fk_t.get("qa_exact") is not None and fk_b.get("qa_exact") is not None:
            notes.append(
                f"tornado QA exact: {fk_t.get('qa_exact')}/{fk_t.get('qa_pairs')} "
                f"vs base {fk_b.get('qa_exact')}/{fk_b.get('qa_pairs')}")
        if fk_t.get("corpus_val_ppl") and fk_b.get("corpus_val_ppl"):
            drop = 100 * (fk_t["corpus_val_ppl"] / fk_b["corpus_val_ppl"] - 1)
            notes.append(f"tornado val PPL change vs base: {drop:+.1f}%")
    if "a1" in ev and "tornado" in ev:
        notes.append(
            f"repair comparison a1/tornado: {ev['a1'].get('prompts_fully_repaired')} "
            f"/ {ev['tornado'].get('prompts_fully_repaired')} of the hard set")
    summary["notes"] = notes

    L.dump_json(summary, res / "summary_tornado.json")
    print(json.dumps(summary, indent=1, ensure_ascii=False), flush=True)


if __name__ == "__main__":
    main()
