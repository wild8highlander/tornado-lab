"""Stage-6 R3 CI assertion: every comparable=true pair references the committed
forward-operator protocol (docs/ROADMAP.md R3 item 4; CONTRIBUTING.md rule 5).

Guards two invariants at once:

1. the legacy descriptive comparison rows (dimensionless prototype vs
   observations) keep ``comparable="false"`` — they were never comparable and
   must not be silently flipped;
2. every Stage-6 coupled pair flipped to ``comparable=true`` exists in
   ``stage6_r3_comparison.json`` with the same flag, a forward-operator
   description, and the protocol reference the manifest points at.
"""
from __future__ import annotations

import json
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CURATED = ROOT / "data" / "curated"
sys.path.insert(0, str(ROOT / "scripts"))


def load_json(name: str):
    return json.loads((CURATED / name).read_text(encoding="utf-8"))


class Stage6ComparabilityTests(unittest.TestCase):
    def test_descriptive_rows_stay_false(self):
        manifest = load_json("comparison_manifest.json")
        for row in manifest["rows"]:
            self.assertEqual(row["comparable"], "false",
                             f"legacy descriptive row {row['comparison']} must stay false")

    def test_stage6_block_present(self):
        manifest = load_json("comparison_manifest.json")
        self.assertIn("stage6_coupled_pairs", manifest)
        block = manifest["stage6_coupled_pairs"]
        self.assertTrue(block["protocol_reference"].endswith("stage6_r3_comparison.json"))

    def test_flipped_pairs_reference_the_protocol(self):
        manifest = load_json("comparison_manifest.json")
        protocol = load_json("stage6_r3_comparison.json")
        protocol_pairs = {p["pair_id"]: p for p in protocol["pairs"]}
        flipped = [p for p in manifest["stage6_coupled_pairs"]["pairs"] if p["comparable"]]
        self.assertGreater(len(flipped), 0, "the forward operator should have earned at least one flip")
        for pair in flipped:
            self.assertIn(pair["pair_id"], protocol_pairs,
                          f"{pair['pair_id']} missing from the committed R3 protocol")
            twin = protocol_pairs[pair["pair_id"]]
            self.assertTrue(twin["comparable"],
                            f"{pair['pair_id']} flipped in the manifest but false in the protocol")
            self.assertIn("forward_operator", twin)
            self.assertTrue(twin["forward_operator"])
            self.assertEqual(pair.get("protocol_reference"),
                             manifest["stage6_coupled_pairs"]["protocol_reference"])

    def test_protocol_values_are_finite_or_none(self):
        protocol = load_json("stage6_r3_comparison.json")
        for pair in protocol["pairs"]:
            for side in ("empirical_value", "model_value"):
                value = pair.get(side)
                if isinstance(value, float):
                    self.assertTrue(abs(value) < 1e308, f"{pair['pair_id']}/{side} not finite")


if __name__ == "__main__":
    unittest.main()
