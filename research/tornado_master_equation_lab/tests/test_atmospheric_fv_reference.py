"""Guard the dry finite-volume browser reference against Python drift.

`scripts/export_atmospheric_fv_reference.py` evaluates the original Python
`lab/atmospheric_fv.py` for an 8^3 closed box and writes
`app/src/physics/atmospheric_fv.reference.ts` and
`results/atmospheric_fv_reference.json`.  This test rebuilds the payload in
memory so a change in the Python solver cannot silently diverge from the app.
"""
from __future__ import annotations

import importlib.util
import json
from pathlib import Path

PKG = Path(__file__).resolve().parents[1]
REPO = PKG.parents[1]
TS_REF = REPO / "app" / "src" / "physics" / "atmospheric_fv.reference.ts"
JSON_REF = PKG / "results" / "atmospheric_fv_reference.json"


def _load_exporter():
    path = PKG / "scripts" / "export_atmospheric_fv_reference.py"
    spec = importlib.util.spec_from_file_location("export_atmospheric_fv_reference", path)
    assert spec and spec.loader
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_committed_atmospheric_fv_reference_matches_python_modules():
    exporter = _load_exporter()
    payload = exporter.build_payload()

    assert JSON_REF.is_file(), "results/atmospheric_fv_reference.json is missing"
    committed_json = json.loads(JSON_REF.read_text(encoding="utf-8"))
    assert committed_json == payload, (
        "results/atmospheric_fv_reference.json is stale; run "
        "python3 research/tornado_master_equation_lab/scripts/export_atmospheric_fv_reference.py"
    )

    text = TS_REF.read_text(encoding="utf-8")
    body = text[text.index("= ") + 2:].replace(" as const;\n", "").replace(" as const;", "")
    committed_ts = json.loads(body)
    assert committed_ts == payload, (
        "app/src/physics/atmospheric_fv.reference.ts is stale; regenerate it"
    )


def test_atmospheric_fv_reference_is_dry_and_stable():
    exporter = _load_exporter()
    payload = exporter.build_payload()
    assert payload["config"]["les_enabled"] is False
    assert payload["steps"] == 2
    assert payload["dt_s"] > 0.0
    # mass is conserved to round-off over the two steps
    assert payload["initial"]["diagnostics"]["mass_kg"] > 0.0
    assert abs(payload["initial"]["diagnostics"]["mass_kg"] - payload["history"][-1]["diagnostics"]["mass_kg"]) < 1e-2
    assert payload["final_q_samples"] and len(payload["final_q_samples"]) == len(payload["sample_indices"])
    for row in payload["final_q_samples"]:
        assert len(row) == 5
        assert all(isinstance(v, float) for v in row)
