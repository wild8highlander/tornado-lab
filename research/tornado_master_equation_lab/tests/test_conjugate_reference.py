"""Guard the conjugated-operator browser reference against Python drift.

`scripts/export_conjugate_reference.py` evaluates the original Python
`S_cyl`, `S_pierce`, counter-flow diagnostics and `du = curl A` and writes
`app/src/physics/conjugate_operators.reference.ts` and
`results/conjugate_reference.json`.  This test rebuilds the payload in memory
so a change in the Python operators cannot silently diverge from the app.
"""
from __future__ import annotations

import importlib.util
import json
from pathlib import Path

PKG = Path(__file__).resolve().parents[1]
REPO = PKG.parents[1]
TS_REF = REPO / "app" / "src" / "physics" / "conjugate_operators.reference.ts"
JSON_REF = PKG / "results" / "conjugate_reference.json"


def _load_exporter():
    path = PKG / "scripts" / "export_conjugate_reference.py"
    spec = importlib.util.spec_from_file_location("export_conjugate_reference", path)
    assert spec and spec.loader
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_committed_conjugate_reference_matches_python_modules():
    exporter = _load_exporter()
    payload = exporter.build_payload()

    assert JSON_REF.is_file(), "results/conjugate_reference.json is missing"
    committed_json = json.loads(JSON_REF.read_text(encoding="utf-8"))
    assert committed_json == payload, (
        "results/conjugate_reference.json is stale; run "
        "python3 research/tornado_master_equation_lab/scripts/export_conjugate_reference.py"
    )

    text = TS_REF.read_text(encoding="utf-8")
    body = text[text.index("= ") + 2:].replace(" as const;\n", "").replace(" as const;", "")
    committed_ts = json.loads(body)
    assert committed_ts == payload, (
        "app/src/physics/conjugate_operators.reference.ts is stale; regenerate it"
    )


def test_coupled_operators_are_one_way_and_finite():
    exporter = _load_exporter()
    payload = exporter.build_payload()
    names = [c["name"] for c in payload["cases"]]
    assert names[0] == "default"
    assert "cyl_inflow_off" in names and "wider_cone" in names
    assert "strong_inflow" in names
    default = payload["cases"][0]
    # S_cyl disabled removes its coupling acceleration and zeroes the effective
    # cone-angle report (early return in lateral_cylinder_operator).
    off = next(c for c in payload["cases"] if c["name"] == "cyl_inflow_off")
    assert off["metrics"]["cone_angle_eff_deg"] == 0.0
    assert off["metrics"]["cyl_coupling_accel_rms"] == 0.0
    assert default["metrics"]["cyl_coupling_accel_rms"] > 0.0
    # Divergence-free needle field: discrete div/grad is small.
    for case in payload["cases"]:
        m = case["metrics"]
        n = case["needle"]["metrics"]
        assert all(isinstance(v, float) for v in n.values())
        assert 0.0 <= n["div_to_grad_ratio"] < 0.2
        assert n["omega_rms"] > 0.0 and n["max_speed_ms"] > 0.0
        assert isinstance(m["cyl_coupling_accel_rms"], float)
