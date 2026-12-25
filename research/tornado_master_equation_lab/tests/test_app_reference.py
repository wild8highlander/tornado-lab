"""Guard the browser-port reference against drift in the Python sources.

`scripts/export_app_reference.py` writes `app/src/physics/master_equation.reference.ts`
from the real master_lab functions.  This test rebuilds the same payload in
memory and compares it with the committed files, so any change to the Python
formulas, defaults or parabolic tracks must be followed by regenerating the
reference and re-running the browser self-test.
"""
from __future__ import annotations

import importlib.util
import json
from pathlib import Path

PKG = Path(__file__).resolve().parents[1]
REPO = PKG.parents[1]
TS_REF = REPO / "app" / "src" / "physics" / "master_equation.reference.ts"
JSON_REF = PKG / "results" / "app_reference.json"


def _load_exporter():
    path = PKG / "scripts" / "export_app_reference.py"
    spec = importlib.util.spec_from_file_location("export_app_reference", path)
    assert spec and spec.loader
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_committed_reference_matches_python_modules():
    exporter = _load_exporter()
    payload = exporter.build_payload()

    assert JSON_REF.is_file(), "results/app_reference.json is missing"
    committed_json = json.loads(JSON_REF.read_text(encoding="utf-8"))
    assert committed_json == payload, (
        "results/app_reference.json is stale; run "
        "python3 research/tornado_master_equation_lab/scripts/export_app_reference.py"
    )

    text = TS_REF.read_text(encoding="utf-8")
    body = text[text.index("= ") + 2:].replace(" as const;\n", "").replace(" as const;", "")
    committed_ts = json.loads(body)
    assert committed_ts == payload, (
        "app/src/physics/master_equation.reference.ts is stale; regenerate it"
    )


def test_exact_vorticity_is_not_the_legacy_formula():
    exporter = _load_exporter()
    payload = exporter.build_payload()
    ident = payload["identities"]
    assert abs(ident["zetaLegacyOverExactGround"] - ident["oneOverSqrtE"]) < 1e-12
    assert ident["zetaLegacyOverExactGround"] < 0.7, "sqrt(e) factor must not be dropped"
    default_state = payload["cases"][0]["state"]
    assert abs(
        default_state["axisVorticityGroundS"] / default_state["axisVorticityGroundLegacyS"]
        - 1.6487212707001282
    ) < 1e-9
