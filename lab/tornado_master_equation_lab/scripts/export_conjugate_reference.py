#!/usr/bin/env python3
"""Export conjugate-operator reference values for the browser twin.

Direction C of the app work: the operators developed in
`master_lab/{lateral_cylinder,piercing_cylinder,needles_twist,cone_profile}.py`
and combined by `master_lab.master_equation.evaluate_si_conical_master` are
ported to TypeScript.  The browser evaluates, for one control vector, the
sequence

    conical base state -> S_pierce + S_cyl -> counter-flow diagnostics

and the divergence-free needle perturbation `du = curl A` on the 24^3 grid.
The sequence is ONE-WAY: the operators are evaluated from the shared conical
state and never feed momentum or pressure back into a solver.  It is not a
two-way coupled model and this script does not claim one.

The reference file written here is compared by
`app/src/physics/conjugateOperators.selftest.ts`; the pytest guard
`tests/test_conjugate_reference.py` fails if the Python source drifts from the
committed reference.

Run from the repository root:
    python3 research/tornado_master_equation_lab/scripts/export_conjugate_reference.py
"""
from __future__ import annotations

import json
import sys
from dataclasses import replace
from pathlib import Path
from typing import Any, Dict, List

import numpy as np

PKG = Path(__file__).resolve().parents[1]
if str(PKG) not in sys.path:
    sys.path.insert(0, str(PKG))

from master_lab.config import ControlVector  # noqa: E402
from master_lab.debris_lift_module import DebrisLiftConfig  # noqa: E402
from master_lab.master_equation import evaluate_si_conical_master  # noqa: E402
from master_lab.needles_twist import (  # noqa: E402
    divergence_free_needle_perturbation_3d,
    nucleation_sites_list,
)

REPO = PKG.parents[1]
OUT_TS = REPO / "app" / "src" / "physics" / "conjugate_operators.reference.ts"
OUT_JSON = PKG / "results" / "conjugate_reference.json"


def controls_from_cfg(cfg: ControlVector) -> Dict[str, Any]:
    """Serialize the exact subset of ControlVector used by the browser port."""
    return {
        "uMaxRefMs": cfg.u_max_ref,
        "r0M": cfg.r0_m,
        "alphaC": cfg.alpha_c,
        "zTopM": cfg.z_top_m,
        "zTransM": cfg.z_trans_m,
        "coneMode": cfg.cone_mode,
        "cylEnabled": cfg.cyl_enabled,
        "uInflowMs": cfg.u_inflow_ms,
        "cylConeCoupling": cfg.cyl_cone_coupling,
        "conserveCirculation": cfg.conserve_circulation,
        "thetaRad": cfg.theta_gyre_rad,
        "gain": cfg.gain,
        "reynolds": cfg.reynolds,
        "dustLoadingScale": DebrisLiftConfig().dust_loading_scale,
        "throatThinningFrac": DebrisLiftConfig().throat_thinning_frac,
        "wehInnerClearFrac": DebrisLiftConfig().weh_inner_clear_frac,
        "liftForceMaxMs2": DebrisLiftConfig().lift_force_max_ms2,
        "pressureLiftPa": DebrisLiftConfig().pressure_lift_pa,
        "needleTwistMacroRad": cfg.needle_twist_macro_rad,
        "needleTwistMicroRad": cfg.needle_twist_micro_rad,
    }


def sites_payload(cfg: ControlVector) -> Dict[str, List[float]]:
    """The exact 24 nucleation sites produced by numpy default_rng(seed=42).

    The site coordinates come from numpy's generator, so the browser does not
    re-sample them; it evaluates `du = curl A` on these committed sites.
    """
    s = nucleation_sites_list(cfg)
    return {
        "x": [float(v) for v in s["x"]],
        "y": [float(v) for v in s["y"]],
        "z": [float(v) for v in s["z"]],
        "tx": [float(v) for v in s["tx"]],
        "ty": [float(v) for v in s["ty"]],
        "tz": [float(v) for v in s["tz"]],
        "weight": [float(v) for v in s["weight"]],
    }


def case_payload(cfg: ControlVector) -> Dict[str, Any]:
    res = evaluate_si_conical_master(cfg)
    metrics = dict(res["metrics"])
    metrics.update(
        {
            "u_r_total_min_ms": float(np.min(res["u_r_total"])),
            "u_r_total_max_ms": float(np.max(res["u_r_total"])),
            "u_z_total_min_ms": float(np.min(res["u_z_total"])),
            "u_z_total_max_ms": float(np.max(res["u_z_total"])),
            "u_theta_total_max_ms": float(np.max(res["u_theta_total"])),
        }
    )
    needle_field = divergence_free_needle_perturbation_3d(nx=24, ny=24, nz=24, cfg=cfg)
    needle_metrics = {
        "div_to_grad_ratio": float(needle_field["div_to_grad_ratio"]),
        "omega_rms": float(needle_field["omega_rms"]),
        "max_speed_ms": float(needle_field["max_speed_ms"]),
    }
    return {
        "controls": controls_from_cfg(cfg),
        "metrics": metrics,
        "needle": {
            "metrics": needle_metrics,
            "sites": sites_payload(cfg),
        },
    }


def build_payload() -> Dict[str, Any]:
    base = ControlVector()
    cases = [
        ("default", base),
        ("stronger_swirl", replace(base, u_max_ref=36.0)),
        ("cyl_inflow_off", replace(base, cyl_enabled=False, u_inflow_ms=0.0)),
        ("wider_cone", replace(base, alpha_c=0.12)),
        ("strong_inflow", replace(base, u_inflow_ms=22.0)),
    ]
    return {
        "generated_by": "research/tornado_master_equation_lab/scripts/export_conjugate_reference.py",
        "sources": [
            "master_lab/config.py",
            "master_lab/cone_profile.py",
            "master_lab/lateral_cylinder.py",
            "master_lab/piercing_cylinder.py",
            "master_lab/needles_twist.py",
            "master_lab/master_equation.py",
        ],
        "scope": (
            "one-way sequence from the conical base state: S_pierce + S_cyl -> counter-flow "
            "diagnostics, plus divergence-free du = curl A on 24^3; not a two-way coupled solver"
        ),
        "cases": [
            {"name": name, **case_payload(cfg)} for name, cfg in cases
        ],
    }


def write_ts(payload: Dict[str, Any], path: Path = OUT_TS) -> None:
    header = (
        "// AUTO-GENERATED by research/tornado_master_equation_lab/scripts/"
        "export_conjugate_reference.py\n"
        "// Do not edit by hand. Regenerate with:\n"
        "//   python3 research/tornado_master_equation_lab/scripts/export_conjugate_reference.py\n"
        "// Values are produced by the original Python master_lab functions and are\n"
        "// compared with the browser port in conjugateOperators.selftest.ts.\n"
    )
    body = json.dumps(payload, indent=2, ensure_ascii=False)
    path.write_text(
        f"{header}export const CONJUGATE_OPERATOR_REFERENCE = {body} as const;\n",
        encoding="utf-8",
    )


def main() -> None:
    payload = build_payload()
    write_ts(payload)
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(payload, indent=2, ensure_ascii=False), encoding="utf-8")
    cfg = payload["cases"][0]
    print(f"wrote {OUT_TS}")
    print(f"wrote {OUT_JSON}")
    print("default metrics:", json.dumps({k: round(v, 6) if isinstance(v, float) else v
                                          for k, v in cfg["metrics"].items()}, indent=1))
    print("default needle:", json.dumps(cfg["needle"]["metrics"], indent=1))


if __name__ == "__main__":
    main()
