#!/usr/bin/env python3
"""Export SI conical master-equation reference values for the browser twin.

The browser app (`app/src/physics/masterEquation.ts`) is an exact port of the
SI conical subsystem in `master_lab/{config,cone_profile,lateral_cylinder,
debris_lift_module,needles_twist}.py`.  This script evaluates the original
Python functions for the default control vector and a few variant cases and
writes them to `app/src/physics/master_equation.reference.ts`.  The TypeScript
self-test (`masterEquation.selftest.ts`) compares the browser port with this
file, and `tests/test_app_reference.py` regenerates the same payload in memory
so a change in the Python source cannot silently diverge from the app.

Run from the repository root:
    python3 research/tornado_master_equation_lab/scripts/export_app_reference.py
"""
from __future__ import annotations

import json
import math
import sys
import warnings
from pathlib import Path
from typing import Any, Dict, List

import numpy as np

PKG = Path(__file__).resolve().parents[1]
if str(PKG) not in sys.path:
    sys.path.insert(0, str(PKG))

from master_lab.config import (  # noqa: E402
    ControlVector,
    PHI,
    THETA_NEEDLE_MACRO_RAD,
    THETA_NEEDLE_MICRO_RAD,
)
from master_lab.cone_profile import (  # noqa: E402
    condensation_funnel_radius,
    r_c_profile,
    u_max_profile,
    zeta_axis_exact,
    zeta_axis_legacy_pdf,
)
from master_lab.debris_lift_module import (  # noqa: E402
    DebrisLiftConfig,
    compute_rivet_lift_profiles,
)
from master_lab.lateral_cylinder import lateral_cylinder_operator  # noqa: E402
from master_lab.needles_twist import (  # noqa: E402
    parabolic_needle_tracks,
    rodrigues_twist_increment,
)

REPO = PKG.parents[1]
OUT_TS = REPO / "app" / "src" / "physics" / "master_equation.reference.ts"
OUT_JSON = PKG / "results" / "app_reference.json"

RHO_S = ControlVector().rho_s
DELTA_LCL_PA = ControlVector().delta_lcl_pa
Z_SAMPLES = 241


def controls_from_cfg(cfg: ControlVector) -> Dict[str, Any]:
    """Serialize the exact subset of ControlVector used by the browser port."""
    return {
        "uMaxRefMs": cfg.u_max_ref,
        "r0M": cfg.r0_m,
        "alphaC": cfg.alpha_c,
        "zTopM": cfg.z_top_m,
        "zTransM": cfg.z_trans_m,
        "cylEnabled": cfg.cyl_enabled,
        "uInflowMs": cfg.u_inflow_ms,
        "cylConeCoupling": cfg.cyl_cone_coupling,
        "conserveCirculation": cfg.conserve_circulation,
        "coneMode": cfg.cone_mode,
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


def _rivet_probe(r: float, z: float, cfg: ControlVector, dcfg: DebrisLiftConfig) -> dict:
    """Point evaluation through debris_lift_module; silences empty-slice metrics."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        return compute_rivet_lift_profiles(
            np.array([r], dtype=float), np.array([z], dtype=float), cfg, dcfg
        )


def state_for_case(cfg: ControlVector) -> Dict[str, Any]:
    """Evaluate every scalar the browser state reports, using Python modules."""
    z_top = cfg.z_top_m
    dcfg = DebrisLiftConfig()
    zs = np.linspace(0.0, z_top, Z_SAMPLES)

    rc_ground = float(r_c_profile(np.array([0.0]), cfg)[0])
    rc_top = float(r_c_profile(np.array([z_top]), cfg)[0])
    u_ground = float(u_max_profile(np.array([0.0]), cfg)[0])
    u_top = float(u_max_profile(np.array([z_top]), cfg)[0])
    zeta_exact = float(zeta_axis_exact(np.array([0.0]), cfg)[0])
    zeta_legacy = float(zeta_axis_legacy_pdf(np.array([0.0]), cfg)[0])
    dp_axis = float(-0.5 * math.e * RHO_S * u_ground**2)

    r_funnel = condensation_funnel_radius(np.array([0.0, z_top]), cfg)
    r_funnel_z = condensation_funnel_radius(zs, cfg)
    condensed = zs[r_funnel_z > 0.0]
    condensation_top_fraction = float(condensed.max() / z_top) if condensed.size else 0.0

    # throat thinning at the ground (point evaluation through the module)
    one = _rivet_probe(0.0, 0.0, cfg, dcfg)
    rc_thin_ground = float(one["r_c_thinned_z"][0])
    rivet_ground = float(one["rivet_activity_z"][0])
    dp_lift_ground = float(one["dp_lift"][0, 0])

    ring_ground = rc_thin_ground * 1.15
    ring = _rivet_probe(ring_ground, 0.0, cfg, dcfg)
    dust_ring_peak = float(ring["c_dust"][0, 0])
    nu_eff_ratio = float(ring["nu_eff"][0, 0] / (dcfg.nu_air_m2s + dcfg.nu_turb_base_m2s))

    # ring-peak lift over z: F_lift(r = rc_thin(z), z) = lift_max * activity(z)
    lift_peak = 0.0
    for z in zs:
        rc_thin_z = float(r_c_profile(np.array([z]), cfg)[0]) * float(
            1.0 - dcfg.throat_thinning_frac * math.exp(-max(z, 0.0) / dcfg.throat_thinning_h_m)
        )
        probe = _rivet_probe(rc_thin_z, float(z), cfg, dcfg)
        lift_peak = max(lift_peak, float(probe["F_lift"][0, 0]))

    top = _rivet_probe(0.0, z_top, cfg, dcfg)
    dp_lift_top = float(top["dp_lift"][0, 0])

    alpha_eff = cfg.alpha_c + (
        cfg.cyl_cone_coupling * max(cfg.u_inflow_ms, 0.0) if cfg.cyl_enabled else 0.0
    )
    r_grid = np.linspace(0.0, 350.0, 5)
    z_grid = np.linspace(0.0, z_top, 5)
    R, Z = np.meshgrid(r_grid, z_grid)
    zeros = np.zeros_like(R)
    cyl = lateral_cylinder_operator(R, Z, zeros, zeros, zeros, cfg)
    cone_angle_eff_deg = float(cyl["cone_angle_eff_deg"])

    return {
        "coreRadiusGroundM": rc_ground,
        "coreRadiusGroundThinnedM": rc_thin_ground,
        "coreRadiusTopM": rc_top,
        "peakTangentialGroundMs": u_ground,
        "peakTangentialTopMs": u_top,
        "axisVorticityGroundS": zeta_exact,
        "axisVorticityGroundLegacyS": zeta_legacy,
        "pressureDeficitAxisPa": dp_axis,
        "funnelRadiusGroundM": float(r_funnel[0]),
        "funnelRadiusTopM": float(r_funnel[1]),
        "condensationTopFraction": condensation_top_fraction,
        "dustRingRadiusGroundM": ring_ground,
        "dustRingPeakGround": dust_ring_peak,
        "effectiveViscosityRatio": nu_eff_ratio,
        "liftAccelerationPeakMs2": lift_peak,
        "twistRatio": float(2.0 * math.sin(0.5 * cfg.theta_gyre_rad * cfg.gain)),
        "coneSpread": float(rc_top / rc_thin_ground),
        "effectiveConeAlpha": float(alpha_eff),
        "coneAngleEffDeg": cone_angle_eff_deg,
        "reynoldsViscosity": float(1.0 / cfg.reynolds),
        "pressureLiftGroundAxisPa": dp_lift_ground,
        "pressureLiftTopAxisPa": dp_lift_top,
        "rivetActivityGround": rivet_ground,
        "needleTwistMacroRad": cfg.needle_twist_macro_rad,
        "needleTwistMicroRad": cfg.needle_twist_micro_rad,
        "baseRadiusM": cfg.r0_m,
        "topHeightM": z_top,
        "parabolaA": cfg.parabola_a,
    }


def tracks_for_case(cfg: ControlVector, n_points: int = 21) -> List[Dict[str, Any]]:
    """Parabolic tracks sampled at t = 0, 0.5, 1 for each branch."""
    tracks = parabolic_needle_tracks(cfg, n_points=n_points)
    out = []
    for tr in tracks:
        idx = [0, n_points // 2, n_points - 1]
        points = [
            {
                "t": float(i / (n_points - 1)),
                "x": float(tr["x"][i]),
                "y": float(tr["y"][i]),
                "z": float(tr["z"][i]),
                "r": float(tr["r"][i]),
                "azimuth": float(tr["azimuth"][i]),
            }
            for i in idx
        ]
        out.append({"branch": int(tr["branch_id"]), "gamma": float(tr["gamma"]), "points": points})
    return out


def build_payload() -> Dict[str, Any]:
    from dataclasses import replace

    base = ControlVector()
    cases = [
        ("default", base),
        ("stronger_swirl", replace(base, u_max_ref=36.0)),
        ("cyl_inflow_off", replace(base, cyl_enabled=False, u_inflow_ms=0.0)),
        ("weak_dust", replace(base, seed_circulations=base.seed_circulations)),
        ("twisted", replace(base, theta_gyre_rad=0.1, gain=0.35,
                            needle_twist_macro_rad=0.2, needle_twist_micro_rad=0.01)),
    ]
    # weak_dust is a debris-mounted variant; set its dust loading through the
    # same default DebrisLiftConfig by scaling the dust_loading_scale is not a
    # ControlVector field, so the browser case uses dustLoadingScale=0.1 and
    # the Python value is produced by a temporary DebrisLiftConfig read below.
    payload_cases = []
    for name, cfg in cases[:4] + cases[4:]:
        state = state_for_case(cfg)
        if name == "weak_dust":
            dcfg = DebrisLiftConfig(dust_loading_scale=0.1)
            ring_ground = state["dustRingRadiusGroundM"]
            ring = _rivet_probe(ring_ground, 0.0, cfg, dcfg)
            state["dustRingPeakGround"] = float(ring["c_dust"][0, 0])
            state["effectiveViscosityRatio"] = float(
                ring["nu_eff"][0, 0] / (dcfg.nu_air_m2s + dcfg.nu_turb_base_m2s)
            )
        payload_cases.append(
            {
                "name": name,
                "controls": controls_from_cfg(cfg),
                "state": state,
                "tracks": tracks_for_case(cfg),
            }
        )
    # controls of weak_dust carry the matching loading scale
    payload_cases[3]["controls"]["dustLoadingScale"] = 0.1

    cfg0 = base
    omega = np.array([[0.0, 0.0, 1.0]])
    u = np.array([[1.0, 0.0, 0.0]])
    du = rodrigues_twist_increment(u, omega, theta_rad=THETA_NEEDLE_MACRO_RAD)
    rodrigues_ratio = float(np.linalg.norm(du) / np.linalg.norm(u))
    identities = {
        "zetaLegacyOverExactGround": float(
            zeta_axis_legacy_pdf(np.array([0.0]), cfg0)[0]
            / zeta_axis_exact(np.array([0.0]), cfg0)[0]
        ),
        "oneOverSqrtE": float(1.0 / math.sqrt(math.e)),
        "rodriguesRatioMacroRad": rodrigues_ratio,
        "rodriguesExpectedTwoSinHalf": float(2.0 * math.sin(0.5 * THETA_NEEDLE_MACRO_RAD)),
        "rhoS": RHO_S,
        "deltaLclPa": DELTA_LCL_PA,
        "phi": PHI,
        "thetaBNeedleMacroRad": THETA_NEEDLE_MACRO_RAD,
        "thetaNeedleMicroRad": THETA_NEEDLE_MICRO_RAD,
    }
    return {
        "generated_by": "research/tornado_master_equation_lab/scripts/export_app_reference.py",
        "sources": [
            "master_lab/config.py",
            "master_lab/cone_profile.py",
            "master_lab/lateral_cylinder.py",
            "master_lab/debris_lift_module.py",
            "master_lab/needles_twist.py",
        ],
        "cases": payload_cases,
        "identities": identities,
    }


def write_ts(payload: Dict[str, Any], path: Path = OUT_TS) -> None:
    header = (
        "// AUTO-GENERATED by research/tornado_master_equation_lab/scripts/"
        "export_app_reference.py\n"
        "// Do not edit by hand. Regenerate with:\n"
        "//   python3 research/tornado_master_equation_lab/scripts/export_app_reference.py\n"
        "// Values are produced by the original Python master_lab functions and are\n"
        "// compared with the browser port in masterEquation.selftest.ts.\n"
    )
    body = json.dumps(payload, indent=2, ensure_ascii=False)
    path.write_text(f"{header}export const MASTER_EQUATION_REFERENCE = {body} as const;\n",
                    encoding="utf-8")


def main() -> None:
    payload = build_payload()
    write_ts(payload)
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(payload, indent=2, ensure_ascii=False), encoding="utf-8")
    cfg = payload["cases"][0]
    print(f"wrote {OUT_TS}")
    print(f"wrote {OUT_JSON}")
    print("default state:",
          json.dumps({k: round(v, 6) if isinstance(v, float) else v
                      for k, v in cfg["state"].items()}, indent=1))


if __name__ == "__main__":
    main()
