"""Run paired Stage-6 atmospheric-FV experiments with/without mixed needles.

Run from the repository root or this file's location:
  python lab/unified/run_stage9_atmospheric_comparison.py --grid 24 --steps 12
"""
from __future__ import annotations
import argparse
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve()
REPO = HERE.parents[2]
LAB = REPO / "lab"
for p in (LAB, LAB / "unified"):
    if str(p) not in sys.path:
        sys.path.insert(0, str(p))

from core.atmospheric_fv import AtmosphericFiniteVolume
from stage2.needle_coupling import CouplingConfig, build_divergence_free_perturbation, inject_perturbation

SCENARIOS = {
    "mixed_balanced": (("filament", 1.0), ("subvortex", 1.0), ("kelvin", 1.0)),
    "filament_dominant": (("filament", 1.8), ("subvortex", 0.8), ("kelvin", 0.7)),
    "subvortex_dominant": (("filament", 0.8), ("subvortex", 1.8), ("kelvin", 0.7)),
    "wave_dominant": (("filament", 0.8), ("subvortex", 0.7), ("kelvin", 1.8)),
}


def coherence_diagnostics(sim):
    """Column-axis coherence from |vertical vorticity| on horizontal slices."""
    rho, u, p, T = sim.primitive()
    omega_z = (np.gradient(u[1], sim.dx, axis=0, edge_order=2)
               - np.gradient(u[0], sim.dy, axis=1, edge_order=2))
    w = np.abs(omega_z)
    x2 = sim.x[:, None]
    y2 = sim.y[None, :]
    centers = []
    slices = []
    for k in range(w.shape[2]):
        wk = w[:, :, k]
        total = float(np.sum(wk))
        if total <= 1e-30:
            continue
        centers.append((float(np.sum(wk*x2)/total), float(np.sum(wk*y2)/total)))
        slices.append(wk.ravel())
    if len(centers) < 2:
        return {"vortex_axis_offset_rms_m": 0.0,
                "vertical_vorticity_overlap_mean": 0.0}
    centers = np.asarray(centers)
    jitter = centers - np.mean(centers, axis=0, keepdims=True)
    overlaps = []
    for a, b in zip(slices[:-1], slices[1:]):
        den = float(np.linalg.norm(a)*np.linalg.norm(b))
        overlaps.append(float(np.dot(a,b)/den) if den > 1e-30 else 0.0)
    return {"vortex_axis_offset_rms_m": float(np.sqrt(np.mean(np.sum(jitter*jitter,axis=1)))),
            "vertical_vorticity_overlap_mean": float(np.mean(overlaps))}


def collect_diagnostics(sim):
    d = sim.diagnostics()
    d.update(coherence_diagnostics(sim))
    return d


def run_case(name, config, steps, mix=None, peak_ms=0.25):
    sim = AtmosphericFiniteVolume(dict(config))
    coupling = None
    injection = None
    if mix is not None:
        cc = CouplingConfig(mix=tuple(mix), peak_perturbation_ms=peak_ms)
        delta, coupling = build_divergence_free_perturbation(sim, cc)
        injection = inject_perturbation(sim, delta)
    initial = collect_diagnostics(sim)
    history = [initial]
    for _ in range(steps):
        sim.step_once()
        history.append(collect_diagnostics(sim))
    return {
        "name": name,
        "needle_coupling": coupling,
        "injection_energy": injection,
        "initial": initial,
        "final": history[-1],
        "history": history,
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--grid", type=int, default=24)
    ap.add_argument("--steps", type=int, default=12)
    ap.add_argument("--peak-perturbation-ms", type=float, default=0.25)
    ap.add_argument("--les", action="store_true", help="enable existing Smagorinsky LES closure")
    ap.add_argument("--sounding-csv", default="")
    ap.add_argument("--sounding-utc", default="")
    ap.add_argument("--output", type=Path, default=REPO/"lab"/"data"/"stage9_atmospheric_needle_comparison.json")
    args = ap.parse_args()
    if args.grid < 8 or args.steps < 0:
        ap.error("grid must be >=8 and steps >=0")
    config = {"nx":args.grid,"ny":args.grid,"nz":args.grid,
              "les_enabled":args.les,"seed":424242}
    if args.sounding_csv:
        config["sounding_csv"] = args.sounding_csv
        config["sounding_utc"] = args.sounding_utc
    baseline = run_case("control_no_needles", config, args.steps)
    cases = [run_case(name, config, args.steps, mix, args.peak_perturbation_ms)
             for name, mix in SCENARIOS.items()]
    base = baseline["final"]
    comparisons = []
    keys = ("vorticity_max_s1", "enstrophy_s2", "kinetic_energy_density_j_m3",
            "radial_velocity_mean_ms", "divergence_rms_s1", "speed_max_ms",
            "vortex_axis_offset_rms_m", "vertical_vorticity_overlap_mean")
    for case in cases:
        row = {"scenario":case["name"]}
        for key in keys:
            a, b = base[key], case["final"][key]
            row[key] = {"control":a,"needles":b,"absolute_delta":b-a,
                        "relative_delta":(b-a)/max(abs(a),1e-30)}
        comparisons.append(row)
    payload = {
        "stage":9,
        "title":"Filtered divergence-free mixed-needle perturbations in atmospheric FV",
        "repository_base":"wild8highlander/tornado-lab main, commit 550ecd6d9690280fb42c11ebc6e96bcfd61cadf74bad1c2ace8a4561c930206b",
        "config":config,"steps":args.steps,"peak_perturbation_ms":args.peak_perturbation_ms,
        "control":baseline,"needle_scenarios":cases,"paired_final_comparisons":comparisons,
        "interpretation":"Exploratory paired sensitivity experiment. Nominal needle scales are sub-grid in the Stage-6 mesh; the applied perturbation is filtered. Differences are not evidence of physical stabilization or observational validation.",
    }
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps(payload,indent=2,ensure_ascii=False)+"\n",encoding="utf-8")
    print(f"wrote {args.output}")
    for row in comparisons:
        v=row["vorticity_max_s1"]
        print(f"{row['scenario']}: peak-vorticity delta={v['absolute_delta']:+.6e} s^-1 ({100*v['relative_delta']:+.3f}%)")

if __name__ == "__main__":
    main()
