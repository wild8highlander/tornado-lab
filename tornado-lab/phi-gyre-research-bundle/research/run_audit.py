#!/usr/bin/env python3
"""Run the independent point-vortex audit and write reproducible artifacts.

Usage (from the unpacked bundle):
    python research/run_audit.py

The script intentionally does not import or execute the upstream L17 program.
It can compare its own trajectory with the committed upstream JSON when that
file is present, but the comparison is a reproducibility check, not DNS or
tornado validation.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import platform
from pathlib import Path
from typing import Any, Dict, List, Sequence

import numpy as np

from phi_model import (
    PHI, PHI_TABLE2, RANKINE_DELTA2,
    cassini_certificate, d5_modes, direct_linearization,
    dominant_frequency, fibonacci_spectrum, hamiltonian,
    integrate_trajectory, kinetic_energy_proxy, lifetime_chain,
    lifetime_in_turnovers, rg_map, rectangular_positions,
    symmetric_family_residual, universal_spectrum, zero_drift_identity,
    zero_drift_scan,
)

HERE = Path(__file__).resolve().parent
BUNDLE = HERE.parent
DEFAULT_OUTPUT = HERE / "results"


def write_json(path: Path, value: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8") as handle:
        json.dump(value, handle, ensure_ascii=False, indent=2, allow_nan=False)
        handle.write("\n")


def write_trajectory_csv(path: Path, rows: Sequence[Dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fields = ["step", "time", "R1", "R2", "rho", "impulse_x", "impulse_y"]
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        for row in rows:
            writer.writerow({key: row[key] for key in fields})


def write_convergence_csv(path: Path, coarse: Sequence[Dict[str, Any]], fine: Sequence[Dict[str, Any]]) -> Dict[str, float]:
    if len(coarse) != len(fine):
        raise ValueError("coarse and fine trajectories must have aligned sample counts")
    path.parent.mkdir(parents=True, exist_ok=True)
    max_r1 = max_r2 = 0.0
    final_r1 = final_r2 = 0.0
    with path.open("w", encoding="utf-8", newline="") as handle:
        fields = ["time", "R1_dt_0.002", "R1_dt_0.001", "R2_dt_0.002", "R2_dt_0.001", "abs_dR1", "abs_dR2"]
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        for a, b in zip(coarse, fine):
            if abs(float(a["time"]) - float(b["time"])) > 1e-12:
                raise ValueError("trajectory time grids are not aligned")
            dr1 = abs(float(a["R1"]) - float(b["R1"]))
            dr2 = abs(float(a["R2"]) - float(b["R2"]))
            max_r1, max_r2 = max(max_r1, dr1), max(max_r2, dr2)
            final_r1, final_r2 = dr1, dr2
            writer.writerow({
                "time": a["time"], "R1_dt_0.002": a["R1"], "R1_dt_0.001": b["R1"],
                "R2_dt_0.002": a["R2"], "R2_dt_0.001": b["R2"],
                "abs_dR1": dr1, "abs_dR2": dr2,
            })
    return {"max_abs_dR1": max_r1, "max_abs_dR2": max_r2,
            "final_abs_dR1": final_r1, "final_abs_dR2": final_r2}


def algebra_audit() -> Dict[str, Any]:
    exact = [
        ("phi^2 = phi + 1", PHI**2 - (PHI + 1.0)),
        ("phi - 1 = 1/phi", (PHI - 1.0) - 1.0 / PHI),
        ("phi^2 + 1 = phi + 2", (PHI**2 + 1.0) - (PHI + 2.0)),
        ("phi^2 + 1 = sqrt(5)*phi", (PHI**2 + 1.0) - math.sqrt(5.0) * PHI),
        ("phi^2 - phi - 1 = 0", PHI**2 - PHI - 1.0),
        ("2*phi^2 - phi - 2 = phi", (2.0 * PHI**2 - PHI - 2.0) - PHI),
        ("phi^2 - 1 = phi", (PHI**2 - 1.0) - PHI),
    ]
    rounded = [
        ("0.95/(2*ln(phi))", 0.95 / (2.0 * math.log(PHI)), 0.9871),
        ("1/phi^2", 1.0 / PHI**2, 0.3819660112501051),
        ("sqrt(1+ln(600))*0.08", math.sqrt(1.0 + math.log(600.0)) * 0.08, 0.2176),
    ]
    return {
        "phi": PHI,
        "exact": [{"identity": name, "residual": float(value)} for name, value in exact],
        "exact_max_abs_residual": max(abs(float(value)) for _, value in exact),
        "rounded": [{"quantity": name, "computed": float(value), "printed": float(printed),
                     "absolute_difference": abs(float(value) - float(printed))}
                    for name, value, printed in rounded],
    }


def zero_drift_audit() -> Dict[str, Any]:
    asymmetric = [g for g, _, _ in PHI_TABLE2 if g[0] != g[1]]
    symmetric = [g for g, _, _ in PHI_TABLE2 if g[0] == g[1]]
    t_grid = (0.3, 0.8, 1.5)
    scans: List[Dict[str, Any]] = []
    for gamma in asymmetric:
        for t in t_grid:
            result = zero_drift_scan(gamma, t, n_scan=4000)
            scans.append({"G": list(gamma), "t": t,
                          "root_count": result["root_count"], "roots": result["roots"],
                          "interval": result["interval"]})
    identity_rows: List[Dict[str, Any]] = []
    for gamma in asymmetric:
        for t in t_grid:
            for fraction in (0.3, 0.8, 1.2, 2.5):
                r1 = 2.0 * t
                result = zero_drift_identity(r1, fraction * r1, gamma)
                identity_rows.append({"G": list(gamma), "t": t,
                                      "r2_over_r1": fraction,
                                      "relative_residual": result["relative_residual"]})
    family = [{"G": list(g), "normalized_residual": symmetric_family_residual(g, t_grid)}
              for g in symmetric]
    return {
        "convention": "standard Kirchhoff velocity; R1=2*t; scan R2 in [0.1*R1,5*R1]",
        "algebraic_certificates": [cassini_certificate(g) for g in asymmetric],
        "scans": scans,
        "scan_root_count_total": sum(row["root_count"] for row in scans),
        "scan_limitation": "Finite t values and finite R2 interval; algebraic certificates supply the separate no-solution argument for the listed abc rows.",
        "identity_max_relative_residual": max(row["relative_residual"] for row in identity_rows),
        "identity_rows": identity_rows,
        "symmetric_family": family,
        "symmetric_family_max_residual": max(row["normalized_residual"] for row in family),
    }


def spectrum_audit() -> Dict[str, Any]:
    universal = universal_spectrum()
    reference = d5_modes(1.0, PHI, 1.0)
    direct = direct_linearization((1.0, 1.0, PHI, PHI))
    literal = direct_linearization((1.0, 1.0, PHI, PHI), literal_monograph=True)
    reference_rates = reference["sigma"]
    direct_rates = direct["positive_rates"]
    rate_deviation = max(abs(a / b - 1.0) for a, b in zip(direct_rates, reference_rates))
    table: List[Dict[str, Any]] = []
    kappa = universal["kappa"]
    for gamma, _, subset in PHI_TABLE2:
        if gamma[0] != gamma[1] or gamma[2] != gamma[3]:
            continue
        g1, g2 = float(gamma[0]), float(gamma[2])
        cubic = d5_modes(g1, g2, 1.0)
        linear = direct_linearization((g1, g1, g2, g2))
        universal_prediction = [g1 / (2.0 * math.pi) * value for value in kappa]
        table.append({
            "G": list(gamma), "subset": subset,
            "layer_ratio_G2_over_G1": g2 / g1,
            "cubic_sigma": cubic["sigma"],
            "direct_linearization_sigma": linear["positive_rates"],
            "cubic_vs_direct_max_relative_deviation": max(
                abs(a / b - 1.0) for a, b in zip(cubic["sigma"], linear["positive_rates"])
            ),
            "universal_kappa_prediction": universal_prediction,
            "universal_prediction_max_relative_deviation": max(
                abs(a / b - 1.0) for a, b in zip(cubic["sigma"], universal_prediction)
            ),
            "jacobian_fd_scaled_error": linear["jacobian_fd_scaled_error"],
        })
    return {
        "geometry_convention": "symmetric rectangle R1/R2=rho; D.5 cubic is evaluated at rho=phi",
        "universal_cubic": universal,
        "reference_cubic": reference,
        "reference_direct_linearization": direct,
        "literal_old_extract_linearization": literal,
        "reference_cubic_vs_direct_max_relative_deviation": rate_deviation,
        "literal_convention_warning": "The old text extract's extra 1/Gamma_i changes the spectrum; the corrected DOCX/standard form is the one matching D.5.",
        "symmetric_table": table,
        "universality_warning": "The universal kappa prediction assumes exactly Gamma2/Gamma1=phi. Integer Fibonacci pairs only approximate phi; their deviations are listed rather than hidden.",
    }


def energy_and_lifetime_audit() -> Dict[str, Any]:
    positions = rectangular_positions(PHI, 1.0)
    gamma = (1.0, 1.0, PHI, PHI)
    energy = kinetic_energy_proxy(positions, gamma)
    chain = lifetime_chain()
    units = lifetime_in_turnovers()
    return {
        "energy_configuration": {"G": list(gamma), "R1": PHI, "R2": 1.0},
        "kinetic_energy_proxy": energy,
        "kinetic_energy_proxy_target_3_over_pi": 3.0 / math.pi,
        "kinetic_energy_proxy_abs_error": abs(energy - 3.0 / math.pi),
        "hamiltonian_unregularized": hamiltonian(positions, gamma),
        "hamiltonian_rankine_regularized": hamiltonian(positions, gamma, RANKINE_DELTA2),
        "lifetime_chain": chain,
        "lifetime_units": units,
        "unit_warning": "tau_phi=365.792... is model time. With Delta t_turnover=2*pi*R2^2/(Gamma1+Gamma2)=2.399963..., tau_phi is 152.4158 turnovers, not 366 turnovers. The old extract and corrected DOCX use different wording.",
        "calibration_warning": "gamma_calibration in lifetime_chain is fitted to lambda(C_s0)=-0.009; it is not an independent derivation of stability.",
    }


def trajectory_audit(output: Path, upstream_path: Path | None) -> Dict[str, Any]:
    gamma = (89.0, 89.0, 144.0, 144.0)
    coarse = integrate_trajectory(gamma, r2=1.0, dt=0.002, steps=12000,
                                  record_every=1, perturbation=1e-6, rho=PHI)
    fine = integrate_trajectory(gamma, r2=1.0, dt=0.001, steps=24000,
                                record_every=2, perturbation=1e-6, rho=PHI)
    coarse_rows = coarse["rows"]
    fine_rows = fine["rows"]
    write_trajectory_csv(output / "trajectory_dt0.002.csv", coarse_rows)
    convergence = write_convergence_csv(output / "dt_convergence.csv", coarse_rows, fine_rows)

    # Upstream's stored series are sampled after steps 1,3,5,... while its
    # metadata calls the spacing dt_rec=2*dt.  Compare by step, not by an
    # incorrectly inferred absolute initial time.
    odd_rows = [row for row in coarse_rows if int(row["step"]) % 2 == 1]
    comparison: Dict[str, Any] = {"available": False}
    if upstream_path is not None and upstream_path.exists():
        with upstream_path.open(encoding="utf-8") as handle:
            upstream = json.load(handle)
        modes = upstream.get("modes", {})
        old_r1 = np.asarray(modes.get("R1_series", []), dtype=float)
        old_r2 = np.asarray(modes.get("R2_series", []), dtype=float)
        if len(old_r1) == len(odd_rows) and len(old_r2) == len(odd_rows):
            new_r1 = np.asarray([row["R1"] for row in odd_rows])
            new_r2 = np.asarray([row["R2"] for row in odd_rows])
            comparison = {
                "available": True, "samples": len(odd_rows),
                "alignment": "our steps 1,3,...,11999 vs upstream stored series",
                "max_abs_dR1": float(np.max(np.abs(new_r1 - old_r1))),
                "max_abs_dR2": float(np.max(np.abs(new_r2 - old_r2))),
                "upstream_tally": upstream.get("tally"),
                "upstream_rho_max": modes.get("rho_max"),
                "upstream_barrier_gap": modes.get("barrier_gap"),
            }

    # A uniform, explicitly timed FFT series: steps 2,4,...,12000, dt_rec=.004.
    uniform = [row for row in coarse_rows if int(row["step"]) > 0 and int(row["step"]) % 2 == 0]
    r1 = np.asarray([row["R1"] for row in uniform])
    r2 = np.asarray([row["R2"] for row in uniform])
    rho = r1 / r2
    freq_r2 = dominant_frequency(r2, 0.004)
    freq_rho = dominant_frequency(rho, 0.004)
    odd_rho = np.asarray([row["rho"] for row in odd_rows])
    summary = {
        "model": "four-point-vortex RK4, not a 3D DNS/tornado simulation",
        "gamma": list(gamma), "dt": 0.002, "T": 24.0,
        "perturbation": 1e-6, "initial_rho": PHI,
        "trajectory_rows": len(coarse_rows),
        "fft_samples": len(uniform), "fft_dt": 0.004,
        "fft_R2": freq_r2, "fft_rho": freq_rho,
        "claimed_frequency_119_over_24": 119.0 / 24.0,
        "rho_max_all_rows": float(np.max([row["rho"] for row in coarse_rows])),
        "rho_min_all_rows": float(np.min([row["rho"] for row in coarse_rows])),
        "rho_max_upstream_aligned_samples": float(np.max(odd_rho)),
        "golden_barrier_gap_aligned_samples": float(PHI - np.max(odd_rho)),
        "rho_min_aligned_samples": float(np.min(odd_rho)),
        "impulse_initial": [coarse_rows[0]["impulse_x"], coarse_rows[0]["impulse_y"]],
        "impulse_final": [coarse_rows[-1]["impulse_x"], coarse_rows[-1]["impulse_y"]],
        "impulse_max_abs_drift": [
            float(np.max(np.abs(np.asarray([row["impulse_x"] for row in coarse_rows]) - coarse_rows[0]["impulse_x"]))),
            float(np.max(np.abs(np.asarray([row["impulse_y"] for row in coarse_rows]) - coarse_rows[0]["impulse_y"]))),
        ],
        "dt_convergence": convergence,
        "upstream_comparison": comparison,
        "interpretation_limit": "Reproduction of a point-vortex trajectory and its FFT does not validate the monograph's LES, DNS bridge, golden barrier as a physical law, or tornado behavior.",
    }
    write_json(output / "trajectory_summary.json", summary)
    return summary


def source_reconciliation() -> Dict[str, Any]:
    """Record source conflicts without silently choosing a convenient claim."""
    return {
        "geometry": {
            "status": "convention_corrected_in_local_lab",
            "monograph": "rho=R1/R2=phi, hence R2=R1/phi",
            "previous_lab_seed": "R2/R1=phi and circulations 13,21,34,55",
            "current_lab_seed": "R1/R2=phi and symmetric circulations 13,13,21,21; reduced 3D parameterization only",
        },
        "kirchhoff_equations": {
            "status": "different_local_revisions",
            "corrected_docx_and_repair_log": "standard induced velocity without division by Gamma_i; equation (2) uses the corresponding Hamiltonian signs/factor",
            "reference_phi_monograph_extract_txt": "contains a different equation (2)-(3) representation, including an extra 1/Gamma_i in equation (3)",
            "calculation_choice": "standard DOCX/Kirchhoff form by default; literal old extract retained only as an explicit comparison",
        },
        "epsilon_vs_mu": {
            "status": "distinct_quantities",
            "mu": "(Gamma3+Gamma4)/(Gamma1+Gamma2)",
            "epsilon": "geometric |R1/R2-phi| claim; not interchangeable with |mu-phi|",
        },
        "lifetime_units": {
            "status": "resolved_by_explicit_turnover_definition",
            "tau_phi_model_time": 365.79229229212825,
            "turnover_model_time": 2.399963229728653,
            "tau_phi_in_turnovers": 152.4157902758726,
            "old_extract_and_some_reports": "use 366 turnovers wording",
            "corrected_docx_section_5_5": "uses approximately 152.4 turnovers",
        },
        "verification_tally": {
            "status": "unresolved_source_metadata_difference",
            "reports": "WIN 15, DRAW 1, LOSS 0 (cross-language row may depend on Julia availability)",
            "latest_upstream_json": "WIN 16, DRAW 0, LOSS 0",
            "treatment": "preserved as source metadata; not counted as an independent physical validation",
        },
        "dynamic_claims": {
            "status": "not_independently_validated_as_physics",
            "point_vortex_reproduction": "trajectory and FFT can be reproduced",
            "not_established": "LES constant, DNS bridge, general golden barrier, attractor measure, tornado validation",
        },
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    historical_upstream = BUNDLE / "source/research_col_smar/results/extra17_phiaudit_latest.json"
    parser.add_argument(
        "--upstream-json", type=Path,
        default=historical_upstream if historical_upstream.is_file() else None,
        help="optional historical upstream JSON; excluded from the new archive scope",
    )
    parser.add_argument(
        "--no-upstream", action="store_true",
        help="run only local point-vortex calculations, even when an upstream file exists",
    )
    args = parser.parse_args()
    output = args.output.resolve()
    output.mkdir(parents=True, exist_ok=True)

    results: Dict[str, Any] = {
        "schema": "phi-independent-audit-v1",
        "created_by": "research/run_audit.py",
        "python": platform.python_version(),
        "numpy": np.__version__,
        "scope": "Independent point-vortex arithmetic and source reconciliation; not DNS/tornado validation.",
        "algebra": algebra_audit(),
        "fibonacci": fibonacci_spectrum(),
        "rg_map": rg_map(),
        "zero_drift": zero_drift_audit(),
        "spectrum": spectrum_audit(),
        "energy_and_lifetime": energy_and_lifetime_audit(),
        "source_reconciliation": source_reconciliation(),
    }
    upstream_path = (
        args.upstream_json.resolve()
        if args.upstream_json is not None and not args.no_upstream
        else None
    )
    results["trajectory"] = trajectory_audit(output, upstream_path)
    write_json(output / "audit_results.json", results)

    # A compact machine-readable headline file is convenient for downstream use.
    headline = {
        "phi": PHI,
        "reference_sigma": results["spectrum"]["reference_cubic"]["sigma"],
        "reference_direct_sigma": results["spectrum"]["reference_direct_linearization"]["positive_rates"],
        "reference_cubic_vs_direct_max_relative_deviation": results["spectrum"]["reference_cubic_vs_direct_max_relative_deviation"],
        "tau_phi_model_time": results["energy_and_lifetime"]["lifetime_units"]["tau_phi_model_time"],
        "tau_phi_in_turnovers": results["energy_and_lifetime"]["lifetime_units"]["tau_phi_in_turnovers"],
        "trajectory_frequency_R2": results["trajectory"]["fft_R2"]["frequency"],
        "trajectory_frequency_rho": results["trajectory"]["fft_rho"]["frequency"],
        "zero_drift_scan_root_count_total": results["zero_drift"]["scan_root_count_total"],
        "zero_drift_identity_max_relative_residual": results["zero_drift"]["identity_max_relative_residual"],
        "dt_convergence": results["trajectory"]["dt_convergence"],
        "validation_status": "point-vortex reproducibility only; no tornado or DNS validation",
    }
    write_json(output / "headline.json", headline)
    print(json.dumps(headline, ensure_ascii=False, indent=2))
    print(f"Wrote audit artifacts to {output}")


if __name__ == "__main__":
    main()
