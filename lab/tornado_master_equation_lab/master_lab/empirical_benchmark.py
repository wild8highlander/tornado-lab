"""Comparison of the master model against published empirical tornado ranges."""

from __future__ import annotations


def _range_score(val: float, lo: float, hi: float) -> tuple[float, str]:
    """Returns a 0..100% score of how well the value fits the empirical interval [lo, hi]."""
    if lo <= val <= hi:
        return 100.0, "MATCH"
    width = max(hi - lo, abs(lo) * 0.25, 1.0)
    dist = (lo - val) if val < lo else (val - hi)
    score = max(0.0, 100.0 * (1.0 - dist / (2.0 * width)))
    status = "PARTIAL" if score >= 40.0 else "MISMATCH"
    return round(score, 1), status


def evaluate_empirical_scorecard(
    si_metrics: dict,
    debris_metrics: dict,
    state_3d_summary: dict,
    z_trans_m: float = 250.0,
) -> dict:
    """Builds a transparent similarity table between the model and real tornado observations.

    Empirical intervals follow open radar and laboratory reviews
    (typical core radius 50-200 m, peak velocities up to 90-110 m/s for the strongest,
    translation 5-15 m/s, a thin near-ground inflow layer ~10-20 m, the presence of a
    two-cell central downdraft channel and a weak echo hole WEH < 1).
    """
    checks = []

    def add(name: str, model_val: float, unit: str, lo: float, hi: float, ref_note: str):
        sc, st = _range_score(model_val, lo, hi)
        checks.append(
            {
                "metric": name,
                "model_value": round(float(model_val), 3),
                "unit": unit,
                "empirical_range": [lo, hi],
                "score_pct": sc,
                "status": st,
                "reference_note": ref_note,
            }
        )

    add(
        "Core radius (mid/upper part)",
        si_metrics["r_c_top_m"],
        "m",
        50.0,
        200.0,
        "Typical order of the core radius of real tornadoes",
    )
    add(
        "Peak tangential velocity (base profile)",
        si_metrics["u_theta_max_ms"],
        "m/s",
        25.0,
        90.0,
        "From moderate EF0-EF1 to strong EF4 (extreme peaks 90-110 m/s)",
    )
    add(
        "Crosswind drift / translation speed (Mode A)",
        state_3d_summary["crosswind_drift_mag_ms"],
        "m/s",
        1.0,
        15.0,
        "Typical translational transport of a vortex is 5-15 m/s",
    )
    add(
        "Transition near-ground layer depth",
        z_trans_m,
        "m",
        10.0,
        30.0,
        "Empirical depth of the main inflow is often ~10-20 m AGL",
    )
    add(
        "Two-cell counterflow fraction (w < 0)",
        si_metrics["counterflow_area_fraction"] * 100.0,
        "%",
        0.5,
        20.0,
        "Central downdraft channel in two-cell vortices",
    )
    add(
        "WEH contrast (axis dust / ring peak)",
        debris_metrics["weh_axis_to_ring_ratio"],
        "fraction",
        0.0,
        0.5,
        "Centrifugal ejection of debris outward (the weak echo hole)",
    )

    overall = round(sum(c["score_pct"] for c in checks) / len(checks), 1)
    return {
        "overall_similarity_pct": overall,
        "checks": checks,
        "scope_note": (
            "The score reflects agreement with published observation ranges; the main "
            "open deviation is the too-thick near-ground layer (z_trans=250 m versus "
            "the typical ~10-20 m)."
        ),
    }
