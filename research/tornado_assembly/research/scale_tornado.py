#!/usr/bin/env python3
"""Block 6 — scaling the structural tornado by an observed multiplier.

Physical picture
----------------
The base structural model (blocks 1-5) is a single scale case anchored to
the committed Moore-2013 track (length, duration, storm speed).  Real
tornadoes are not all the same size: each one carries its own multiplier
``lambda``.  From an overhead observation we measure a track length ``L``
and a damage/radar width ``W``.  A single radial multiplier is derived from
those two observed lengths and then applied to every linear (and, by a
chosen velocity exponent, dynamic) quantity of the structural model.

Run: ``python3 research/tornado_assembly/research/scale_tornado.py``
"""
from __future__ import annotations

import csv
import gzip
import json
import math
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import (  # noqa: E402
    B_CONST,
    CP_AIR,
    DATA_DIR,
    DURATION_S,
    G,
    H_TRUNK,
    PHI,
    PLOTS_DIR,
    R_CORE,
    R_FUNNEL,
    RHO_REF,
    STORM_SPEED_MS,
    STREAM_WIDTH_M,
    T_REF,
    U_IN_DESIGN,
    V_MAX,
    ensure_dirs,
    write_csv,
    write_json,
)

CATALOG_PATH = Path(__file__).resolve().parents[3] / "empirical" / "data" / "curated" / "tornado_catalog.csv.gz"

# Base scales of the structural model (the committed Moore-2013 anchor case).
BASE_LENGTH_M = STORM_SPEED_MS * DURATION_S          # storm track length at base scale
BASE_WIDTH_M = 2.0 * R_FUNNEL                       # funnel diameter at base scale
BASE_RADIUS_M = R_CORE                              # core radius at base scale

MILES_TO_M = 1609.344
YARDS_TO_M = 0.9144

# Velocity exponent for dynamic scaling: 1.0 = linear self-similarity
# (V ~ lambda), 0.5 = Froude-like (V ~ sqrt(lambda)).
DEFAULT_VELOCITY_EXPONENT = 1.0


def length_multiplier(length_m: float) -> float:
    """Multiplier from an observed track length."""
    return float(length_m) / BASE_LENGTH_M


def width_multiplier(width_m: float) -> float:
    """Multiplier from an observed width (damage swath / radar)."""
    return float(width_m) / BASE_WIDTH_M


def radial_multiplier(length_m: float | None = None,
                     width_m: float | None = None,
                     w_length: float = 0.5,
                     w_width: float = 0.5) -> float:
    """Radial multiplier from observed length and width.

    Geometric weighted mean in log space:

        ln(lambda) = (w_L ln(L/L0) + w_W ln(W/W0)) / (w_L + w_W)

    With equal weights this is sqrt((L/L0)(W/W0)): one number that blends
    the along-track and across-track observed scales into a single radial
    scale factor for the tornado.
    """
    logs: list[float] = []
    weights: list[float] = []
    if length_m is not None and float(length_m) > 0.0:
        logs.append(math.log(float(length_m) / BASE_LENGTH_M))
        weights.append(float(w_length))
    if width_m is not None and float(width_m) > 0.0:
        logs.append(math.log(float(width_m) / BASE_WIDTH_M))
        weights.append(float(w_width))
    if not logs:
        return 1.0
    wsum = sum(weights)
    return float(math.exp(sum(w * l for w, l in zip(weights, logs)) / wsum))


def scale_model(lam: float, velocity_exponent: float = DEFAULT_VELOCITY_EXPONENT) -> dict:
    """Scale the structural model by a single radial multiplier ``lam``.

    Lengths scale by ``lam``.  Velocities scale by ``lam**velocity_exponent``.
    Pressures (rho V^2) scale by ``lam**(2*velocity_exponent)``.  Mass fluxes
    (rho V R^2) scale by ``lam**(2 + velocity_exponent)``.
    """
    a = float(velocity_exponent)
    lam = float(lam)
    # base water flux from block 3
    try:
        bw = json.loads((DATA_DIR / "b_water.json").read_text(encoding="utf-8"))
        base_water_flux = float(bw["captured_water"]["water_mass_flux_kg_s"])
        base_trunk_load = float(bw["water_partition"]["baseline"]["trunk_water_flux_kg_s"])
    except Exception:
        base_water_flux = None
        base_trunk_load = None
    # base debris zmax
    try:
        sd = json.loads((DATA_DIR / "screws_debris.json").read_text(encoding="utf-8"))
        base_zmax = max(s["height_max_m"] for s in sd["trajectory_summaries"])
    except Exception:
        base_zmax = None

    out = {
        "lambda": lam,
        "velocity_exponent": a,
        "R_core_m": lam * R_CORE,
        "R_funnel_m": lam * R_FUNNEL,
        "R_funnel_over_R_core": PHI,
        "H_trunk_m": lam * H_TRUNK,
        "V_max_ms": (lam ** a) * V_MAX,
        "U_in_ground_ms": (lam ** a) * U_IN_DESIGN,
        "stream_width_m": lam * STREAM_WIDTH_M,
        "duration_s": lam * DURATION_S,
        "storm_speed_ms": (lam ** a) * STORM_SPEED_MS,
        "pressure_deficit_center_pa": (lam ** (2 * a)) * (RHO_REF * V_MAX ** 2),
        "pressure_deficit_core_edge_pa": (lam ** (2 * a)) * (RHO_REF * V_MAX ** 2 * 0.5),
        "water_mass_flux_kg_s": None if base_water_flux is None else (lam ** (2 + a)) * base_water_flux,
        "trunk_water_flux_kg_s": None if base_trunk_load is None else (lam ** (2 + a)) * base_trunk_load,
        "debris_zmax_m": None if base_zmax is None else lam * base_zmax,
        "b_const": B_CONST,
        "note": ("Linear (lambda) scaling of geometry; dynamics follow the chosen velocity exponent. "
                 "Structural ratios (phi, b, trace invariant) are unchanged by scaling."),
    }
    return out


def read_catalog_sample() -> list[dict]:
    """Read the committed SPC catalog and return one row per single-segment track."""
    rows: list[dict] = []
    if not CATALOG_PATH.exists():
        return rows
    with gzip.open(CATALOG_PATH, "rt", encoding="utf-8", errors="replace") as fh:
        reader = csv.DictReader(fh)
        for r in reader:
            try:
                mag = int(float(r["mag"]))
                L = float(r["len"])
                W = float(r["wid"])
                ns = int(float(r["ns"]))
                sn = int(float(r["sn"]))
                sg = int(float(r["sg"]))
            except (TypeError, ValueError, KeyError):
                continue
            if mag < 0 or mag > 5:
                continue
            if L <= 0 or W <= 0:
                continue
            if not (ns == 1 and sn == 1 and sg == 1):
                continue
            Lm = L * MILES_TO_M
            Wm = W * YARDS_TO_M
            rows.append({
                "om": r.get("om"),
                "yr": r.get("yr"),
                "st": r.get("st"),
                "mag": mag,
                "len_miles": L,
                "wid_yards": W,
                "length_m": Lm,
                "width_m": Wm,
                "lambda_L": length_multiplier(Lm),
                "lambda_W": width_multiplier(Wm),
                "lambda_r": radial_multiplier(Lm, Wm),
            })
    return rows


def aggregate_by_rating(rows: list[dict]) -> dict:
    agg: dict[int, list[dict]] = defaultdict(list)
    for r in rows:
        agg[r["mag"]].append(r)

    out: dict[str, dict] = {}
    for mag in sorted(agg):
        rs = agg[mag]
        ll = np.array([r["lambda_L"] for r in rs], dtype=float)
        lw = np.array([r["lambda_W"] for r in rs], dtype=float)
        lr = np.array([r["lambda_r"] for r in rs], dtype=float)
        out[str(mag)] = {
            "rating": f"EF{mag}",
            "count": len(rs),
            "lambda_L_mean": float(np.mean(ll)),
            "lambda_L_median": float(np.median(ll)),
            "lambda_W_mean": float(np.mean(lw)),
            "lambda_W_median": float(np.median(lw)),
            "lambda_r_mean": float(np.mean(lr)),
            "lambda_r_median": float(np.median(lr)),
            "lambda_r_min": float(np.min(lr)),
            "lambda_r_max": float(np.max(lr)),
        }
    return out


def spearman(xs: list[float], ys: list[float]) -> float:
    """Simple Spearman rank correlation (no scipy dependency needed)."""
    n = len(xs)
    if n < 2:
        return 0.0
    rx = {v: i for i, v in enumerate(sorted(set(xs)))}
    # rank with ties averaged
    def ranks(arr):
        order = sorted(range(n), key=lambda i: arr[i])
        r = [0.0] * n
        i = 0
        while i < n:
            j = i
            while j + 1 < n and arr[order[j + 1]] == arr[order[i]]:
                j += 1
            avg = (i + j) / 2.0 + 1.0
            for k in range(i, j + 1):
                r[order[k]] = avg
            i = j + 1
        return r
    rxr = ranks(xs)
    ryr = ranks(ys)
    mx = sum(rxr) / n
    my = sum(ryr) / n
    num = sum((rxr[i] - mx) * (ryr[i] - my) for i in range(n))
    dx = math.sqrt(sum((v - mx) ** 2 for v in rxr))
    dy = math.sqrt(sum((v - my) ** 2 for v in ryr))
    if dx == 0 or dy == 0:
        return 0.0
    return num / (dx * dy)


def build_report() -> dict:
    ensure_dirs()
    PLOTS_DIR.mkdir(parents=True, exist_ok=True)

    # Moore anchor example (the base case itself).
    moore_L = BASE_LENGTH_M
    moore_W = 1737.36  # committed SPC whole-track max width, m
    moore_lambda_L = length_multiplier(moore_L)
    moore_lambda_W = width_multiplier(moore_W)
    moore_lambda_r = radial_multiplier(moore_L, moore_W)

    # Observed multipliers for a few declared scales.
    declared = {
        "base_model_lambda_1": radial_multiplier(BASE_LENGTH_M, BASE_WIDTH_M),
        "moore_track": {
            "length_m": moore_L,
            "width_m": moore_W,
            "lambda_L": moore_lambda_L,
            "lambda_W": moore_lambda_W,
            "lambda_r": moore_lambda_r,
        },
        "ten_times_base": radial_multiplier(10 * BASE_LENGTH_M, 10 * BASE_WIDTH_M),
        "fifteen_times_base": radial_multiplier(15 * BASE_LENGTH_M, 15 * BASE_WIDTH_M),
    }

    # Catalog processing.
    rows = read_catalog_sample()
    by_rating = aggregate_by_rating(rows)
    # monotonicity: mean lambda_r should grow with rating
    ratings_sorted = sorted(by_rating, key=lambda k: int(k))
    means = [by_rating[k]["lambda_r_mean"] for k in ratings_sorted]
    monotonic = all(means[i] <= means[i + 1] for i in range(len(means) - 1))
    # spearman between rating and lambda_r
    rho = spearman([r["mag"] for r in rows], [r["lambda_r"] for r in rows])

    # scaled model examples
    scaled_examples = {
        "lambda_1_base": scale_model(1.0),
        "lambda_10": scale_model(10.0),
        "lambda_15": scale_model(15.0),
        "moore_lambda_r": scale_model(moore_lambda_r),
    }

    # write catalog sample (largest 1000 by width) for illustration
    sample = sorted(rows, key=lambda r: r["width_m"], reverse=True)[:1000]
    write_csv(DATA_DIR / "scaling_catalog_sample.csv", sample,
              fieldnames=["om", "yr", "st", "mag", "len_miles", "wid_yards",
                          "length_m", "width_m", "lambda_L", "lambda_W", "lambda_r"])

    # aggregates by decade
    by_decade: dict[str, list[dict]] = defaultdict(list)
    for r in rows:
        try:
            dec = (int(r["yr"]) // 10) * 10
        except (TypeError, ValueError):
            continue
        by_decade[str(dec)].append(r)
    decade_summary = {}
    for dec in sorted(by_decade):
        rs = by_decade[dec]
        lr = np.array([r["lambda_r"] for r in rs], dtype=float)
        decade_summary[dec] = {"count": len(rs), "lambda_r_mean": float(np.mean(lr)),
                               "lambda_r_median": float(np.median(lr))}

    report = {
        "block": "scale_tornado",
        "title": "Scaling the structural tornado by an observed radial multiplier",
        "status": "reduced-order scaling: lambda from observed length/width; structural ratios preserved",
        "base_scales": {
            "BASE_LENGTH_M": BASE_LENGTH_M,
            "BASE_WIDTH_M": BASE_WIDTH_M,
            "BASE_RADIUS_M": BASE_RADIUS_M,
            "base_origin": "storm speed * duration (length) and funnel diameter (width)",
            "velocity_exponent_default": DEFAULT_VELOCITY_EXPONENT,
        },
        "formulas": {
            "lambda_L": "L_observed / BASE_LENGTH_M",
            "lambda_W": "W_observed / BASE_WIDTH_M",
            "lambda_r": "exp((w_L ln(L/L0) + w_W ln(W/W0))/(w_L+w_W)); equal weights -> sqrt((L/L0)(W/W0))",
            "scaled_length": "X' = lambda * X",
            "scaled_velocity": "V' = lambda^a * V  (a = velocity exponent)",
            "scaled_pressure": "p' = lambda^(2a) * p",
            "scaled_mass_flux": "m' = lambda^(2+a) * m",
        },
        "declared_examples": declared,
        "moore_anchor": {
            "note": "Moore track length matches the base length by construction (duration anchor); "
                    "width is the damage swath, ~10x the funnel diameter, so lambda_W >> lambda_L. "
                    "lambda_r blends the two.",
            "lambda_L": moore_lambda_L,
            "lambda_W": moore_lambda_W,
            "lambda_r": moore_lambda_r,
        },
        "catalog": {
            "source": "empirical/data/curated/tornado_catalog.csv.gz",
            "single_segment_tracks_used": len(rows),
            "rating_summary": by_rating,
            "decade_summary": decade_summary,
            "monotonic_lambda_r_by_rating": monotonic,
            "spearman_rating_vs_lambda_r": rho,
            "note": ("Each tornado gets its own lambda.  Ratings are damage-based, so the "
                     "monotonicity check is a consistency test, not a validation of wind speed."),
        },
        "scaled_examples": scaled_examples,
        "model_notes": [
            "lambda is derived from observed lengths only; no empirical value tunes the structural ratios.",
            "Width is a damage swath / radar scale, not the funnel diameter; lambda_W is therefore an upper-ish scale.",
            "Velocity exponent is a declared choice (1.0 linear, 0.5 Froude-like); results are reported for 1.0.",
            "Structural ratios phi, b and the screw trace invariant are dimensionless and unchanged by scaling.",
        ],
    }
    write_json(DATA_DIR / "scaling.json", report)
    write_csv(DATA_DIR / "scaling_by_rating.csv",
              [{"rating": k, **v} for k, v in by_rating.items()],
              fieldnames=["rating", "count", "lambda_L_mean", "lambda_L_median",
                          "lambda_W_mean", "lambda_W_median", "lambda_r_mean",
                          "lambda_r_median", "lambda_r_min", "lambda_r_max"])

    # plot: mean lambda_r by rating
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(figsize=(8, 5))
        rkeys = sorted(by_rating, key=lambda k: int(k))
        x = [int(k) for k in rkeys]
        y = [by_rating[k]["lambda_r_mean"] for k in rkeys]
        ax.bar(x, y, color="#1f77b4")
        ax.set_xlabel("EF rating")
        ax.set_ylabel("mean lambda_r")
        ax.set_title("Mean radial multiplier by EF rating (catalog)")
        ax.set_xticks(x)
        ax.set_xticklabels([f"EF{k}" for k in x])
        fig.tight_layout()
        fig.savefig(PLOTS_DIR / "07_scaling_by_rating.png", dpi=120)
        plt.close(fig)
    except Exception as exc:
        print(f"scale_tornado: plot skipped ({exc})")

    print(f"scale_tornado: catalog single-segment tracks = {len(rows)}")
    print(f"scale_tornado: monotonic lambda_r by rating = {monotonic}, spearman = {rho:.3f}")
    print(f"scale_tornado: Moore lambda_L={moore_lambda_L:.3f} lambda_W={moore_lambda_W:.3f} "
          f"lambda_r={moore_lambda_r:.3f}")
    for k in ratings_sorted:
        print(f"  EF{k}: n={by_rating[k]['count']} mean_lambda_r={by_rating[k]['lambda_r_mean']:.2f}")
    return report


if __name__ == "__main__":
    build_report()
