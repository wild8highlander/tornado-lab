"""Radial profile fit from a Doppler snapshot.

See module docstring in previous version; this version fits the generalized
profile to a storm-centred radial envelope built from the radar polar field.
"""
from __future__ import annotations

import csv
import gzip
import math
from pathlib import Path
from typing import Any, Dict, Optional, Sequence, Tuple

import numpy as np
from scipy import integrate, optimize, stats

_REPO = Path(__file__).resolve().parents[2]  # repository root (empirical/ lives here)


def generalized_profile(r, V_m: float, R_m: float, alpha: float, beta: float):
    r = np.asarray(r, dtype=float)
    R_m = float(max(R_m, 1e-12))
    x = r / R_m
    with np.errstate(divide="ignore", invalid="ignore"):
        xa = np.power(np.where(x > 0.0, x, 0.0), float(alpha))
        xb = np.power(np.where(x > 0.0, x, 0.0), float(alpha + beta))
        denom = 1.0 + (float(alpha) / float(beta)) * xb
        out = float(V_m) * (1.0 + float(alpha) / float(beta)) * xa / np.where(denom != 0.0, denom, 1.0)
    out = np.where(x > 0.0, out, 0.0)
    if np.ndim(r) == 0:
        return float(out)
    return out


def _normalized_phi_scalar(x: float, alpha: float, beta: float) -> float:
    if x <= 0.0:
        return 0.0
    a = float(alpha); b = float(beta)
    return (1.0 + a / b) * x ** a / (1.0 + (a / b) * x ** (a + b))


def cyclostrophic_integral(x, alpha: float, beta: float) -> float:
    x = float(max(x, 1e-12))
    a = float(alpha); b = float(beta)
    ratio = a / b

    def integrand(t: float) -> float:
        phi = (1.0 + ratio) * t ** a / (1.0 + ratio * t ** (a + b))
        return (phi * phi) / t

    val1 = 0.0
    if x < 1.0:
        v, _ = integrate.quad(integrand, x, 1.0, limit=200)
        val1 = float(v)
    v2, _ = integrate.quad(integrand, max(x, 1.0), np.inf, limit=200)
    return float(val1 + v2)


def _saturation_vapour_pressure_pa(T_k: float) -> float:
    Tc = float(T_k) - 273.15
    return 610.94 * math.exp(17.625 * Tc / (Tc + 243.04))


def fit_profile_from_snapshot(
    V_r,
    r_grid,
    phi_grid,
    center_range_m=None,
    center_azimuth_deg=None,
    max_radius_m: float = 8000.0,
    alpha_bounds: Tuple[float, float] = (0.5, 2.0),
    beta_bounds: Tuple[float, float] = (0.3, 2.0),
    modes: Sequence[int] = (2, 4),
    n_bins: int = 40,
):
    V_r = np.asarray(V_r, dtype=float)
    r_grid = np.asarray(r_grid, dtype=float).ravel()
    phi_grid = np.asarray(phi_grid, dtype=float).ravel()

    if V_r.ndim != 2:
        raise ValueError("V_r must be 2-D (n_azimuth, n_range)")
    if V_r.shape[1] != r_grid.shape[0]:
        if V_r.shape[0] == r_grid.shape[0]:
            V_r = V_r.T
        else:
            raise ValueError("V_r range axis does not match r_grid")
    if V_r.shape[0] != phi_grid.shape[0]:
        raise ValueError("V_r azimuth axis does not match phi_grid")

    # Build storm-centred radial envelope.
    R = r_grid[None, :]  # (1, n_range)
    Phi = phi_grid[:, None]  # (n_az, 1)
    Rb = np.broadcast_to(R, V_r.shape)
    Phib = np.broadcast_to(Phi, V_r.shape)

    if center_range_m is not None and center_azimuth_deg is not None:
        cr = float(center_range_m)
        ca = float(center_azimuth_deg)
        # distance from each gate to the vortex centre (flat metric, metres)
        # gate (r, phi) -> (r sin phi, r cos phi); centre (cr sin ca, cr cos ca)
        # use law of cosines on the range/azimuth plane
        d = np.sqrt(
            Rb ** 2 + cr ** 2 - 2.0 * Rb * cr * np.cos(np.deg2rad(Phib - ca))
        )
    else:
        d = Rb.copy()

    # range-weighted? keep as distance
    # Bin by distance
    d_flat = d.ravel()
    v_flat = np.abs(V_r).ravel()
    finite = np.isfinite(v_flat) & np.isfinite(d_flat) & (d_flat <= max_radius_m) & (d_flat > 0)
    d_f = d_flat[finite]
    v_f = v_flat[finite]

    if d_f.size < 10:
        raise ValueError("not enough finite gates for radial fit")

    bins = np.linspace(0.0, max_radius_m, n_bins + 1)
    centers = 0.5 * (bins[1:] + bins[:-1])
    sums = np.zeros(n_bins)
    counts = np.zeros(n_bins)
    idx = np.digitize(d_f, bins) - 1
    idx = np.clip(idx, 0, n_bins - 1)
    for i in range(d_f.size):
        j = idx[i]
        sums[j] += v_f[i]
        counts[j] += 1.0
    # RMS-ish: use mean of |v| per bin (robust to outliers)
    radial = np.where(counts > 0, sums / np.maximum(counts, 1), np.nan)
    # smooth with a 3-bin moving average
    radial_s = np.convolve(np.where(np.isfinite(radial), radial, 0.0),
                           np.ones(3) / 3.0, mode="same")
    radial_s = np.where(counts > 0, radial_s, np.nan)

    mask_fit = np.isfinite(radial_s) & (centers > 0) & (counts > 5)
    r_fit = centers[mask_fit]
    y_fit = radial_s[mask_fit]

    a_lo, a_hi = float(alpha_bounds[0]), float(alpha_bounds[1])
    b_lo, b_hi = float(beta_bounds[0]), float(beta_bounds[1])

    def residuals(params):
        V_m, R_m, alpha, beta = params
        if not (V_m > 0 and R_m > 0):
            return np.full(r_fit.shape[0], 1e6)
        if not (a_lo <= alpha <= a_hi and b_lo <= beta <= b_hi):
            return np.full(r_fit.shape[0], 1e6)
        model = np.asarray(generalized_profile(r_fit, V_m, R_m, alpha, beta), dtype=float).ravel()
        diff = model - y_fit
        # emphasize the core region: Gaussian weight, scale 2 km
        w = np.exp(-r_fit / 2000.0)
        w = np.where(w < 1e-6, 1e-6, w)
        return (diff * w / np.sqrt(np.mean(w ** 2) + 1e-30)).ravel()

    if r_fit.size < 5:
        # fallback
        i_peak = int(np.nanargmax(radial_s)) if np.isfinite(radial_s).any() else 0
        V0 = float(max(radial_s[i_peak] if np.isfinite(radial_s[i_peak]) else 10.0, 1.0))
        R0 = float(max(centers[i_peak] if centers.size else 100.0, 10.0))
        sol = np.array([V0, R0, 1.0, 1.0])
    else:
        i_peak = int(np.nanargmax(radial_s)) if np.isfinite(radial_s).any() else 0
        V0 = float(max((radial_s[i_peak] if np.isfinite(radial_s[i_peak]) else 10.0), 1.0))
        R0 = float(max((centers[i_peak] if np.isfinite(radial_s[i_peak]) else 1000.0), 10.0))
        R0 = float(np.clip(R0, 100.0, 5000.0))
        p0 = [V0, R0, 1.0, 1.0]
        lb = [1.0, 100.0, a_lo, b_lo]
        ub = [200.0, 5000.0, a_hi, b_hi]
        try:
            res_ls = optimize.least_squares(residuals, p0, bounds=(lb, ub), max_nfev=10000, method="trf")
            sol = res_ls.x if np.all(np.isfinite(res_ls.x)) else np.array(p0, dtype=float)
        except Exception:
            sol = np.array(p0, dtype=float)

    V_m = float(max(float(sol[0]), 1e-6))
    R_m = float(max(float(sol[1]), 1e-6))
    alpha = float(np.clip(float(sol[2]), a_lo, a_hi))
    beta = float(np.clip(float(sol[3]), b_lo, b_hi))

    model = np.asarray(generalized_profile(r_fit, V_m, R_m, alpha, beta), dtype=float).ravel()
    resid_rms = float(np.sqrt(np.nanmean((model - y_fit) ** 2))) if r_fit.size else float("nan")

    # azimuthal modes: FFT over azimuth at the range ring closest to center_range_m
    if center_range_m is not None:
        ring_idx = int(np.argmin(np.abs(r_grid - float(center_range_m))))
    else:
        ring_idx = int(np.nanargmax(radial_s)) if False else 0
    col = V_r[:, ring_idx] if V_r.shape[1] > ring_idx else V_r[:, 0]
    col = np.where(np.isfinite(col), col, 0.0)

    order = np.argsort(phi_grid)
    phi_sorted = phi_grid[order]
    col_sorted = col[order]
    if np.nanmax(np.abs(phi_sorted)) > 2.0 * np.pi + 1.0:
        phi_rad = np.deg2rad(phi_sorted)
    else:
        phi_rad = phi_sorted

    modes_out: Dict[str, Any] = {}
    for m in modes:
        c = np.mean(col_sorted * np.exp(-1j * float(m) * phi_rad))
        modes_out[f"epsilon_{int(m)}"] = float(np.abs(c))
        modes_out[f"phi_{int(m)}_rad"] = float(np.angle(c))

    return {
        "V_m_ms": V_m,
        "R_m_m": R_m,
        "alpha": alpha,
        "beta": beta,
        "modes": modes_out,
        "r_fit_n_bins": int(r_fit.shape[0]),
        "fit_rms_residual_ms": resid_rms,
        "radial_envelope_peak_ms": float(np.nanmax(radial_s)) if np.isfinite(radial_s).any() else float("nan"),
        "radial_envelope_argmax_m": float(centers[int(np.nanargmax(radial_s))]) if np.isfinite(radial_s).any() else float("nan"),
        "n_azimuth": int(V_r.shape[0]),
        "n_range": int(V_r.shape[1]),
        "center_range_m": None if center_range_m is None else float(center_range_m),
        "center_azimuth_deg": None if center_azimuth_deg is None else float(center_azimuth_deg),
    }


def condensation_funnel_radius(
    dp_center_pa: float,
    sounding: Any,
    alpha: float = 1.0,
    beta: float = 1.0,
    R_m_m: Optional[float] = None,
    dewpoint_k: Optional[float] = None,
    p_inf_pa: Optional[float] = None,
) -> float:
    sounding = sounding if isinstance(sounding, dict) else {}
    meta = sounding.get("meta", {}) if isinstance(sounding.get("meta", None), dict) else {}
    if p_inf_pa is None:
        p_inf_pa = float(meta.get("surface_pressure_pa", sounding.get("surface_pressure_pa", 96600.0)))
    T_surf = float(meta.get("surface_temperature_k", sounding.get("surface_temperature_k", 294.75)))
    if dewpoint_k is None:
        dewpoint_k = float(sounding.get("dewpoint_k", 292.85))

    p_sat = _saturation_vapour_pressure_pa(dewpoint_k)
    dp_center = float(dp_center_pa)
    if not math.isfinite(dp_center) or dp_center <= 0.0:
        return 0.0

    I0 = cyclostrophic_integral(0.0, alpha, beta)
    if I0 <= 0.0:
        return 0.0
    target_ratio = (p_inf_pa - p_sat) / dp_center
    target_I = I0 * target_ratio

    def f(x: float) -> float:
        return cyclostrophic_integral(x, alpha, beta) - target_I

    if target_I >= I0:
        x_sol = 0.0
    elif target_I <= 0.0:
        x_sol = 50.0
    else:
        try:
            x_sol = float(optimize.brentq(f, 1e-6, 50.0, xtol=1e-8, maxiter=300))
        except (ValueError, RuntimeError):
            x_sol = 0.0
    if not math.isfinite(x_sol):
        x_sol = 0.0

    if R_m_m is not None and R_m_m > 0:
        return float(R_m_m * x_sol)
    return float(x_sol)


def _rating_to_number(scale: str, mag) -> Optional[float]:
    scale = str(scale).strip().upper()
    try:
        m = float(mag)
    except (TypeError, ValueError):
        return None
    if scale.startswith("EF") or scale.startswith("F"):
        return m
    return None


def ef_catalog_comparison(
    catalog_path: Optional[Path] = None,
    base_L0_m: float = 22289.4,
    base_W0_m: float = 173.7,
) -> Dict[str, Any]:
    if catalog_path is None:
        catalog_path = _REPO / "empirical" / "data" / "curated" / "tornado_catalog.csv.gz"
    catalog_path = Path(catalog_path)

    rows = []
    with gzip.open(catalog_path, "rt", encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh)
        for row in reader:
            rows.append(row)

    ratings = []
    lambdas = []
    from collections import defaultdict
    groups = defaultdict(list)
    for row in rows:
        try:
            L = float(row["length_km"]) * 1000.0
            W = float(row["width_m"])
        except (TypeError, ValueError):
            continue
        if not (L > 0 and W > 0):
            continue
        if str(row.get("length_valid_flag")) not in ("1", "1.0", "True", "true"):
            continue
        if str(row.get("width_valid_flag")) not in ("1", "1.0", "True", "true"):
            continue
        rnum = _rating_to_number(row.get("rating_scale", ""), row.get("mag_numeric", row.get("mag", "")))
        if rnum is None:
            continue
        lamL = L / base_L0_m
        lamW = W / base_W0_m
        lamr = math.sqrt(max(lamL, 1e-30) * max(lamW, 1e-30))
        ratings.append(rnum)
        lambdas.append(lamr)
        groups[f"{row.get('rating_scale','?')}{int(rnum)}"].append((lamL, lamW, lamr))

    ratings_arr = np.asarray(ratings, dtype=float)
    lambdas_arr = np.asarray(lambdas, dtype=float)
    if ratings_arr.size >= 3:
        rho, pval = stats.spearmanr(ratings_arr, lambdas_arr)
    else:
        rho, pval = float("nan"), float("nan")

    by_rating: Dict[str, Any] = {}
    for key, vals in groups.items():
        arr = np.asarray(vals, dtype=float)
        by_rating[key] = {
            "n": int(arr.shape[0]),
            "lambda_L_median": float(np.median(arr[:, 0])),
            "lambda_W_median": float(np.median(arr[:, 1])),
            "lambda_r_median": float(np.median(arr[:, 2])),
        }

    return {
        "catalog_path": (str(catalog_path.relative_to(_REPO))
                     if catalog_path.is_relative_to(_REPO)
                     else str(catalog_path)),
        "n_records_used": int(ratings_arr.size),
        "base_L0_m": base_L0_m,
        "base_W0_m": base_W0_m,
        "spearman_rho_rating_vs_lambda_r": float(rho) if math.isfinite(rho) else None,
        "spearman_pvalue": float(pval) if math.isfinite(pval) else None,
        "by_rating": by_rating,
        "caveat": "F/EF ratings are damage-based, not direct wind measurements; "
                  "lambda uses damage-survey length/width, not velocity core size.",
    }


def surface_dewpoint_k_from_csv(sounding_csv: Path, utc: str) -> float:
    sounding_csv = Path(sounding_csv)
    with sounding_csv.open("r", encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh)
        for row in reader:
            if row.get("observation_utc") != utc:
                continue
            try:
                z = float(row["height_agl_m"])
            except (TypeError, ValueError):
                z = 0.0
            if z != 0.0:
                continue
            try:
                return float(row["dewpoint_c"]) + 273.15
            except (TypeError, ValueError, KeyError):
                continue
    with sounding_csv.open("r", encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh)
        for row in reader:
            if row.get("observation_utc") != utc:
                continue
            try:
                return float(row["dewpoint_c"]) + 273.15
            except (TypeError, ValueError, KeyError):
                continue
    return 292.85
