"""Full derived-function suite for the SI finite-volume branch (repository formulas only).

The observation-coupling layer produced the physical state (u, v, w, rho, T, p, vapour) but the
repository had no complete set of derived functions computed from it: the
vorticity budget, the pressure deficit, the streamfunction reconstruction,
helicity and the observed sounding indices were missing.  This module closes
that gap with relations that already exist in the repository:

- vorticity and the vortex-stretching diagnostics are the ones already coded
  in ``lab/atmospheric_fv.py::diagnostics`` (``np.gradient`` derivatives and
  the full-tensor stretching term), here written on the same discrete
  operators so the identities hold by construction;
- the pressure deficit is the model's own pressure field minus the committed
  hydrostatic background pressure at the same height (no elliptic inversion
  is needed: the solver already carries ``p``);
- helicity is the dot product ``V . omega``; storm-relative helicity replaces
  ``V`` by ``V - c`` with the committed moving-frame storm motion;
- the horizontal circulation is the per-level streamfunction reconstruction
  of the discrete vertical vorticity (``u = d psi/dy``, ``v = -d psi/dx``);
- the convective indices are the *reported* indices committed in
  ``empirical/data/curated/moore_sounding_indices.csv`` (MUCAPE, MUCIN, LCL,
  precipitable water) plus a theta-e lapse-rate diagnostic computed from the
  committed ``theta_e_k`` column.  The repository contains no moist-adiabat
  or parcel-ascent formula, so CAPE/CIN are not recomputed here: importing a
  Bolton/Roach parcel model would be someone else's calculation.
"""
from __future__ import annotations

import csv
import math
import sys
from pathlib import Path
from typing import Any, Dict, Optional, Tuple

import numpy as np

_trapz = getattr(np, "trapezoid", None) or getattr(np, "trapz")

# folder layout: sibling modules live in tasks/<name>/<name>.py
import sys as _sys
_TASKS = Path(__file__).resolve().parents[1]
_ROOT = _TASKS.parent          # repository root (lab/, app/, empirical/)
for _sib in sorted(_TASKS.glob("*/")):
    if (_sib / (_sib.name + ".py")).is_file() and str(_sib) not in _sys.path:
        _sys.path.append(str(_sib))

from operators import MatrixOperators  # noqa: E402  (path bootstrap)

SRH_DEPTH_M = 3000.0


# ----------------------------------------------------------------- vorticity
def vorticity_components(ops: MatrixOperators, u: np.ndarray, v: np.ndarray,
                         w: np.ndarray) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """The three vorticity components ``(wx, wy, wz)`` from the discrete curl."""
    return ops.curl_cell(u, v, w)


def vorticity_budget(ops: MatrixOperators, u: np.ndarray, v: np.ndarray,
                     w: np.ndarray, nu: float = 0.0) -> Dict[str, np.ndarray]:
    """Full omega-z tendency budget (all terms [s^-2], 3-D arrays).

    d(omega_z)/dt = advection + stretching + tilting + diffusion with
    advection    = -u dx(wz) - v dy(wz) - w dz(wz),
    stretching   = wz * dz(w),
    tilting      = wx * dx(w) + wy * dy(w),
    diffusion    = nu * lap^2(wz)   (only if nu > 0).
    """
    wx, wy, wz = vorticity_components(ops, u, v, w)
    gx_w, gy_w, gz_w = ops.gradient_cell(w)
    gx_wz, gy_wz, gz_wz = ops.gradient_cell(wz)
    adv = -(u * gx_wz + v * gy_wz + w * gz_wz)
    stretch = wz * gz_w
    tilt = wx * gx_w + wy * gy_w
    diff = nu * ops.apply_laplacian(wz) if nu > 0 else np.zeros_like(wz)
    return {
        "advection": adv,
        "stretching": stretch,
        "tilting": tilt,
        "diffusion": diff,
        "total": adv + stretch + tilt + diff,
        "wz": wz,
    }


# ------------------------------------------------------------------ pressure
def pressure_perturbation(pressure_pa: np.ndarray,
                          pressure_background_pa: np.ndarray) -> Tuple[np.ndarray, Dict[str, Any]]:
    """Model pressure minus the committed hydrostatic background at the same height.

    ``p' = p_model - p_bg(z)``: the solver already carries ``p``, and the
    background is the committed sounding pressure interpolated onto the model
    heights, so the deficit is a direct field difference (Pa).  Tornado cores
    are pressure minima.
    """
    p_prime = np.asarray(pressure_pa, dtype=float) - np.asarray(pressure_background_pa, dtype=float)
    meta = {
        "p_prime_min_pa": float(np.min(p_prime)),
        "p_prime_max_pa": float(np.max(p_prime)),
        "p_prime_rms_pa": float(np.sqrt(np.mean(p_prime * p_prime))),
        "argmin_ijk": [int(i) for i in np.unravel_index(np.argmin(p_prime), p_prime.shape)],
    }
    return p_prime, meta


# ----------------------------------------------------------------- helicity
def helicity_density(ops: MatrixOperators, u: np.ndarray, v: np.ndarray,
                     w: np.ndarray, storm_u: float = 0.0,
                     storm_v: float = 0.0) -> Dict[str, np.ndarray]:
    """Helicity density ``V . omega``  s^-2] (full and storm-relative)."""
    wx, wy, wz = vorticity_components(ops, u, v, w)
    return {
        "helicity": u * wx + v * wy + w * wz,
        "relative_helicity": ((u - storm_u) * wx + (v - storm_v) * wy + w * wz),
    }


def storm_relative_helicity(z_m: np.ndarray, u_ms: np.ndarray, v_ms: np.ndarray,
                            storm_u_ms: float, storm_v_ms: float,
                            z_top_m: float = SRH_DEPTH_M,
                            dz_m: float = 25.0) -> Dict[str, float]:
    """SRH ^2 s^-2] over 0..z_top from an observed wind profile.

    ``SRH = int_0^h [(u - cu)(-dv/dz) + (v - cv)(du/dz)] dz`` with the profile
    linearly interpolated onto a uniform grid (the observed sounding levels
    are irregular).  Storm motion is the committed moving-frame velocity.
    """
    z = np.arange(0.0, float(z_top_m) + 0.5 * dz_m, dz_m)
    z = z[z <= min(float(z_top_m), float(z_m[-1]))]
    if len(z) < 3:
        raise ValueError("sounding too shallow for the requested SRH depth")
    u = np.interp(z, z_m, u_ms)
    v = np.interp(z, z_m, v_ms)
    dudz = np.gradient(u, dz_m, edge_order=2)
    dvdz = np.gradient(v, dz_m, edge_order=2)
    integrand = -(u - storm_u_ms) * dvdz + (v - storm_v_ms) * dudz
    srh = float(_trapz(integrand, z))
    return {
        "srh_m2_s2": srh,
        "z_top_m": float(z[-1]),
        "storm_u_ms": float(storm_u_ms),
        "storm_v_ms": float(storm_v_ms),
    }


# ---------------------------------------------------------- streamfunction
def horizontal_circulation(ops: MatrixOperators, vorticity_z: np.ndarray) -> Dict[str, np.ndarray]:
    """Per-level nondivergent horizontal circulation from omega-z."""
    psi, u_rec, v_rec = ops.horizontal_streamfunction(vorticity_z)
    return {"psi": psi, "u_rec": u_rec, "v_rec": v_rec}


# ------------------------------------------------------- convective indices
def load_reported_convective_indices(csv_path: str | Path,
                                     utc: Optional[str] = None) -> Dict[str, Any]:
    """Read the committed reported sounding indices (no recomputation).

    The curated ``moore_sounding_indices.csv`` carries the Wyoming-reported
    MUCAPE, MUCIN, LCL height and precipitable water.  They are observations,
    not a parcel model, so they are reported verbatim with their UTC.
    """
    path = Path(csv_path)
    if not path.is_file():
        raise FileNotFoundError(f"sounding indices CSV not found: {path}")
    with path.open("r", encoding="utf-8", newline="") as fh:
        rows = list(csv.DictReader(fh))
    row = None
    for candidate in rows:
        if utc is None or candidate.get("observation_utc") == utc:
            row = candidate
            break
    if row is None:
        raise ValueError(f"no sounding index row matched utc={utc!r} in {path}")

    def _number(key: str) -> Optional[float]:
        value = row.get(key, "")
        try:
            out = float(value)
        except (TypeError, ValueError):
            return None
        return out if math.isfinite(out) else None

    return {
        "observation_utc": row.get("observation_utc"),
        "station_id": row.get("station_id"),
        "most_unstable_cape_j_kg": _number("most_unstable_cape_j_kg"),
        "most_unstable_cin_j_kg": _number("most_unstable_cin_j_kg"),
        "lcl_height_m": _number("lcl_height_m"),
        "precipitable_water_mm": _number("precipitable_water_mm"),
        "bulk_wind_difference_0_6km_agl_m_s": _number("bulk_wind_difference_0_6km_agl_m_s"),
        "source": "empirical/data/curated/moore_sounding_indices.csv",
    }


def theta_e_lapse_rate(height_m: np.ndarray, theta_e_k: np.ndarray) -> Dict[str, Any]:
    """Convective-stability diagnostic from the committed theta-e column.

    ``d(theta_e)/dz`` is evaluated with the same second-order ``np.gradient``
    stencil the repository uses for its other profile diagnostics; a negative
    minimum marks a potentially unstable layer (theta-e decreasing with
    height).  This is a data diagnostic, not a parcel-ascent CAPE.
    """
    z = np.asarray(height_m, dtype=float)
    te = np.asarray(theta_e_k, dtype=float)
    if len(z) < 3:
        raise ValueError("theta-e lapse rate needs at least three levels")
    dte = np.gradient(te, z, edge_order=2)
    imin = int(np.argmin(dte))
    return {
        "theta_e_lapse_min_k_km": float(dte[imin] * 1000.0),
        "theta_e_lapse_min_height_m": float(z[imin]),
        "theta_e_lapse_surface_k_km": float(dte[0] * 1000.0),
        "unstable_layer_present": bool(np.any(dte < 0.0)),
    }


# ------------------------------------------------------------ column water
def column_water(rho: np.ndarray, r_v: np.ndarray, dz_m: float) -> Dict[str, float]:
    """Column vapour water [kg m^-2] (no unit-conversion constant needed)."""
    return {"column_water_vapour_kg_m2": float(np.mean(np.sum(rho * r_v, axis=2) * dz_m))}

# ------------------------------------------------------------------- suite
def run_full_suite(fields: Dict[str, np.ndarray], config: Dict[str, Any],
                   sounding: Optional[Dict[str, Any]] = None,
                   moisture_profile: Optional[Dict[str, Any]] = None,
                   wind: Optional[Dict[str, Any]] = None,
                   frame_ms: Optional[Tuple[float, float]] = None,
                   reported_indices: Optional[Dict[str, Any]] = None,
                   nu_vorticity: float = 0.0) -> Dict[str, Any]:
    """Compute the complete derived-function set for a Moore-2013 state snapshot.

    ``fields`` carries ``u``, ``v``, ``w``, ``rho``, ``pressure`` and (when
    the moist branch ran) ``mixing_ratio_vapour_kg_kg``; ``config`` is the
    solver config of that snapshot.  ``sounding`` is the observed p/T profile
    (committed CSV), ``moisture_profile`` the observed vapour/RH profile,
    ``wind`` the observed wind profile, ``frame_ms`` the ``(east, north)``
    storm motion /s] from the committed track timing, and
    ``reported_indices`` the committed sounding-index row.
    """
    ops = MatrixOperators(config)
    u, v, w = fields["u"], fields["v"], fields["w"]
    rho = fields["rho"]
    storm_u, storm_v = (frame_ms or (0.0, 0.0))

    wx, wy, wz = vorticity_components(ops, u, v, w)
    budget = vorticity_budget(ops, u, v, w, nu=nu_vorticity)
    p_bg = np.interp(fields["z"], sounding["height_agl_m"], sounding["pressure_pa"]) \
        if sounding is not None else np.zeros_like(fields["z"])
    p_prime, p_meta = pressure_perturbation(fields["pressure"], p_bg[None, None, :])
    hel = helicity_density(ops, u, v, w, storm_u, storm_v)
    circ = horizontal_circulation(ops, wz)
    r_v = fields.get("mixing_ratio_vapour_kg_kg", np.zeros_like(rho))
    cw = column_water(rho, r_v, ops.dz)

    scalars: Dict[str, Any] = {
        "grid": {"nx": ops.nx, "ny": ops.ny, "nz": ops.nz,
                 "dx_m": ops.dx, "dy_m": ops.dy, "dz_m": ops.dz},
        "storm_motion_east_ms": float(storm_u),
        "storm_motion_north_ms": float(storm_v),
        "wz_max_s1": float(np.max(wz)),
        "wz_min_s1": float(np.min(wz)),
        "wz_rms_s1": float(np.sqrt(np.mean(wz * wz))),
        "stretching_mean_s2": float(np.mean(budget["stretching"])),
        "stretching_max_s2": float(np.max(budget["stretching"])),
        "tilting_mean_s2": float(np.mean(budget["tilting"])),
        "tilting_absmax_s2": float(np.max(np.abs(budget["tilting"]))),
        "budget_residual_rms_s2": float(np.sqrt(np.mean(
            (budget["total"] - budget["advection"] - budget["stretching"]
             - budget["tilting"] - budget["diffusion"]) ** 2))),
        "pressure_perturbation": p_meta,
        "helicity_mean_m2_s2": float(np.mean(hel["helicity"])),
        "relative_helicity_min_m2_s2": float(np.min(hel["relative_helicity"])),
        "circulation_reconstruction_div_rms_s1": float(np.sqrt(np.mean(
            ops.divergence_cell(circ["u_rec"], circ["v_rec"],
                                np.zeros_like(circ["u_rec"])) ** 2))),
        **cw,
    }
    if wind is not None and frame_ms is not None:
        scalars["storm_relative_helicity_0_3km"] = storm_relative_helicity(
            wind["height_agl_m"], wind["u_ms"], wind["v_ms"], storm_u, storm_v)
    if reported_indices is not None:
        scalars["reported_convective_indices"] = reported_indices
    if moisture_profile is not None:
        scalars["theta_e_lapse"] = theta_e_lapse_rate(
            moisture_profile["height_agl_m"], moisture_profile["theta_e_k"])
    out_fields = {
        "wz": wz, "wx": wx, "wy": wy,
        "vorticity_budget_advection": budget["advection"],
        "vorticity_budget_stretching": budget["stretching"],
        "vorticity_budget_tilting": budget["tilting"],
        "pressure_perturbation_pa": p_prime,
        "helicity_m2_s2": hel["helicity"],
        "relative_helicity_m2_s2": hel["relative_helicity"],
        "streamfunction_psi": circ["psi"],
        "circulation_u_rec": circ["u_rec"],
        "circulation_v_rec": circ["v_rec"],
    }
    return {"scalars": scalars, "fields": out_fields}
