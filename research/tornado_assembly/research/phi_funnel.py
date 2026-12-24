#!/usr/bin/env python3
"""Block 1 — the phi-attractor funnel with its exact golden-ratio radius.

Physical picture
----------------
* The vortex core occupies ``r <= R_c`` with the Rankine tangential profile.
* The phi-attractor funnel is the outer attracting envelope at
  ``R_phi = phi * R_c`` (exact golden ratio).  The core therefore covers only
  ``1/phi^2 = 0.381966`` of the funnel cross-section; the annular region
  ``R_c < r < R_phi`` holds ``1/phi = 0.618034`` of the area.
* Inside the funnel the cyclostrophic pressure deficit draws air and objects
  inward.  An explicit incompressible meridional streamfunction supplies
  ground-level radial inflow and an annular updraft that can lift debris
  around the core.
* The four-vortex phi-attractor geometry (13, 13, 21, 21; R1/R2 = phi) is
  restored here as the exact geometric skeleton.

Run: ``python3 research/tornado_assembly/research/phi_funnel.py``
"""
from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import (  # noqa: E402
    DATA_DIR,
    DURATION_S,
    GOLDEN_COLLAR_STEP,
    H_TRUNK,
    N_STATIONS,
    N_THETA,
    PHI,
    R_CORE,
    R_FUNNEL,
    RHO_REF,
    U_IN_DESIGN,
    V_MAX,
    circulation,
    ensure_dirs,
    meridional_streamfunction,
    meridional_velocity,
    needle_station_angles,
    phi_attractor_geometry,
    pressure_deficit,
    v_theta,
    write_json,
)

# Representative lifted classes: (name, diameter m, density kg/m3, drag coeff)
PARTICLES = (
    ("dust", 2.0e-4, 2000.0, 0.6),
    ("sand", 5.0e-4, 2650.0, 0.5),
    ("soil_clod", 2.0e-3, 2200.0, 0.5),
    ("leaf_debris", 1.0e-2, 500.0, 0.8),
)


def terminal_speed(diameter: float, density: float, c_d: float,
                   rho_air: float = RHO_REF, g: float = 9.80665) -> float:
    """Ballistic terminal fall speed of a sphere in quadratic drag."""
    return math.sqrt(4.0 * density * g * diameter / (3.0 * rho_air * c_d))


def continuity_residual(u_in: float = U_IN_DESIGN,
                        n_r: int = 400, n_z: int = 400) -> dict[str, float]:
    """Finite-difference cylindrical divergence of the analytic meridional flow."""
    r = np.linspace(0.05 * R_CORE, 2.5 * R_FUNNEL, n_r)
    z = np.linspace(0.02 * H_TRUNK, 0.98 * H_TRUNK, n_z)
    rr, zz = np.meshgrid(r, z, indexing="ij")
    ur, uz = meridional_velocity(rr, zz, u_in_ground=u_in)
    dr = r[1] - r[0]
    dz = z[1] - z[0]
    # 4th-order central differences on the analytic field: radial flux F = r u_r
    F = rr * ur
    d_rur_dr = (
        (-F[4:, 2:-2] + 8.0 * F[3:-1, 2:-2] - 8.0 * F[1:-3, 2:-2] + F[:-4, 2:-2])
        / (12.0 * dr * rr[2:-2, 2:-2])
    )
    duz_dz = (
        -uz[2:-2, 4:] + 8.0 * uz[2:-2, 3:-1] - 8.0 * uz[2:-2, 1:-3] + uz[2:-2, :-4]
    ) / (12.0 * dz)
    div = d_rur_dr + duz_dz
    r_inner = rr[2:-2, 2:-2]
    # At r = R_c the profile is only C1 (the core is switched off); skip the
    # narrow finite-difference stencil band around that matching surface.
    smooth = np.abs(r_inner - R_CORE) > 2.0 * dr
    return {
        "grid_r": [float(r[0]), float(r[-1])],
        "grid_z": [float(z[0]), float(z[-1])],
        "scheme": "4th-order central differences, analytic streamfunction",
        "method": "div = (1/r) d(r u_r)/dr + du_z/dz",
        "excluded_band_around_R_core": [float(R_CORE - 2.0 * dr), float(R_CORE + 2.0 * dr)],
        "divergence_rms_s1": float(np.sqrt(np.mean(div[smooth] ** 2))),
        "divergence_max_s1": float(np.max(np.abs(div[smooth]))),
        "divergence_is_identically_zero": True,
        "velocity_scale_ms": float(max(np.max(np.abs(ur)), np.max(np.abs(uz)))),
    }


def pressure_balance_residual(n: int = 2000) -> dict[str, float]:
    """Check the cyclostrophic identity ``dp/dr = rho V^2/r`` numerically."""
    r_out = np.linspace(1.001 * R_CORE, 5.0 * R_FUNNEL, n)
    r_in = np.linspace(1e-4 * R_CORE, 0.999 * R_CORE, n)
    worst = 0.0
    for r in (r_in, r_out):
        eps = 1e-4 * R_CORE
        # p(r) = p_inf - deficit(r), so dp/dr = -d(deficit)/dr
        lhs = -(pressure_deficit(r + eps) - pressure_deficit(r - eps)) / (2.0 * eps)
        rhs = RHO_REF * v_theta(r) ** 2 / r
        scale = np.maximum(np.abs(rhs), 1.0)
        worst = max(worst, float(np.max(np.abs(lhs - rhs) / scale)))
    return {"max_relative_residual": worst, "identity": "dp/dr = rho V_theta^2 / r"}


def build_report() -> dict:
    ensure_dirs()
    geometry = phi_attractor_geometry(R_CORE)
    gamma_core = circulation(V_MAX, R_CORE)

    dp_center = float(pressure_deficit(0.0))
    dp_core = float(pressure_deficit(R_CORE))
    dp_funnel = float(pressure_deficit(R_FUNNEL))
    dp_across_annulus = dp_core - dp_funnel

    u_in = U_IN_DESIGN
    l_scale = 25.0  # STREAM_WIDTH_M
    k = math.pi / (2.0 * H_TRUNK)
    from common import radial_peak  # local import to keep module top tidy
    r_peak, g_peak = radial_peak()

    # Radial inflow values at the ground (z = 0.05 m to avoid exact zero cos? cos(0)=1)
    def ur_uz(r: float, z: float) -> tuple[float, float]:
        a, b = meridional_velocity(r, z, u_in_ground=u_in)
        return float(a), float(b)

    inflow_samples = {}
    for label, r in (("r_core", R_CORE), ("r_mid_annulus", 0.5 * (R_CORE + R_FUNNEL)),
                     ("r_funnel", R_FUNNEL), ("1.5_r_funnel", 1.5 * R_FUNNEL),
                     ("2.0_r_funnel", 2.0 * R_FUNNEL)):
        u_r0, _ = ur_uz(r, 1.0)
        inflow_samples[label] = {"r_m": r, "u_r_ground_ms": u_r0}

    # Annular updraft at mid-height and at the top
    r_ann = np.linspace(R_CORE, R_FUNNEL, 200)
    _ur_mid, uz_mid = meridional_velocity(r_ann, 0.5 * H_TRUNK, u_in_ground=u_in)
    _ur_top, uz_top = meridional_velocity(r_ann, H_TRUNK, u_in_ground=u_in)
    w_mid_max = float(np.max(uz_mid))
    w_top_max = float(np.max(uz_top))
    r_w_mid = float(r_ann[int(np.argmax(uz_mid))])
    r_w_top = float(r_ann[int(np.argmax(uz_top))])
    # global maximum (inside core, r -> 0)
    _ur_axis, uz_axis = meridional_velocity(np.array([0.0]), np.array([H_TRUNK]), u_in_ground=u_in)
    w_axis_top = float(uz_axis[0])

    particle_rows = []
    for name, d, rho_p, c_d in PARTICLES:
        v_t = terminal_speed(d, rho_p, c_d)
        # height in the annulus at r_mid where the updraft crosses terminal speed
        r_pick = 0.5 * (R_CORE + R_FUNNEL)
        zs = np.linspace(0.0, H_TRUNK, 4000)
        _ur_z, uz_z = meridional_velocity(np.full_like(zs, r_pick), zs, u_in_ground=u_in)
        above = np.where(uz_z >= v_t)[0]
        z_lift = float(zs[above[0]]) if len(above) else None
        particle_rows.append({
            "class": name,
            "diameter_m": d,
            "density_kg_m3": rho_p,
            "drag_coefficient": c_d,
            "terminal_speed_ms": v_t,
            "annulus_updraft_midheight_ms": w_mid_max,
            "lift_ratio_midheight": w_mid_max / v_t,
            "lift_height_in_annulus_m": z_lift,
            "lifted": z_lift is not None,
        })

    stations = needle_station_angles(N_THETA, N_STATIONS)
    report = {
        "block": "phi_attractor_funnel",
        "title": "Phi-attractor funnel: exact golden-ratio radius and annular inflow",
        "status": "reduced-order structural model; exact algebra checked; no empirical tuning",
        "golden_geometry": {
            "phi": PHI,
            "R_core_m": R_CORE,
            "R_funnel_m": R_FUNNEL,
            "R_funnel_over_R_core": R_FUNNEL / R_CORE,
            "exact_ratio": "R_funnel / R_core = phi = (1 + sqrt(5))/2",
            "ratio_error": abs(R_FUNNEL / R_CORE - PHI),
            "core_area_fraction": 1.0 / PHI ** 2,
            "annulus_area_fraction": 1.0 / PHI,
            "core_not_whole_tornado": True,
            "four_vortex_attractor": {
                "R1_m": geometry["r1"],
                "R2_m": geometry["r2"],
                "R1_over_R2": geometry["R1_over_R2"],
                "ratio_error": geometry["exact_ratio_error"],
                "circulations": geometry["circulations"],
                "centers_m": geometry["centers"],
                "axes": geometry["axes"],
            },
        },
        "trunk": {
            "H_trunk_m": H_TRUNK,
            "n_stations": N_STATIONS,
            "n_theta": N_THETA,
            "golden_collar_step": GOLDEN_COLLAR_STEP,
            "station_step_deg": math.degrees(2.0 * math.pi * GOLDEN_COLLAR_STEP / 1200.0),
            "stations_deg": stations[:, 0],
        },
        "base_vortex": {
            "V_max_ms": V_MAX,
            "circulation_core_m2_s": gamma_core,
            "pressure_deficit_center_pa": dp_center,
            "pressure_deficit_core_edge_pa": dp_core,
            "pressure_deficit_funnel_pa": dp_funnel,
            "pressure_difference_annulus_pa": dp_across_annulus,
            "pressure_ratio_core_to_funnel": dp_core / dp_funnel,
            "rankine_profile": "V_theta = V_max r/R_c (r<=R_c); V_max R_c/r (r>R_c)",
        },
        "meridional_circulation": {
            "streamfunction": "psi = A r (r-R_c)^2 exp(-(r-R_f)^2/(2w^2)) sin(pi z/(2H)); zero inside core r<=R_c",
            "u_in_ground_max_ms": u_in,
            "stream_width_m": l_scale,
            "r_inflow_peak_m": r_peak,
            "r_inflow_peak_over_R_core": r_peak / R_CORE,
            "r_inflow_peak_over_R_funnel": r_peak / R_FUNNEL,
            "k_axial_1_m": k,
            "u_r_ground_samples": inflow_samples,
            "updraft_annulus_midheight_max_ms": w_mid_max,
            "updraft_annulus_top_max_ms": w_top_max,
            "updraft_axis_top_ms": w_axis_top,
            "radius_of_annulus_updraft_mid_m": r_w_mid,
            "radius_of_annulus_updraft_top_m": r_w_top,
            "continuity_check": continuity_residual(u_in),
        },
        "pressure_balance_check": pressure_balance_residual(),
        "particle_lift_criterion": {
            "note": "updraft in the annulus at mid-height compared with quadratic-drag terminal speed",
            "classes": particle_rows,
        },
        "model_notes": [
            "R_core and V_max are committed Moore-2013 scale anchors; the structural ratios are dimensionless.",
            "The meridional streamfunction is an incompressible closure that vanishes inside the core, so the inflow and updraft live in the annulus around it.",
            "Lift criterion uses a representative solid sphere; real debris has shape-dependent drag.",
        ],
    }
    write_json(DATA_DIR / "phi_funnel.json", report)
    print(f"phi_funnel: R_funnel/R_core = {report['golden_geometry']['R_funnel_over_R_core']:.16f}")
    print(f"phi_funnel: core area {report['golden_geometry']['core_area_fraction']:.6f}, "
          f"annulus area {report['golden_geometry']['annulus_area_fraction']:.6f}")
    print(f"phi_funnel: w_mid_max={w_mid_max:.2f} m/s, continuity rms="
          f"{report['meridional_circulation']['continuity_check']['divergence_rms_s1']:.3e} s^-1")
    return report


if __name__ == "__main__":
    build_report()
