#!/usr/bin/env python3
"""Block 2 — needles as pressure-driven bends / eddies on the trunk.

Physical picture
----------------
* The funnel has a lower pressure than the outer atmosphere.  Across the
  annular gap ``R_c < r < R_phi`` the pressure rise is
  ``delta p_annulus = p(R_phi) - p(R_c) > 0``; this load is transmitted to the
  trunk wall.
* The four-vortex phi-attractor adds azimuthal pressure harmonics
  (m = 2 quadrupole and m = 4 four-lobe) on the wall.
* A displaced trunk wall in the solid-body core feels the epicyclic restoring
  acceleration ``-kappa^2 xi`` with ``kappa = 2 Omega_c = 2 V_max / R_c``.
  Balancing the radial pressure-gradient forcing gives the bend amplitude:
  ``xi_m = m * delta p_m * R_c / (4 rho V_max^2)``.
* The resulting bends are the "needles": localized eddies on the trunk.
  They are placed on the repository's golden-step collar (30 stations,
  n_theta = 4, step 458/1200).  A bent vortex filament induces a local swirl
  ``u_eddy ~ (Gamma / 4 pi) * curvature * ln(1/pi_a)``.

Run: ``python3 research/tornado_assembly/research/needle_bends.py``
"""
from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import (  # noqa: E402
    DATA_DIR,
    GOLDEN_COLLAR_STEP,
    H_TRUNK,
    N_STATIONS,
    N_THETA,
    PHI,
    PI_A,
    R_CORE,
    R_FUNNEL,
    RHO_REF,
    V_MAX,
    circulation,
    ensure_dirs,
    needle_station_angles,
    pressure_deficit,
    v_theta,
    write_json,
)


def four_vortex_pressure_harmonics(ring_ratio: float = 1.2,
                                   smoothing_ratio: float = 0.25,
                                   n_samples: int = 4096) -> dict:
    """Fourier content of ``|u|^2`` induced by the four-vortex phi-attractor.

    Four regularised point vortices sit on the cross ``(+-phi R_c, 0)`` and
    ``(0, +-R_c)`` with circulations (13, 13, 21, 21).  The pressure proxy
    ``|u|^2`` is expanded on a ring just outside the core.  The relative
    harmonic amplitudes ``c_m`` are dimensionless and independent of the
    circulation scale.
    """
    r1 = PHI * R_CORE
    r2 = R_CORE
    positions = np.array([[r1, 0.0], [-r1, 0.0], [0.0, r2], [0.0, -r2]], dtype=float)
    gammas = np.array([13.0, 13.0, 21.0, 21.0], dtype=float)
    a = smoothing_ratio * R_CORE
    theta = np.linspace(0.0, 2.0 * math.pi, n_samples, endpoint=False)
    r_ring = ring_ratio * R_CORE
    x = r_ring * np.cos(theta)
    y = r_ring * np.sin(theta)
    u = np.zeros_like(x)
    v = np.zeros_like(y)
    for (px, py), gamma in zip(positions, gammas):
        dx = x - px
        dy = y - py
        denom = dx * dx + dy * dy + a * a
        u += gamma / (2.0 * math.pi) * (-dy) / denom
        v += gamma / (2.0 * math.pi) * (dx) / denom
    speed2 = u * u + v * v
    mean_speed2 = float(np.mean(speed2))
    harmonics = {}
    for m in range(1, 7):
        coefficient = np.mean(speed2 * np.exp(-1j * m * theta))
        harmonics[str(m)] = float(abs(coefficient) / max(mean_speed2, 1e-30))
    return {
        "ring_radius_m": r_ring,
        "ring_radius_over_R_core": ring_ratio,
        "smoothing_radius_m": a,
        "smoothing_radius_over_R_core": smoothing_ratio,
        "mean_speed2_arb": mean_speed2,
        "relative_harmonics": harmonics,
        "note": "pressure proxy |u|^2 harmonics; used as declared wall-load distribution",
    }


def bend_model() -> dict:
    ensure_dirs()
    harmonics = four_vortex_pressure_harmonics()
    c2 = harmonics["relative_harmonics"]["2"]
    c4 = harmonics["relative_harmonics"]["4"]

    dp_core = float(pressure_deficit(R_CORE))
    dp_funnel = float(pressure_deficit(R_FUNNEL))
    dp_annulus = dp_core - dp_funnel
    p_dyn = 0.5 * RHO_REF * V_MAX ** 2  # 0.5 rho V^2

    # pressure harmonic amplitudes: delta p_m = c_m * p_dyn
    dp_m = {"2": c2 * p_dyn, "4": c4 * p_dyn}

    # epicyclic frequency of the solid-body core: kappa = 2 Omega = 2 V/R_c
    omega_core = V_MAX / R_CORE
    kappa_epicyclic = 2.0 * omega_core
    restore_factor = RHO_REF * kappa_epicyclic ** 2  # rho kappa^2, N/m^4

    amplitudes = {}
    for m_key in ("2", "4"):
        m = int(m_key)
        # radial pressure-gradient forcing ~ m * delta p_m / R_c
        forcing = m * dp_m[m_key] / R_CORE
        xi = forcing / restore_factor
        amplitudes[m_key] = {
            "harmonic_m": m,
            "relative_pressure_harmonic": c2 if m == 2 else c4,
            "delta_p_pa": dp_m[m_key],
            "forcing_accel_m_s2": forcing / RHO_REF,
            "bend_amplitude_m": xi,
            "bend_amplitude_over_R_core": xi / R_CORE,
        }

    # local eddy swirl from the curvature of a bent vortex filament
    gamma_core = circulation(V_MAX, R_CORE)
    log_cutoff = math.log(1.0 / PI_A)
    k_z = math.pi / H_TRUNK  # half-wave along the trunk height
    for key, amp in amplitudes.items():
        m = amp["harmonic_m"]
        k_eff = math.hypot(k_z, m / R_CORE * 0.05)  # azimuthal contribution small
        curvature = amp["bend_amplitude_m"] * k_eff ** 2
        u_eddy = (gamma_core / (4.0 * math.pi)) * curvature * log_cutoff
        amp["bent_curvature_1_m"] = curvature
        amp["eddy_swirl_ms"] = u_eddy
        amp["eddy_turnover_s1"] = u_eddy / R_CORE

    # total bend at a needle: m=2 and m=4 contributions add at the golden-step sites
    total_amp = amplitudes["2"]["bend_amplitude_m"] + amplitudes["4"]["bend_amplitude_m"]

    stations = needle_station_angles(N_THETA, N_STATIONS)
    # wall shape on a grid: R(theta,z) = Rc + xi_2 cos(2(theta - twist)) + xi_4 cos(4(theta - twist))
    n_theta = 360
    n_z = 180
    theta = np.linspace(0.0, 2.0 * math.pi, n_theta, endpoint=False)
    z = np.linspace(0.0, H_TRUNK, n_z)
    th, zz = np.meshgrid(theta, z, indexing="xy")
    twist = (2.0 * math.pi * GOLDEN_COLLAR_STEP / 1200.0) * (zz / (H_TRUNK / N_STATIONS) - 0.5)
    a2 = amplitudes["2"]["bend_amplitude_m"]
    a4 = amplitudes["4"]["bend_amplitude_m"]
    radius_field = R_CORE + a2 * np.cos(2.0 * (th - twist)) + a4 * np.cos(4.0 * (th - twist))
    bend_min = float(np.min(radius_field))
    bend_max = float(np.max(radius_field))

    # per-station needle diagnostics: local radius at each needle azimuth
    station_rows = []
    for s in range(N_STATIONS):
        z_s = (s + 0.5) * (H_TRUNK / N_STATIONS)
        theta_s = stations[s]
        tw = (2.0 * math.pi * GOLDEN_COLLAR_STEP / 1200.0) * (z_s / (H_TRUNK / N_STATIONS) - 0.5)
        radius_needles = R_CORE + a2 * np.cos(2.0 * (theta_s - tw)) + a4 * np.cos(4.0 * (theta_s - tw))
        station_rows.append({
            "station": s,
            "z_m": z_s,
            "azimuths_rad": theta_s,
            "radius_m": radius_needles,
            "radial_bend_m": radius_needles - R_CORE,
            "mean_bend_m": float(np.mean(radius_needles - R_CORE)),
        })

    report = {
        "block": "needle_bends",
        "title": "Needles as pressure-driven trunk bends and local eddies",
        "status": "reduced-order linear response of the rotating core; declared closure",
        "pressure_loading": {
            "pressure_deficit_at_core_edge_pa": dp_core,
            "pressure_deficit_at_funnel_pa": dp_funnel,
            "pressure_rise_across_annulus_pa": dp_annulus,
            "pressure_rise_identity": "delta p_annulus = 0.5 rho V_max^2 / phi (since 1 - 1/phi^2 = 1/phi)",
            "dynamic_pressure_pa": p_dyn,
            "four_vortex_harmonics": harmonics,
        },
        "epicyclic_response": {
            "omega_core_s1": omega_core,
            "kappa_epicyclic_s1": kappa_epicyclic,
            "restoring_rho_kappa2_N_m4": restore_factor,
            "forcing_closure": "radial pressure-gradient forcing ~ m * delta p_m / R_c; xi = forcing / (rho kappa^2)",
            "amplitudes": amplitudes,
            "total_bend_m": total_amp,
            "total_bend_over_R_core": total_amp / R_CORE,
            "wall_radius_min_m": bend_min,
            "wall_radius_max_m": bend_max,
        },
        "needle_geometry": {
            "n_stations": N_STATIONS,
            "n_theta": N_THETA,
            "total_needles": N_STATIONS * N_THETA,
            "golden_collar_step": GOLDEN_COLLAR_STEP,
            "station_step_deg": math.degrees(2.0 * math.pi * GOLDEN_COLLAR_STEP / 1200.0),
            "needle_length_m": (math.pi / 30.0) * R_CORE,
            "needle_radius_m": PI_A * R_CORE,
            "bend_interpretation": "local bends/eddies of the trunk wall, not solid rods",
            "stations": station_rows,
        },
        "model_notes": [
            "The wall response uses the epicyclic restoring frequency of the solid-body core.",
            "The radial pressure-gradient scale m*delta p/R_c is a declared reduced-order closure.",
            "The four-vortex harmonics come from the restored phi-attractor geometry (13,13,21,21).",
        ],
    }
    write_json(DATA_DIR / "needle_bends.json", report)
    print(f"needle_bends: dp_annulus={dp_annulus:.2f} Pa, xi2={a2:.2f} m, xi4={a4:.2f} m")
    print(f"needle_bends: eddy swirl m2={amplitudes['2']['eddy_swirl_ms']:.2f} m/s, "
          f"m4={amplitudes['4']['eddy_swirl_ms']:.2f} m/s")
    return report


if __name__ == "__main__":
    bend_model()
