#!/usr/bin/env python3
"""Block 4 — screws along the trunk and parabolic debris trajectories.

Physical picture
----------------
* The screws along the trunk are the helical lifting corridors traced by
  soil particles and debris picked up near the ground.  Their geometry is the
  repository 3-start helix (``screwLayout``) at mid-radius
  ``r_m = R_c (1 + pi_L/2)``; the b-correction shifts the pitch as in block 3.
* A particle of diameter ``d`` and density ``rho_p`` moves under quadratic
  drag, gravity and the funnel flow (Rankine swirl + incompressible meridional
  inflow/updraft from block 1).  The particle is launched at the top of the
  surface pickup layer with the local wind velocity; the surface pickup itself
  is a sub-grid process and is not resolved here.
* The trajectory wraps around the bent trunk (needle wall from block 2),
  stays outside the wall and rises in the annulus.  A local quadratic fit of
  ``z`` against horizontal path length quantifies the parabolic arc.

Run: ``python3 research/tornado_assembly/research/screws_debris.py``
"""
from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import (  # noqa: E402
    B_CONST,
    DATA_DIR,
    G,
    GOLDEN_COLLAR_STEP,
    H_TRUNK,
    N_STATIONS,
    N_THETA,
    PI_L,
    R_CORE,
    R_FUNNEL,
    RHO_REF,
    U_IN_DESIGN,
    V_MAX,
    ensure_dirs,
    meridional_velocity,
    v_theta,
    write_csv,
    write_json,
)
from needle_bends import bend_model  # noqa: E402

STARTS = 3
RM_RATIO = 1.0 + PI_L / 2.0
SIN_BETA_0 = STARTS / N_THETA
PICKUP_HEIGHT_M = 50.0  # top of the surface pickup layer (declared closure)
GUST_VERTICAL_MS = 0.0  # particles enter with the local wind velocity
LAUNCH_RADIUS_M = 1.50 * R_CORE
WALL_MARGIN_M = 0.05

PARTICLES = (
    ("dust", 2.0e-4, 2000.0, 0.6),
    ("sand", 5.0e-4, 2650.0, 0.5),
    ("soil_clod", 2.0e-3, 2200.0, 0.5),
    ("leaf_debris", 1.0e-2, 500.0, 0.8),
)


def screw_geometry(sin_b: float) -> dict:
    sin_b = max(1e-12, min(1.0, float(sin_b)))
    cos_b = math.sqrt(max(0.0, 1.0 - sin_b * sin_b))
    beta = math.asin(sin_b)
    n_turns = (cos_b / sin_b) / (2.0 * RM_RATIO)
    pitch = H_TRUNK / n_turns if n_turns > 0 else None
    st_in = 2.0 * math.pi / STARTS
    return {
        "sin_beta": sin_b,
        "beta_deg": math.degrees(beta),
        "n_turns": n_turns,
        "pitch_m": pitch,
        "mid_radius_m": R_CORE * RM_RATIO,
        "start_angle_deg": math.degrees(st_in),
        "chi": sin_b * cos_b,
        "steel_length_total_m": STARTS * H_TRUNK / sin_b,
    }


def wind_cartesian(x: float, y: float, z: float) -> np.ndarray:
    r = math.hypot(x, y)
    if r < 1e-12:
        theta = 0.0
    else:
        theta = math.atan2(y, x)
    ur, uz = meridional_velocity(r, z, u_in_ground=U_IN_DESIGN)
    ur = float(ur)
    uz = float(uz)
    ut = float(v_theta(r, V_MAX, R_CORE))
    c, s = math.cos(theta), math.sin(theta)
    return np.array([ur * c - ut * s, ur * s + ut * c, uz], dtype=float)


def integrate_particle(diameter: float, density: float, c_d: float,
                       r0: float = LAUNCH_RADIUS_M, z0: float = PICKUP_HEIGHT_M,
                       dt: float = 0.02, t_max: float = 120.0,
                       x0_override: float | None = None,
                       bend_amplitudes: tuple[float, float] = (0.0, 0.0)) -> dict:
    """RK2 midpoint integration of one debris particle in the funnel wind."""
    if x0_override is None:
        x = r0
        y = 0.0
    else:
        x = x0_override
        y = 0.0
    z = z0
    wind0 = wind_cartesian(x, y, z)
    v = np.array([wind0[0], wind0[1], wind0[2] + GUST_VERTICAL_MS], dtype=float)
    drag_k = 0.75 * RHO_REF * c_d / (density * diameter)

    def accel(pos: np.ndarray, vel: np.ndarray) -> np.ndarray:
        u = wind_cartesian(float(pos[0]), float(pos[1]), float(pos[2]))
        rel = u - vel
        speed = float(np.linalg.norm(rel))
        drag = drag_k * speed * rel
        return drag + np.array([0.0, 0.0, -G])

    def deriv(pos: np.ndarray, vel: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        return vel, accel(pos, vel)

    pos = np.array([x, y, z], dtype=float)
    time = 0.0
    rows = []
    next_record = 0.0
    wall_min_clearance = float("inf")
    a2, a4 = bend_amplitudes
    dz_station = H_TRUNK / N_STATIONS
    step_twist = 2.0 * math.pi * GOLDEN_COLLAR_STEP / 1200.0

    def wall_radius(theta: float, za: float) -> float:
        tw = step_twist * (za / dz_station - 0.5)
        return R_CORE + a2 * math.cos(2.0 * (theta - tw)) + a4 * math.cos(4.0 * (theta - tw))

    def record() -> None:
        nonlocal next_record, wall_min_clearance
        r = math.hypot(pos[0], pos[1])
        theta = math.atan2(pos[1], pos[0])
        if 0.0 <= pos[2] <= H_TRUNK:
            clearance = r - wall_radius(theta, float(pos[2]))
            wall_min_clearance = min(wall_min_clearance, clearance)
        rows.append({
            "t_s": time,
            "x_m": float(pos[0]),
            "y_m": float(pos[1]),
            "z_m": float(pos[2]),
            "r_m": r,
            "theta_rad": theta,
            "speed_ms": float(np.linalg.norm(v)),
            "wall_clearance_m": r - wall_radius(theta, float(pos[2])),
        })
        next_record += 0.2

    record()
    while time < t_max:
        if pos[2] > H_TRUNK * 1.20 or math.hypot(pos[0], pos[1]) > 3.0 * R_FUNNEL or pos[2] < -2.0:
            break
        dpos1, dv1 = deriv(pos, v)
        pos_mid = pos + 0.5 * dt * dpos1
        v_mid = v + 0.5 * dt * dv1
        dpos2, dv2 = deriv(pos_mid, v_mid)
        pos = pos + dt * dpos2
        v = v + dt * dv2
        # impermeable bent trunk wall: particles slide around needles, never enter
        if 0.0 <= pos[2] <= H_TRUNK:
            rr_now = math.hypot(pos[0], pos[1])
            if rr_now > 1e-12:
                th_now = math.atan2(pos[1], pos[0])
                rw = wall_radius(th_now, float(pos[2])) + WALL_MARGIN_M
                if rr_now < rw:
                    scale = rw / rr_now
                    pos[0] *= scale
                    pos[1] *= scale
                    er_x, er_y = pos[0] / rw, pos[1] / rw
                    v_r = v[0] * er_x + v[1] * er_y
                    if v_r < 0.0:
                        v[0] -= v_r * er_x
                        v[1] -= v_r * er_y
        time += dt
        if time >= next_record:
            record()

    data = np.array([[row["x_m"], row["y_m"], row["z_m"]] for row in rows], dtype=float)
    # Horizontal path length and quadratic fit z(s) = a s^2 + b s + c
    ds = np.sqrt(np.sum(np.diff(data[:, :2], axis=0) ** 2, axis=1))
    s = np.concatenate([[0.0], np.cumsum(ds)])
    z = data[:, 2]
    if len(s) >= 4 and np.ptp(s) > 1e-9:
        coeffs = np.polyfit(s, z, 2)
        fit = np.polyval(coeffs, s)
        ss_res = float(np.sum((z - fit) ** 2))
        ss_tot = float(np.sum((z - z.mean()) ** 2))
        r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else 0.0
    else:
        coeffs = [0.0, 0.0, 0.0]
        r2 = 0.0
    r_vals = np.hypot(data[:, 0], data[:, 1])
    theta_vals = np.unwrap(np.arctan2(data[:, 1], data[:, 0]))
    turns = float(abs(theta_vals[-1] - theta_vals[0]) / (2.0 * math.pi))
    return {
        "rows": rows,
        "radius_initial_m": float(math.hypot(x, y)),
        "height_initial_m": z0,
        "height_final_m": float(pos[2]),
        "height_max_m": float(np.max(data[:, 2])),
        "radius_min_m": float(np.min(r_vals)),
        "radius_max_m": float(np.max(r_vals)),
        "turns_around_trunk": turns,
        "duration_s": float(time),
        "outermost_speed_ms": float(np.max([row["speed_ms"] for row in rows])),
        "wall_min_clearance_m": float(wall_min_clearance) if math.isfinite(wall_min_clearance) else None,
        "parabola_fit": {
            "model": "z(s) = a s^2 + b s + c, s = horizontal path length",
            "a_1_m": float(coeffs[0]),
            "b": float(coeffs[1]),
            "c_m": float(coeffs[2]),
            "r_squared": float(r2),
        },
        "still_in_funnel_at_end": bool(pos[2] <= H_TRUNK * 1.20 and math.hypot(pos[0], pos[1]) <= 3.0 * R_FUNNEL),
    }


def build_report() -> dict:
    ensure_dirs()
    baseline = screw_geometry(SIN_BETA_0)
    add = screw_geometry(SIN_BETA_0 - B_CONST)
    mult = screw_geometry(SIN_BETA_0 * (1.0 - B_CONST))
    # use the additive b-corrected screw as the physical lifting corridor
    screw_use = add
    needle_report = bend_model()
    bend_amplitudes = (
        needle_report["epicyclic_response"]["amplitudes"]["2"]["bend_amplitude_m"],
        needle_report["epicyclic_response"]["amplitudes"]["4"]["bend_amplitude_m"],
    )

    summaries = []
    all_rows = []
    for name, d, rho_p, c_d in PARTICLES:
        result = integrate_particle(d, rho_p, c_d, bend_amplitudes=bend_amplitudes)
        rows = result.pop("rows")
        summary = {
            "class": name,
            "diameter_m": d,
            "density_kg_m3": rho_p,
            "drag_coefficient": c_d,
            **result,
            "lifted": bool(result["height_final_m"] > PICKUP_HEIGHT_M + 1.0),
        }
        summaries.append(summary)
        for row in rows:
            all_rows.append({"class": name, **row})

    # radius sweep for the light sand class: the funnel draws particles from outside R_funnel
    capture_sweep = []
    for ratio in (1.25, 1.35, 1.50, 1.62, 1.8):
        res = integrate_particle(5.0e-4, 2650.0, 0.5, r0=ratio * R_CORE, z0=PICKUP_HEIGHT_M,
                                 bend_amplitudes=bend_amplitudes)
        res.pop("rows")
        capture_sweep.append({
            "r0_over_R_core": ratio,
            "r0_m": ratio * R_CORE,
            "r0_over_R_funnel": ratio * R_CORE / R_FUNNEL,
            "radius_min_m": res["radius_min_m"],
            "height_max_m": res["height_max_m"],
            "lifted": bool(res["height_final_m"] > PICKUP_HEIGHT_M + 1.0),
            "inward_pull_m": ratio * R_CORE - res["radius_min_m"],
        })

    # outer capture: start outside the funnel mouth in the lifting layer
    far = integrate_particle(2.0e-4, 2000.0, 0.6, x0_override=1.15 * R_FUNNEL,
                             z0=PICKUP_HEIGHT_M, r0=1.15 * R_FUNNEL,
                             bend_amplitudes=bend_amplitudes)
    far_rows = far.pop("rows")
    far_summary = {
        "start_x_over_R_funnel": 1.15,
        "start_height_m": PICKUP_HEIGHT_M,
        "radius_initial_m": far["radius_initial_m"],
        "radius_min_m": far["radius_min_m"],
        "inward_displacement_m": far["radius_initial_m"] - far["radius_min_m"],
        "height_max_m": far["height_max_m"],
        "height_final_m": far["height_final_m"],
        "captured_inside_funnel": bool(far["radius_min_m"] < R_FUNNEL),
    }

    write_csv(DATA_DIR / "particle_trajectories.csv", all_rows)
    write_csv(DATA_DIR / "particle_capture_sweep.csv", capture_sweep)

    report = {
        "block": "screws_debris",
        "title": "Screws along the trunk: helical lifting corridors of soil and debris",
        "status": "reduced-order Lagrangian particles in an analytic funnel wind; declared pickup layer",
        "screw_geometry": {
            "baseline": baseline,
            "additive_minus_b": add,
            "multiplicative_1_minus_b": mult,
            "active_lifting_screw": "additive_minus_b",
            "active_pitch_m": screw_use["pitch_m"],
            "n_starts": STARTS,
            "r_mid_over_core": RM_RATIO,
            "helix_equation": "x = r_m cos(theta), y = r_m sin(theta), z = P * theta / (2 pi) * (1/STARTS)? "
                              "three starts: theta_s = theta + 2 pi s / 3",
        },
        "particle_setup": {
            "wind": "Rankine tangential + incompressible meridional inflow/updraft (block 1)",
            "drag": "quadratic sphere drag, a_d = (3/4) (rho_air/rho_p) (C_d/d) |u-v| (u-v)",
            "gravity_ms2": G,
            "pickup_height_m": PICKUP_HEIGHT_M,
            "launch_radius_m": LAUNCH_RADIUS_M,
            "initial_velocity": "local wind velocity at launch; surface pickup not resolved",
            "wall": "golden-step needle wall from block 2; clearance = r - R_wall(theta,z)",
        },
        "trajectory_summaries": summaries,
        "radius_capture_sweep_sand": capture_sweep,
        "outer_capture_dust": far_summary,
        "model_notes": [
            "Particles are launched at z = 50 m (top of the surface pickup layer); surface saltation is not resolved.",
            "The bent trunk wall is an impermeable boundary; clearance = r - R_wall(theta,z) stays non-negative.",
            "Parabolic fit quantifies the local z(s) arc; the full 3-D path is a rising helix around the trunk.",
        ],
    }
    write_json(DATA_DIR / "screws_debris.json", report)
    for s in summaries:
        print(f"screws_debris: {s['class']:11s} lifted={s['lifted']} z_max={s['height_max_m']:.1f} m "
              f"turns={s['turns_around_trunk']:.2f} clearance={s['wall_min_clearance_m']} "
              f"parabola_R2={s['parabola_fit']['r_squared']:.3f}")
    print(f"screws_debris: outer dust captured={far_summary['captured_inside_funnel']}, "
          f"inward={far_summary['inward_displacement_m']:.1f} m")
    return report


if __name__ == "__main__":
    build_report()
