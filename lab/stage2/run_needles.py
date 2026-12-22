"""Stage-9 driver: the needle antenna lattice on the coupled Moore case.

Two modes.

**Single grid** (legacy v1 protocol, aperture added)::

    python unified/run_stage9_needles.py --grid 24 --steps 24

**Aperture ladder** (brick 2)::

    python unified/run_stage9_needles.py --ladder 48,96 [--horizon 1.2056...]

Each ladder run uses the committed R2 coupled configuration (observed
sounding, moisture, storm-relative wind, radar-bounded seed), steps the
solver to the same physical horizon on every grid (``steps = round(horizon /
dt)`` with the solver's own CFL step), and reads the trunk through the
needle antenna array at the start and the end of the run:

- the aperture weight matrix ``W_ap`` (the needle's cylindrical aperture:
  radius pi/1200, length pi/30 of the torus, discretised over the
  repository's trilinear sampler) and the point weight matrix ``H``;
- needle signals through both matrices, so the aperture-vs-point bias is a
  measured quantity per grid, not metadata;
- trunk reconstruction (per-needle core centroid, tilt, wander);
- the antenna matrix spectrum ``G = H_state A H_state^T`` on the closed-box
  lattice twin, on every grid where the Stage-8 assembly fits in memory
  (``--antenna-max-grid``, default 48; at 96 the assembly needs an order of
  magnitude more memory and is skipped with the reason recorded);
- the diagnostic antenna feedback force norm (off in the dynamics).

Outputs (committed):

    lab/stage2/data/stage9_needles.json         single-grid scalars + provenance
    lab/stage2/data/stage9_needles.npz          single-grid profiles
    lab/stage2/data/stage9_needle_ladder.json   ladder scalars + provenance
    lab/stage2/data/stage9_needle_ladder.npz    ladder profiles per grid
"""
from __future__ import annotations

import argparse
import gc
import json
import sys
import time
from pathlib import Path

import numpy as np

_REPO = Path(__file__).resolve().parents[2]
_LAB = _REPO / "lab"
for _path in (str(_LAB), str(_LAB / "unified")):
    if _path not in sys.path:
        sys.path.insert(0, _path)

from stage2.needles import NeedleSet  # noqa: E402
from unified.moisture import MoistAtmosphericFiniteVolume  # noqa: E402
from stage2.lattice import LatticeMatrix  # noqa: E402
from unified.moving_frame import (  # noqa: E402
    build_seed_config,
    frame_velocity_vector,
    load_committed_couplets,
    load_track_timing,
    radar_bound_velocity_scale,
    time_alignment,
)
from unified.radar_reference import load_radar_volume  # noqa: E402
from unified.run_unified_moore import moore_coriolis_f_s1  # noqa: E402

SOUNDING_CSV = _REPO / "empirical" / "data" / "curated" / "moore_soundings.csv"
UTC_12 = "2013-05-20T12:00:00Z"
# The committed v1 protocol end time (grid 24, 24 solver steps).
COMMITTED_HORIZON_S = 1.2056217548314163


def _clean(node):
    if isinstance(node, dict):
        return {k: _clean(v) for k, v in node.items()}
    if isinstance(node, (list, tuple)):
        return [_clean(v) for v in node]
    if isinstance(node, (np.floating, float)):
        value = float(node)
        return value if np.isfinite(value) else None
    if isinstance(node, (np.integer, int)):
        return int(node)
    return node


def _bias(sig_ap, sig_pt):
    return {name: float(np.max(np.abs(sig_ap[name] - sig_pt[name])))
            for name in sig_ap}


def run_grid(n: int, args, horizon: float) -> dict:
    """One ladder rung: coupled run + aperture/point needle readout."""
    timing = load_track_timing()
    couplet = load_committed_couplets()["observed_reference"]["tornado_couplets_track_anchored"]
    volume = load_radar_volume()
    alignment = time_alignment(timing, {"volume_start_utc": str(volume["volume_start_utc"]),
                                        "volume_end_utc": str(volume["volume_end_utc"])})
    frame = frame_velocity_vector(timing)
    bound = radar_bound_velocity_scale(couplet)
    config = build_seed_config(timing, alignment, frame, couplet, bound,
                               SOUNDING_CSV, UTC_12, moore_coriolis_f_s1(),
                               grid=n, les=True)

    started = time.time()
    sim = MoistAtmosphericFiniteVolume(config)
    needles = NeedleSet(sim)
    aperture_meta = needles.aperture_meta(args.nr, args.na, args.nz)

    steps = int(args.steps)
    if horizon is not None:
        dt0 = sim.stable_dt()
        steps = max(1, int(round(horizon / dt0)))
    else:
        dt0 = sim.stable_dt()

    rho0, u0, p0, T0 = sim.primitive()
    wz0 = (np.gradient(u0[1], sim.dx, axis=0, edge_order=2)
           - np.gradient(u0[0], sim.dy, axis=1, edge_order=2))
    fields0 = {"u": u0[0], "v": u0[1], "w": u0[2], "wz": wz0}
    sig0_pt = needles.signals(fields0, aperture=False)
    sig0_ap = needles.signals(fields0, aperture=True)
    trunk0 = needles.trunk(wz0)

    for _ in range(steps):
        sim.step_once()

    rho1, u1, p1, T1 = sim.primitive()
    wz1 = (np.gradient(u1[1], sim.dx, axis=0, edge_order=2)
           - np.gradient(u1[0], sim.dy, axis=1, edge_order=2))
    fields1 = {"u": u1[0], "v": u1[1], "w": u1[2], "wz": wz1}
    sig1_pt = needles.signals(fields1, aperture=False)
    sig1_ap = needles.signals(fields1, aperture=True)
    trunk1 = needles.trunk(wz1)

    # antenna matrix on the closed-box twin (exact lattice needs periodic
    # sides); skipped above the memory guard grid
    antenna = {"computed": False}
    G_keep = None
    if n <= int(args.antenna_max_grid):
        try:
            twin_cfg = dict(config)
            twin_cfg.update(periodic_horizontal=True, top_boundary="moving_wall",
                            characteristic_boundaries=False, les_enabled=False)
            twin = MoistAtmosphericFiniteVolume(twin_cfg)
            twin.q = sim.q.copy()
            t0 = time.time()
            A = LatticeMatrix(twin, les_frozen=True).assemble()
            G = needles.antenna_gain(A, 6, aperture=True)
            eig = np.linalg.eigvalsh(G)
            G_keep = np.array(G)
            antenna = {
                "computed": True,
                "shape": list(G.shape),
                "assembly_seconds": time.time() - t0,
                "eigenvalue_min": float(eig.min()),
                "eigenvalue_max": float(eig.max()),
                "frobenius_norm": float(np.linalg.norm(G)),
                "sampler": "aperture weight matrix",
            }
            del A, G, twin
            gc.collect()
        except MemoryError:
            antenna = {"computed": False,
                       "skipped_reason": "lattice assembly raised MemoryError"}
    else:
        antenna = {"computed": False,
                   "skipped_reason": (
                       f"grid {n} exceeds --antenna-max-grid "
                       f"{args.antenna_max_grid}: the Stage-8 assembly scales "
                       "as n^3 nnz and does not fit the run machine's memory")}

    feedback = needles.feedback_force(wz1, gain=float(args.gain))
    wall = time.time() - started

    entry = {
        "grid": int(n),
        "dx_m": float(sim.dx),
        "steps": int(steps),
        "dt_first_s": float(dt0),
        "final_time_s": float(sim.time),
        "horizon_s": None if horizon is None else float(horizon),
        "trunk_start": _clean(trunk0),
        "trunk_end": _clean(trunk1),
        "wander_m": _clean({"start": trunk0.get("wander_max_m"),
                            "end": trunk1.get("wander_max_m")}),
        "tilt_deg": _clean({"start": trunk0.get("tilt_deg"),
                            "end": trunk1.get("tilt_deg")}),
        "needle_signal_rms": {
            "wz_point_end": float(np.sqrt(np.mean(sig1_pt["wz"] ** 2))),
            "wz_aperture_end": float(np.sqrt(np.mean(sig1_ap["wz"] ** 2))),
            "w_point_max_end": float(np.max(np.abs(sig1_pt["w"]))),
            "w_aperture_max_end": float(np.max(np.abs(sig1_ap["w"]))),
        },
        "aperture_bias_max": {
            "start": _bias(sig0_ap, sig0_pt),
            "end": _bias(sig1_ap, sig1_pt),
        },
        "aperture_bias_wz_interior": {
            "note": "needles 6..53, clear of the clamped ground/top needles",
            "start": float(np.max(np.abs(sig0_ap["wz"][6:54] - sig0_pt["wz"][6:54]))),
            "end": float(np.max(np.abs(sig1_ap["wz"][6:54] - sig1_pt["wz"][6:54]))),
        },
        "aperture_verdict": _aperture_verdict(sig1_ap, sig1_pt, n,
            float(np.max(np.abs(sig1_ap["wz"][6:54] - sig1_pt["wz"][6:54])))),
        "antenna_matrix": antenna,
        "feedback_diagnostic": {
            "gain": float(args.gain),
            "force_max_n_m3": float(np.max(np.abs(feedback))),
            "applied": False,
            "note": "the recentring force is reported only; it is never "
                    "applied inside the verified dynamics",
        },
        "wall_seconds": wall,
        "aperture_meta_entry": aperture_meta,
    }
    arrays = {
        f"z_m_g{n}": needles.z_points,
        f"signals_point_end_g{n}": np.column_stack(
            [sig1_pt["u"], sig1_pt["v"], sig1_pt["w"], sig1_pt["wz"]]),
        f"signals_aperture_end_g{n}": np.column_stack(
            [sig1_ap["u"], sig1_ap["v"], sig1_ap["w"], sig1_ap["wz"]]),
        f"centerline_end_g{n}": np.asarray(trunk1["centerline"], dtype=float),
    }
    if G_keep is not None:
        arrays[f"antenna_matrix_g{n}"] = G_keep
    del sim, needles
    gc.collect()
    return {"entry": entry, "arrays": arrays}


def _aperture_verdict(sig_ap, sig_pt, n: int, interior: float) -> str:
    """Honest one-line reading of the aperture-vs-point bias at this grid.

    Uses the interior-trunk bias (needles 6..53, clear of the clamped
    ground/top needles): the boundary needles sit on the sampler's edge
    rule and their readout is reported separately in aperture_bias_max.
    """
    scale = float(np.sqrt(np.mean(sig_pt["wz"] ** 2)))
    if scale == 0.0:
        return "no signal"
    rel = interior / scale
    if rel < 1e-10:
        return (f"aperture invisible at grid {n}: the interior-trunk readout "
                f"equals the axis readout to {rel:.1e} of the signal rms "
                "(sub-grid aperture)")
    if rel < 1e-3:
        return (f"aperture emerging at grid {n}: interior-trunk bias "
                "{:.1e} of the signal rms (the 50 m body crosses "
                "interpolation bricks)".format(rel))
    return (f"aperture resolved at grid {n}: interior-trunk bias "
            "{:.1e} of the signal rms (the antenna averages over its "
            "50 m body)".format(rel))


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--grid", type=int, default=24,
                    help="single-grid mode (legacy outputs)")
    ap.add_argument("--steps", type=int, default=24,
                    help="single-grid step count")
    ap.add_argument("--ladder", type=str, default=None,
                    help="comma-separated grids, e.g. 48,96 (ladder outputs)")
    ap.add_argument("--horizon", type=float, default=COMMITTED_HORIZON_S,
                    help="physical horizon (s); ladder steps = round(horizon/dt)")
    ap.add_argument("--nr", type=int, default=3, help="aperture rings")
    ap.add_argument("--na", type=int, default=6, help="aperture azimuths")
    ap.add_argument("--nz", type=int, default=4, help="aperture length slabs")
    ap.add_argument("--antenna-max-grid", type=int, default=48,
                    help="largest grid for the Stage-8 assembly (memory guard)")
    ap.add_argument("--gain", type=float, default=0.0,
                    help="diagnostic feedback gain (reported, not applied)")
    args = ap.parse_args(argv)

    if args.ladder:
        grids = [int(g) for g in args.ladder.split(",") if g.strip()]
        result = {
            "stage": "9-ladder",
            "title": "Needle antenna aperture ladder "
                     + " -> ".join(str(g) for g in grids),
            "status": "diagnostic/anchoring layer (invented construct, "
                      "documented); aperture weight matrix in the loop",
            "geometry": {
                "torus_thickness": "pi/1200",
                "torus_length": "pi/30",
                "count": int(round(2.0 * np.pi / (np.pi / 30.0))),
                "axis_xy_m": [0.0, 0.0],
            },
            "aperture": None,  # filled from the first rung
            "horizon_s": float(args.horizon),
            "steps_rule": "steps = round(horizon / stable_dt) per grid",
            "grids": [],
            "notes": [
                "the aperture weight matrix integrates the repository's "
                "trilinear sampler over each needle's cylinder (radius "
                "pi/1200, length pi/30 of the torus); rows sum to 1, linear "
                "fields read exactly the axis value (verified in tests)",
                "the trunk reconstruction window stays grid-resolved "
                "(2*dx) and is independent of the aperture",
                "the antenna matrix G = H_state A H_state^T uses the "
                "aperture sampler on every grid where the Stage-8 assembly "
                "fits the memory guard",
            ],
            "inputs": {
                "sounding": "empirical/data/curated/moore_soundings.csv",
                "radar_pairs": "lab/data/stage6_unified_radar_pairs.json",
                "spc_track": "empirical/data/curated/moore_spc_whole_track.csv",
            },
        }
        arrays = {}
        for g in grids:
            rung = run_grid(g, args, float(args.horizon))
            if result["aperture"] is None:
                result["aperture"] = rung["entry"].pop("aperture_meta_entry",
                                                       None)
            rung["entry"].pop("aperture_meta_entry", None)
            result["grids"].append(rung["entry"])
            arrays.update(rung["arrays"])
            e = rung["entry"]
            print(f"grid {e['grid']:>3}: steps {e['steps']:>3}, "
                  f"t_end {e['final_time_s']:.3f}s, "
                  f"wander {e['wander_m']['start']:.1f} -> "
                  f"{e['wander_m']['end']:.1f} m, "
                  f"aperture bias wz {e['aperture_bias_max']['end']['wz']:.3e}, "
                  f"antenna {'yes' if e['antenna_matrix']['computed'] else 'skipped'}, "
                  f"wall {e['wall_seconds']:.1f}s")

        out_json = _REPO / "lab" / "stage2" / "data" / "stage9_needle_ladder.json"
        out_npz = _REPO / "lab" / "stage2" / "data" / "stage9_needle_ladder.npz"
    else:
        rung = run_grid(int(args.grid), args, None)
        result = {
            "stage": "9",
            "title": "Needle antenna lattice along the vortex trunk",
            "status": "diagnostic/anchoring layer (invented construct, documented)",
            "geometry": {
                "torus_thickness": "pi/1200",
                "torus_length": "pi/30",
                "radius_m": rung["entry"]["aperture_meta_entry"]["radius_m"],
                "length_m": rung["entry"]["aperture_meta_entry"]["length_m"],
                "count": int(round(2.0 * np.pi / (np.pi / 30.0))),
                "axis_xy_m": [0.0, 0.0],
                "aperture_note": "the aperture weight matrix W_ap is in the "
                                 "loop; point readout kept for comparison",
            },
            "aperture": rung["entry"].pop("aperture_meta_entry", None),
            "run": {
                "grid": int(args.grid),
                "steps": int(args.steps),
                "final_time_s": rung["entry"]["final_time_s"],
                "wall_seconds": rung["entry"]["wall_seconds"],
            },
            **{k: v for k, v in rung["entry"].items()
               if k not in ("grid", "dx_m", "steps", "dt_first_s",
                            "final_time_s", "horizon_s", "wall_seconds")},
            "inputs": {
                "sounding": "empirical/data/curated/moore_soundings.csv",
                "radar_pairs": "lab/data/stage6_unified_radar_pairs.json",
                "spc_track": "empirical/data/curated/moore_spc_whole_track.csv",
            },
        }
        arrays = rung["arrays"]
        e = rung["entry"]
        print(f"grid {e['grid']}: wander {e['wander_m']['start']:.1f} -> "
              f"{e['wander_m']['end']:.1f} m, aperture bias wz "
              f"{e['aperture_bias_max']['end']['wz']:.3e}")

        out_json = _REPO / "lab" / "stage2" / "data" / "stage9_needles.json"
        out_npz = _REPO / "lab" / "stage2" / "data" / "stage9_needles.npz"

    out_json.parent.mkdir(parents=True, exist_ok=True)
    out_json.write_text(json.dumps(_clean(result), indent=2, ensure_ascii=False)
                        + "\n", encoding="utf-8")
    np.savez_compressed(out_npz, **arrays)
    print("written:", out_json)
    print("written:", out_npz)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
