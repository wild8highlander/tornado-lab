"""Stage-7 driver: compute the full derived-function suite on Stage-6 fields.

Loads an exported Stage-6 field snapshot (npz), runs every Stage-7 diagnostic
(matrix-operator vorticity budget, pressure perturbation, helicity,
storm-relative helicity, horizontal circulation, column water, the committed
reported convective indices and the theta-e lapse diagnostic) and writes

    lab/stage2/data/stage7_full_functions.npz   (3-D derived fields)
    lab/stage2/data/stage7_full_functions.json  (scalars + provenance)

Usage (from ``lab/``):  ``python unified/run_stage7_full_functions.py``
Options: ``--fields PATH`` (default ``lab/data/stage6_r2_moore_moist_fields.npz``),
``--out-prefix PATH`` (default ``lab/stage2/data/stage7_full_functions``),
``--nu VISCOSITY`` (molecular kinematic viscosity for the vorticity diffusion
term, default 0 = inviscid budget).
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

_REPO = Path(__file__).resolve().parents[2]
_LAB = _REPO / "lab"
for _path in (str(_LAB), str(_LAB / "unified")):
    if _path not in sys.path:
        sys.path.insert(0, _path)

from stage2.full_functions import (  # noqa: E402
    load_reported_convective_indices,
    run_full_suite,
    storm_relative_helicity,
    theta_e_lapse_rate,
)
from unified.moisture import load_moisture_profile, load_wind_profile  # noqa: E402
from unified.moving_frame import (  # noqa: E402
    frame_velocity_vector,
    load_track_timing,
)
from core.atmospheric_fv import load_sounding_profile  # noqa: E402

SOUNDING_CSV = _REPO / "empirical" / "data" / "curated" / "moore_soundings.csv"
INDICES_CSV = _REPO / "empirical" / "data" / "curated" / "moore_sounding_indices.csv"
UTC_12 = "2013-05-20T12:00:00Z"
UTC_18 = "2013-05-20T18:00:00Z"
DEFAULT_FIELDS = _REPO / "lab" / "stage2" / "data" / "stage6_r2_moore_moist_fields.npz"


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--fields", default=str(DEFAULT_FIELDS))
    ap.add_argument("--out-prefix", default=str(_REPO / "lab" / "stage2" / "data" / "stage7_full_functions"))
    ap.add_argument("--nu", type=float, default=0.0)
    args = ap.parse_args(argv)

    fields_path = Path(args.fields)
    snap = np.load(fields_path, allow_pickle=False)
    config = json.loads(str(snap["config_json"]))

    fr = frame_velocity_vector(load_track_timing())
    frame_ms = (fr["east_ms"], fr["north_ms"])

    fields = {
        "u": snap["u"], "v": snap["v"], "w": snap["w"], "rho": snap["rho"],
        "pressure": snap["pressure"], "z": snap["z"],
        "mixing_ratio_vapour_kg_kg": snap["mixing_ratio_vapour_kg_kg"],
    }

    profiles = {}
    for label, utc in (("utc12", UTC_12), ("utc18", UTC_18)):
        profiles[label] = {
            "sounding": load_sounding_profile(SOUNDING_CSV, utc=utc),
            "moisture": load_moisture_profile(SOUNDING_CSV, utc=utc),
            "wind": load_wind_profile(SOUNDING_CSV, utc=utc),
            "indices": load_reported_convective_indices(INDICES_CSV, utc=utc),
        }

    suite = run_full_suite(fields, config, sounding=profiles["utc18"]["sounding"],
                           moisture_profile=profiles["utc18"]["moisture"],
                           wind=profiles["utc18"]["wind"], frame_ms=frame_ms,
                           reported_indices=profiles["utc18"]["indices"],
                           nu_vorticity=args.nu)
    scalars = suite["scalars"]
    out_fields = suite["fields"]

    # both-sounding diagnostics, keyed by observation time
    for label, prof in profiles.items():
        srh = storm_relative_helicity(prof["wind"]["height_agl_m"],
                                      prof["wind"]["u_ms"], prof["wind"]["v_ms"],
                                      frame_ms[0], frame_ms[1])
        scalars[f"srh_{label}"] = srh
        scalars[f"reported_indices_{label}"] = prof["indices"]
        scalars[f"theta_e_lapse_{label}"] = theta_e_lapse_rate(
            prof["moisture"]["height_agl_m"], prof["moisture"]["theta_e_k"])

    provenance = {
        "source_fields": str(fields_path.relative_to(_REPO)),
        "source_time_s": float(snap["time_s"]),
        "sounding_csv": str(SOUNDING_CSV.relative_to(_REPO)),
        "storm_motion_east_ms": frame_ms[0],
        "storm_motion_north_ms": frame_ms[1],
        "storm_speed_ms": fr["speed_ms"],
        "storm_bearing_deg": fr["bearing_deg"],
        "nu_vorticity_m2_s": args.nu,
        "modules": ["unified/operators.py", "unified/full_functions.py"],
        "note": "all quantities derived from the committed Stage-6 snapshot "
                "and the curated observations; no new solver runs were needed",
    }
    scalars["provenance"] = provenance

    out_npz = Path(args.out_prefix + ".npz")
    out_json = Path(args.out_prefix + ".json")
    out_npz.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(out_npz, **{k: np.asarray(v) for k, v in out_fields.items()})
    out_json.write_text(json.dumps(scalars, indent=2, sort_keys=True) + "\n",
                        encoding="utf-8")

    print("Stage-7 full-function suite written:")
    print("  ", out_npz)
    print("  ", out_json)
    print(f"  source time_s = {provenance['source_time_s']:.3f}")
    pp = scalars["pressure_perturbation"]
    print(f"  wz_max        = {scalars['wz_max_s1']:.4f} 1/s")
    print(f"  p' min/max    = {pp['p_prime_min_pa']:.1f} / {pp['p_prime_max_pa']:.1f} Pa")
    print(f"  p' argmin ijk = {pp['argmin_ijk']}")
    for label in ("utc12", "utc18"):
        idx = scalars[f"reported_indices_{label}"]
        print(f"  reported MUCAPE {label} = {idx['most_unstable_cape_j_kg']} J/kg "
              f"(MUCIN {idx['most_unstable_cin_j_kg']}, LCL {idx['lcl_height_m']} m)")
        print(f"  SRH  {label}    = {scalars[f'srh_{label}']['srh_m2_s2']:.1f} m2/s2")
    print(f"  column water  = {scalars['column_water_vapour_kg_m2']:.2f} kg/m2")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
