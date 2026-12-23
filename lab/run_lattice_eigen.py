"""Stage 2 section 2.10 driver: the linearized-Euler eigenproblem on the
repaired 2.2 lattice about the balanced 2.6a tornado state.

Writes

    lab/data/stage2_lattice_eigen.json

Usage (from ``lab/``): ``python run_lattice_eigen.py``
Options: ``--grid N`` (default 8; second refinement run via ``--grid2``),
``--u-max MS`` (default 30), ``--rc M`` (default 2.5 dx as in 2.6a),
``--k K`` ARPACK eigenpairs (default 10), ``--no-refine``, ``--out PATH``.
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np

_REPO = Path(__file__).resolve().parents[1]
_LAB = _REPO / "lab"
for _path in (str(_LAB), str(_LAB / "unified")):
    if _path not in sys.path:
        sys.path.insert(0, _path)


def _closure_rates() -> "dict[int, float]":
    """The 2.8 closure's declared per-m rates for the control scenario.

    Read from the committed 2.8 protocol (scenario ``control``), so the
    confrontation below compares against exactly what the owner's package
    declares, not a re-derivation.
    """
    path = _REPO / "lab" / "data" / "stage11_vortex_core.json"
    data = json.loads(path.read_text(encoding="utf-8"))
    scen = data["scenarios"]["control"]
    rates = scen["growth_rates"]
    return {int(m): float(rates[str(m)]) for m in (0, 1, 2)}


def main(argv=None) -> int:
    from moisture import MoistAtmosphericFiniteVolume
    from lattice_eigen import build_report

    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--grid", type=int, default=8)
    ap.add_argument("--grid2", type=int, default=12)
    ap.add_argument("--u-max", type=float, default=30.0)
    ap.add_argument("--rc", type=float, default=None)
    ap.add_argument("--k", type=int, default=10)
    ap.add_argument("--m-max", type=int, default=6)
    ap.add_argument("--no-refine", action="store_true")
    ap.add_argument("--out", default=str(_REPO / "lab" / "data"
                                         / "stage2_lattice_eigen.json"))
    args = ap.parse_args(argv)

    closure = _closure_rates()
    started = time.time()
    n = int(args.grid)
    rc = float(args.rc) if args.rc is not None else 2.5 * (6000.0 / n)
    cfg = {"nx": n, "ny": n, "nz": n,
           "sounding_csv": str(_REPO / "empirical" / "data" / "curated"
                               / "moore_soundings.csv"),
           "sounding_utc": "2013-05-20T12:00:00Z",
           "moisture": True, "ambient_wind": False,
           "periodic_horizontal": True, "top_boundary": "moving_wall",
           "characteristic_boundaries": False, "les_enabled": False}
    sim = MoistAtmosphericFiniteVolume(cfg)
    report = build_report(sim, u_max=args.u_max, rc=rc, k=args.k,
                          m_max=args.m_max, closure_rates=closure,
                          closure_source="stage11_vortex_core.json scenario "
                                         "'control', modal_growth_rates")
    report["runtime_seconds"] = time.time() - started

    if not args.no_refine and int(args.grid2) > n:
        t1 = time.time()
        n2 = int(args.grid2)
        rc2 = 2.5 * (6000.0 / n2)
        cfg2 = dict(cfg)
        cfg2.update({"nx": n2, "ny": n2, "nz": n2})
        sim2 = MoistAtmosphericFiniteVolume(cfg2)
        rep2 = build_report(sim2, u_max=args.u_max, rc=rc2, k=args.k,
                            m_max=args.m_max, closure_rates=closure,
                            closure_source="stage11_vortex_core.json scenario "
                                           "'control', modal_growth_rates")
        rep2["runtime_seconds"] = time.time() - t1
        report["refinement"] = rep2

    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(report, indent=2, ensure_ascii=False) + "\n",
                   encoding="utf-8")
    print(json.dumps({key: report[key] for key in
                      ("stage", "status", "grid", "control_resting",
                       "closure_confrontation", "runtime_seconds")},
                     indent=2, ensure_ascii=False))
    torn = report["tornado_spectrum"]
    print("tornado abscissa:", torn["growth_rate_max_s1"])
    print("per-m table:", json.dumps(torn["m_table"], indent=2))
    return 0


if __name__ == "__main__":
    main()
