"""Stage 5 atmospheric-dynamics diagnostics and boundary-condition checks."""
from __future__ import annotations
import json
from pathlib import Path
import numpy as np
from core.atmospheric_fv import AtmosphericFiniteVolume

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "data"
OUT.mkdir(exist_ok=True)

# Matched short integrations: only the open-boundary treatment differs.
# This is a sensitivity experiment, not a measured reflection coefficient.
matched = []
for characteristic in (False, True):
    sim = AtmosphericFiniteVolume({"nx": 24, "ny": 24, "nz": 24,
                                   "characteristic_boundaries": characteristic})
    initial = sim.diagnostics()
    dt = 0.01
    for _ in range(4):
        sim.step_once(dt)
    matched.append({
        "boundary": "linearized_characteristic" if characteristic else "fixed_ambient_reservoir",
        "dt_s": dt, "steps": 4, "final_time_s": sim.time,
        "initial": initial, "final": sim.diagnostics(),
    })

# Verify the incoming acoustic characteristic in the constructed ghost state.
probe = AtmosphericFiniteVolume({"nx": 16, "ny": 16, "nz": 16})
axis, side = 0, "high"
face = np.take(probe.q, -1, axis=axis + 1).copy()
rho, u, p, _ = probe.primitive(face)
amb = np.take(probe.q_ambient, -1, axis=axis + 1)
rho0, _, p0, _ = probe.primitive(amb)
c0 = np.sqrt(probe.gamma * p0 / rho0)
u[axis] += 0.25
p += 0.25 * rho0 * c0
perturbed = probe._conservative(rho, u, p)
ghost = probe._characteristic_ghost(perturbed, axis, side)
rg, ug, pg, _ = probe.primitive(ghost)
incoming = ug[axis] - (pg - p0) / (rho0 * c0)
characteristic_check = {
    "boundary": "high_x",
    "incoming_characteristic_linf_ms": float(np.max(np.abs(incoming))),
    "interpretation": "algebraic check of the linearized ghost-state construction; not a propagating-wave reflection test",
}

# A larger grid smoke run and field export.
large = AtmosphericFiniteVolume({"nx": 48, "ny": 48, "nz": 48})
large_dt = 0.012
large_initial = large.diagnostics()
for _ in range(2):
    large.step_once(large_dt)
large_final = large.diagnostics()
large.export_fields(OUT / "stage5_atmospheric_48_fields.npz")

report = {
    "stage": "5",
    "title": "Atmospheric dynamics: characteristic boundaries, wall stress, emergent-flow diagnostics",
    "units": "SI",
    "boundary_comparison": matched,
    "characteristic_ghost_check": characteristic_check,
    "wall_model": {
        "lower_boundary": "impermeable no-slip wall; tangential wall-face stress uses 2*mu*u_t/dz for first cell-centre distance dz/2",
        "thermal_boundary": "adiabatic zero conductive heat flux at lower wall",
        "limitation": "simple flat-wall treatment; no roughness, terrain, wall functions, or resolved atmospheric surface layer",
    },
    "dynamic_diagnostics": [
        "domain-centred mean/minimum radial velocity (negative indicates inward motion)",
        "mean vertical-vorticity stretching contribution omega dot grad(w)",
        "covariance of vertical velocity and temperature anomaly",
        "temperature-anomaly RMS relative to configured isothermal reference temperature",
    ],
    "large_grid_smoke_run": {
        "grid": [48, 48, 48], "dt_s": large_dt, "steps": 2,
        "final_time_s": large.time, "initial": large_initial, "final": large_final,
        "fields": "data/stage5_atmospheric_48_fields.npz",
    },
    "limitations": [
        "characteristic boundary is linearized Euler/acoustic, not nonlinear NSCBC; no measured reflection coefficient yet",
        "boundary comparison is a short sensitivity run and does not establish lower physical reflection",
        "radial inflow is measured from the evolving velocity field; no artificial radial forcing was added",
        "temperature-velocity covariance and vorticity-stretching diagnostics are correlations/terms, not causal proof",
        "the seed, atmosphere, transport values, and domain remain assumed and are not observationally calibrated",
        "no terrain, roughness closure, moisture, phase changes, radiation, Coriolis, or cloud microphysics",
    ],
}
(OUT / "stage5_studies.json").write_text(json.dumps(report, indent=2), encoding="utf-8")
print(json.dumps(report, indent=2))
