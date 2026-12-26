"""PHI·GYRE — единая задача-ансамбль всех вычислений репозитория.

Одна команда ``python -m pipeline`` запускает ОДНУ задачу ``ensemble``:
все блоки и все формулы репозитория считаются вместе в одном процессе и
сводятся в один общий результат ``data/unified_results.json``. Отдельных
задач в конвейере нет: блоки — это части одной задачи-ансамбля.

Запуск (из корня репозитория)::

    python -m pipeline                    # вся задача-ансамбль, полные параметры
    python -m pipeline --list             # одна задача и её блоки
    python -m pipeline --only lattice,pi_needles   # подмножество блоков
    python -m pipeline --fast             # smoke-профиль в data/_fast/
    python -m pipeline --set unified_moore.steps=120  # переопределить блок

или из ``lab/``::

    PYTHONPATH=. python -m pipeline

Научное содержимое блоков без изменений: те же параметры по умолчанию, те же
артефакты в ``data/``, те же схемы payload'ов. В одной задаче-ансамбле
все блоки идут в порядке потока физики и передают результаты дальше; сводный
результат содержит статус, время и headline-метрики всех блоков вместе.

Аналитический синтез — тоже часть той же задачи: блок ``two_cylinder``
(штопор, 2.12) замыкает 17 тождеств единого принципа, а замыкающий блок
``master_equation`` собирает все применённые формулы в оператор эволюции
и проверяет каждую букву против закоммиченных протоколов. Оба пишут ровно
те же артефакты, что их standalone-CLI (``python -m lab.two_cylinder``,
``python -m lab.master_equation``), побайтно.
"""
from __future__ import annotations

import csv
import gc
import json
import math
import sys
import time
import traceback
from pathlib import Path
from typing import Any, Callable

import numpy as np

_HERE = Path(__file__).resolve().parent        # tasks/pipeline/
_TASKS = _HERE.parent                          # tasks/ (code folders + shared data/)
_ROOT = _TASKS.parent                          # repository root (lab/, app/, empirical/)
if str(_HERE) not in sys.path:
    sys.path.insert(0, str(_HERE))
for _sib in sorted(_TASKS.glob("*/")):         # sibling code folders
    if (_sib / (_sib.name + ".py")).is_file() and str(_sib) not in sys.path:
        sys.path.append(str(_sib))
_CORE_LAB = _ROOT / "lab"      # canonical home of master_equation / two_cylinder
if str(_CORE_LAB) not in sys.path:
    sys.path.append(str(_CORE_LAB))

DATA = _TASKS / "data"           # shared model fields (npz) + fast profile
CORE_DATA = _CORE_LAB / "data"   # canonical anchor protocols of lab/
FAST_DATA = DATA / "_fast"
_REPO = _ROOT                    # provenance paths are repository-relative

# ---------------------------------------------------------------- imports --
from atmospheric_fv import AtmosphericFiniteVolume, load_sounding_profile  # noqa: E402
from boussinesq import (  # noqa: E402
    BoussinesqTornadoSimulation,
    run_grid_convergence,
    run_timestep_convergence,
)
from compressible import (  # noqa: E402
    CompressibleTornadoSimulation,
    run_dns_les_pair,
    run_resolution_study,
    run_timestep_study,
)
from forward_operator import (  # noqa: E402
    comparability_pairs_v2,
    forward_operate_fields,
    observed_common_grid,
)
from full_functions import (  # noqa: E402
    load_reported_convective_indices,
    run_full_suite,
    storm_relative_helicity,
    theta_e_lapse_rate,
)
from lattice import LatticeMatrix  # noqa: E402
from lattice_eigen import build_report as eigen_build_report  # noqa: E402
from master_equation import (  # noqa: E402
    ControlVector as MEControlVector,
    build_assembly as me_build_assembly,
)
from moisture import (  # noqa: E402
    MoistAtmosphericFiniteVolume,
    load_moisture_profile,
    load_wind_profile,
)
from moving_frame import (  # noqa: E402
    MOORE_MEAN_LATITUDE_DEG,
    OMEGA_EARTH_RAD_S,
    build_seed_config,
    frame_velocity_vector,
    load_committed_couplets,
    load_track_timing,
    moore_coriolis_f_s1,
    radar_bound_velocity_scale,
    seed_protocol,
    storm_relative_wind_profile,
    time_alignment,
)
from needle_coupling import (  # noqa: E402
    CouplingConfig,
    build_divergence_free_perturbation,
    inject_perturbation,
)
from needle_derivation import (  # noqa: E402
    admissible_counts,
    analytic_aperture_matrix,
    axial_footprint,
    axial_mode_content,
    conditioning_sweep,
    needle_transfer,
    needle_z_profiles,
    radius_identity_checks,
    reconstruction_error,
    si_length,
    span_kink_fraction,
    switch_on_grid,
    tiling_count,
    transversality_report,
)
from needle_model import NeedleConfig, run_scenario as needle_run_scenario  # noqa: E402
from needles import NeedleSet, _trilinear_weights  # noqa: E402
from pi_needles import build_report, format_markdown  # noqa: E402
from radar_reference import (  # noqa: E402
    comparability_pairs,
    load_radar_volume,
    model_vortex_reference,
    observed_tornado_couplets,
    observed_velocity_couplet,
    spc_track,
)
from solver import DEFAULT_CONFIG, TornadoSimulation  # noqa: E402
from sounding import SOUNDING_CSV as OBS_SOUNDING_CSV  # noqa: E402
from sounding import UTC_12 as OBS_UTC_12  # noqa: E402
from sounding import UTC_18 as OBS_UTC_18  # noqa: E402
from sounding import load_sounding  # noqa: E402
from tornado_state import (  # noqa: E402
    build_tornado_state, warm_core_comparison,
    holding_force,
    holding_force_tracer,
    linear_growth_bound,
    residual_decomposition,
    step_held,
)
from two_cylinder import (  # noqa: E402
    CorkscrewParams as TCCorkscrewParams,
    PROTOCOL_NAME as TWO_CYLINDER_PROTOCOL,
    build_protocol as tc_build_protocol,
)
from vortex_core_stability import (  # noqa: E402
    ModalParameters,
    modal_growth_rates,
    run_experiment as vortex_core_experiment,
)
from vortex_grid_lab import run_benchmarks  # noqa: E402

SOUNDING_CSV = _REPO / "empirical" / "data" / "curated" / "moore_soundings.csv"
INDICES_CSV = _REPO / "empirical" / "data" / "curated" / "moore_sounding_indices.csv"
UTC_12 = "2013-05-20T12:00:00Z"
UTC_18 = "2013-05-20T18:00:00Z"
# The committed needle-protocol end time (grid 24, 24 solver steps).
COMMITTED_HORIZON_S = 1.2056217548314163
OWNER_COUNT = 60
def _mem_available_gb() -> float:
    """Available memory from /proc/meminfo (fall back to total)."""
    try:
        for line in Path("/proc/meminfo").read_text(encoding="utf-8").splitlines():
            if line.startswith("MemAvailable:"):
                return int(line.split()[1]) / 1024.0 / 1024.0
            if line.startswith("MemTotal:"):
                total = int(line.split()[1]) / 1024.0 / 1024.0
        return total
    except OSError:
        return 8.0


def _assembly_predicted_gb(n: int) -> float:
    """Predicted peak RSS of the lattice assembly at grid n (GB).

    Calibration from in-process measurements (peak RSS of
    LatticeMatrix(...).assemble(), moist snapshot): 16^3 -> 0.20 GB,
    24^3 -> 0.53 GB, 32^3 -> 1.18 GB; linear fit in cells:
    GB = 0.09 + 3.41e-5 * n^3.  The builder holds every nonzero as a
    Python object before the CSR conversion, so the cost is far above the
    final CSR size.
    """
    cells = float(n) ** 3
    return 0.09 + 3.41e-5 * cells


# ------------------------------------------------------------- io helpers --
# Artifact redirect: block protocols live next to the code that computes
# them (tasks/<code>/results/); shared model fields stay in tasks/data/.
_RESULTS_REDIRECT = {'experiment.json': 'solver', 'experiment.csv': 'solver', 'experiment_baseline.csv': 'solver', 'validation1.json': 'solver', 'validation2.json': 'solver', 'validation2_radial.json': 'solver', 'dynamics_studies.json': 'solver', 'couette_n16.json': 'solver', 'couette_n32.json': 'solver', 'acoustic_n48_a0.25_bTrue.json': 'solver', 'acoustic_n48_a0.25_bFalse.json': 'solver', 'acoustic_n48_a1.0_bTrue.json': 'solver', 'acoustic_n48_a1.0_bFalse.json': 'solver', 'acoustic_n96_a0.25_bTrue.json': 'solver', 'acoustic_n96_a0.25_bFalse.json': 'solver', 'acoustic_n96_a1.0_bTrue.json': 'solver', 'acoustic_n96_a1.0_bFalse.json': 'solver', 'atmospheric_studies.json': 'atmospheric_fv', 'boussinesq_sensitivity.json': 'boussinesq', 'boussinesq_dt_sensitivity.csv': 'boussinesq', 'boussinesq_grid_sensitivity.csv': 'boussinesq', 'les_studies.json': 'boussinesq', 'les_dt_sensitivity.csv': 'boussinesq', 'les_grid_sensitivity.csv': 'boussinesq', 'compressible_studies.json': 'compressible', 'compressible_resolution.csv': 'compressible', 'compressible_timestep.csv': 'compressible', 'unified_radar_pairs.json': 'radar_reference', 'unified_moore.json': 'forward_operator', 'unified_invariants.json': 'forward_operator', 'r2_seed.json': 'moving_frame', 'benchmark.json': 'vortex_grid_lab', 'r4_sensitivity.json': 'vortex_grid_lab', 'full_functions.json': 'full_functions', 'lattice.json': 'lattice', 'needle_ensemble.json': 'needle_model', 'needles.json': 'needles', 'needle_ladder.json': 'needles', 'needle_preflight.json': 'needles', 'needle_derivation.json': 'needle_derivation', 'atmospheric_needle_comparison.json': 'needle_coupling', 'lattice_eigen.json': 'lattice_eigen', 'warm_core.json': 'tornado_state', 'pi_antenna.json': 'pi_needles', 'pi_antenna_report.md': 'pi_needles', 'tornado_state.json': 'tornado_state', 'vortex_core.json': 'vortex_core_stability', 'vortex_core_sweep.json': 'vortex_core_stability', 'radial_fit.json': 'radial_fit', 'unified_results.json': 'pipeline'}
_REDIRECT_TO_CORE = ['master_equation_assembly.json', 'two_cylinder_corkscrew.json']

def _redirect_artifact(path: Path) -> Path:
    name = path.name
    owner = _RESULTS_REDIRECT.get(name)
    if owner is not None:
        target = _TASKS / owner / "results"
        target.mkdir(parents=True, exist_ok=True)
        return target / name
    if name in _REDIRECT_TO_CORE:
        CORE_DATA.mkdir(parents=True, exist_ok=True)
        return CORE_DATA / name
    if path.parent == DATA / "r4_cache":
        target = _TASKS / "vortex_grid_lab" / "results" / "r4_cache"
        target.mkdir(parents=True, exist_ok=True)
        return target / name
    return path


def _read_artifact(out_dir: Path, name: str) -> Path:
    """Read side of the redirect: a committed artifact is found where it lives now."""
    p = out_dir / name
    if p.exists() or out_dir != DATA:
        return p
    owner = _RESULTS_REDIRECT.get(name)
    if owner is not None:
        moved = _TASKS / owner / "results" / name
        if moved.exists():
            return moved
    return p


def write_json(path: Path, payload: Any, sort_keys: bool = False,
               allow_nan: bool = False) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path = _redirect_artifact(path)
    path.write_text(json.dumps(payload, indent=2, ensure_ascii=False,
                               sort_keys=sort_keys, allow_nan=allow_nan) + "\n",
                    encoding="utf-8")
    return path


def write_text(path: Path, text: str) -> Path:
    path = _redirect_artifact(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")
    return path


def write_csv_rows(path: Path, rows: list) -> Path:
    path = _redirect_artifact(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    return path


def _handoff(out_dir: Path, name: str) -> Path:
    """Prefer the artifact produced by an earlier task in this run.

    Falls back to the committed protocol for `--only` runs that start
    from a task whose upstream step was not selected.
    """
    fresh = out_dir / name
    if fresh.exists():
        return fresh
    owner = _RESULTS_REDIRECT.get(name)
    if owner is not None:
        moved = _TASKS / owner / "results" / name
        if moved.exists():
            return moved
    return DATA / name


def _finite(value: Any) -> float:
    value = float(value)
    if not math.isfinite(value):
        raise FloatingPointError("non-finite value in unified protocol")
    return value


def _clean(node: Any) -> Any:
    """Recursively replace non-finite floats with None so JSON stays strict."""
    if isinstance(node, bool):
        return node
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


# ---------------------------------------------------------------------------
# Branch validation and studies
# ---------------------------------------------------------------------------
def task_gyre_experiment(cfg: dict) -> dict:
    """Spectral NS branch: one gyre run against an uncontrolled baseline."""
    out_dir: Path = cfg["out_dir"]
    config = dict(DEFAULT_CONFIG)
    config.update({
        "grid": int(cfg.get("grid", 16)), "re": float(cfg.get("re", 400.0)),
        "dt": float(cfg.get("dt", 0.025)), "mode": cfg.get("mode", "gyre"),
        "theta_deg": float(cfg.get("theta_deg", 3.5765013143)),
        "gain": float(cfg.get("gain", 0.35)),
        "kick_every": int(cfg.get("kick_every", 2)),
    })
    steps = int(cfg.get("steps", 200))

    def run_one(conf: dict) -> TornadoSimulation:
        sim = TornadoSimulation(conf)
        sim.step(steps)
        return sim

    simulation = run_one(config)
    payload = simulation.export_dict()
    artifacts = ["experiment.json", "experiment.csv"]
    if cfg.get("compare", True):
        baseline_config = dict(config)
        baseline_config["mode"] = "control"
        baseline = run_one(baseline_config)
        payload["baseline"] = baseline.export_dict()
        payload["comparison"] = {
            "energy_delta": simulation.history[-1]["energy"] - baseline.history[-1]["energy"],
            "enstrophy_delta": simulation.history[-1]["enstrophy"] - baseline.history[-1]["enstrophy"],
            "vorticity_max_delta": simulation.history[-1]["vorticity_max"] - baseline.history[-1]["vorticity_max"],
            "bkm_integral_delta": simulation.history[-1]["bkm_integral"] - baseline.history[-1]["bkm_integral"],
        }
        write_text(out_dir / "experiment_baseline.csv", baseline.history_csv())
        artifacts.append("experiment_baseline.csv")
    write_json(out_dir / "experiment.json", payload, allow_nan=True)
    write_text(out_dir / "experiment.csv", simulation.history_csv())
    final = simulation.history[-1]
    return {"artifacts": artifacts, "grid": config["grid"], "steps": steps,
            "mode": config["mode"], "final_energy": _finite(final["energy"]),
            "final_enstrophy": _finite(final["enstrophy"]),
            "comparison": payload.get("comparison")}


def task_atmospheric_studies(cfg: dict) -> dict:
    """SI finite-volume branch: grid study, DNS/LES pair, well-balanced rest."""
    out_dir: Path = cfg["out_dir"]
    common_dt = float(cfg.get("dt", 0.012))
    common_steps = int(cfg.get("steps", 2))
    grids = tuple(int(g) for g in cfg.get("grids", "48,64").split(","))
    dns_grid = int(cfg.get("dns_grid", 48))
    results = []
    for n in grids:
        sim = AtmosphericFiniteVolume({"nx": n, "ny": n, "nz": n})
        initial = sim.diagnostics()
        for _ in range(common_steps):
            sim.step_once(common_dt)
        final = sim.diagnostics()
        results.append({"grid": [n, n, n], "spacing_m": list(sim.spacing),
                        "dt_s": common_dt, "steps": common_steps,
                        "final_time_s": sim.time, "cfl_last": sim.cfl_number(common_dt),
                        "initial": initial, "final": final,
                        "relative_mass_change": (final["mass_kg"] - initial["mass_kg"]) / initial["mass_kg"]})
        if n == max(grids):
            fields_name = f"stage4_atmospheric_{n}_fields.npz"
            sim.export_fields(out_dir / fields_name)
    dns = AtmosphericFiniteVolume({"nx": dns_grid, "ny": dns_grid, "nz": dns_grid,
                                   "les_enabled": False})
    les = AtmosphericFiniteVolume({"nx": dns_grid, "ny": dns_grid, "nz": dns_grid,
                                   "les_enabled": True})
    initial_difference = float(abs(dns.q - les.q).max())
    for _ in range(common_steps):
        dns.step_once(common_dt)
        les.step_once(common_dt)
    comparison = {"grid": [dns_grid, dns_grid, dns_grid], "dt_s": common_dt,
                  "steps": common_steps,
                  "final_time_s": dns.time, "initial_state_linf_difference": initial_difference,
                  "dns": dns.diagnostics(), "les": les.diagnostics()}
    rest = AtmosphericFiniteVolume({"nx": 12, "ny": 12, "nz": 12})
    rest.q = rest.q_ambient.copy()
    rhs = rest.rhs(rest.q)
    well_balanced = {"rhs_linf": float(abs(rhs).max()),
                     "mass_rhs_linf": float(abs(rhs[0]).max()),
                     "momentum_rhs_linf": float(abs(rhs[1:4]).max())}
    report = {"block": "atmospheric_studies",
              "model": "finite-volume compressible ideal-gas atmospheric prototype",
              "units": "SI",
              "reference_state": {"surface_pressure_pa": 101325.0, "temperature_k": 288.15,
                                  "gas_constant_j_kg_k": 287.05, "gravity_m_s2": 9.80665,
                                  "profile": "isothermal hydrostatic; assumed, not observed"},
              "grid_study": {"common_dt_s": common_dt, "steps": common_steps, "results": results},
              "dns_les_comparison": comparison,
              "well_balanced_rest_test": well_balanced,
              "interpretation": ["48^3 and 64^3 runs use the same physical final time and common dt; "
                                 "differences are resolution sensitivity, not proof of convergence",
                                 "DNS means no SGS closure; neither grid is demonstrated to resolve all turbulent scales",
                                 "LES uses a simple Smagorinsky eddy-viscosity addition",
                                 "no empirical wind/thermodynamic profiles are included or fitted",
                                 "open boundaries are fixed ambient-reservoir approximations, "
                                 "not characteristic non-reflecting boundaries"]}
    write_json(out_dir / "atmospheric_studies.json", report, allow_nan=True)
    return {"artifacts": ["atmospheric_studies.json", fields_name],
            "grids": list(grids),
            "well_balanced_rhs_linf": well_balanced["rhs_linf"],
            "dns_vs_les_enstrophy": [comparison["dns"]["enstrophy_s2"],
                                     comparison["les"]["enstrophy_s2"]]}


def acoustic_pulse(characteristic: bool):
    # Plane pulse travelling toward +x. Small-amplitude linear acoustic relation.
    s = AtmosphericFiniteVolume({
        "nx": 48, "ny": 8, "nz": 8, "lx_m": 6000., "ly_m": 6000., "lz_m": 3000.,
        "characteristic_boundaries": characteristic, "velocity_scale_ms": 1.0,
    })
    rho0 = s.rho_bg3.copy(); p0 = s.p_bg3.copy()
    c0 = np.sqrt(s.gamma * p0 / rho0)
    iz = s.config["nz"] // 2
    c = float(c0[0, 0, iz]); r0 = float(rho0[0, 0, iz])
    x0, width, amp = -1000.0, 500.0, 1.5
    dp_line = amp * r0 * c * np.exp(-0.5 * ((s.x - x0) / width) ** 2)
    dp = np.broadcast_to(dp_line[:, None, None], p0.shape).copy()
    u = np.zeros((3, *p0.shape)); u[0] = dp / (rho0 * c0)
    p = p0 + dp
    rho = rho0 + dp / (c0 * c0)
    s.q = s._conservative(rho, u, p)
    probe_i = int(np.argmin(np.abs(s.x - 1500.0)))
    samples = []
    dt = 0.025
    for k in range(800):
        s.step_once(dt)
        rr, uu, pp, _ = s.primitive()
        pp0 = s.p_bg3
        local_rho = s.rho_bg3[probe_i, s.config["ny"] // 2, iz]
        local_c = np.sqrt(s.gamma * pp0[probe_i, s.config["ny"] // 2, iz] / local_rho)
        up = uu[0, probe_i, s.config["ny"] // 2, iz]
        dp_probe = pp[probe_i, s.config["ny"] // 2, iz] - pp0[probe_i, s.config["ny"] // 2, iz]
        # Characteristic amplitudes: right-going and left-going acoustic waves.
        samples.append((s.time, up + dp_probe / (local_rho * local_c),
                        up - dp_probe / (local_rho * local_c)))
    a = np.asarray(samples)
    incident = (a[:, 0] < 10.0) & (a[:, 0] > 3.0)
    reflected = (a[:, 0] > 14.0)
    inc = float(np.max(np.abs(a[incident, 1]))) if np.any(incident) else float("nan")
    ref = float(np.max(np.abs(a[reflected, 2]))) if np.any(reflected) else float("nan")
    return {
        "boundary": "linearized_characteristic" if characteristic else "fixed_ambient_reservoir",
        "grid": [48, 8, 8], "dt_s": dt, "steps": 800, "final_time_s": float(s.time),
        "pulse": {"type": "small-amplitude right-going Gaussian plane acoustic pulse",
                  "initial_pressure_velocity_relation": "u_x = p_prime/(rho0*c0)",
                  "peak_initial_pressure_perturbation_pa": float(np.max(dp))},
        "probe_x_m": float(s.x[probe_i]),
        "incident_right_going_characteristic_peak_ms": inc,
        "reflected_left_going_characteristic_peak_ms": ref,
        "reflection_amplitude_ratio": ref / inc if inc > 0 else None,
        "measurement_note": "Peak ratio at one probe with fixed time windows; finite-domain/"
                            "stratification/numerical-dispersion effects remain. Treat as a "
                            "comparative diagnostic, not a broadband validated reflection coefficient.",
    }


def wall_couette_check():
    # Exact steady Couette profile u=U*z/H; wall shear is mu*U/H.
    s = AtmosphericFiniteVolume({"nx": 10, "ny": 10, "nz": 16, "lx_m": 1000.,
                                 "ly_m": 1000., "lz_m": 1000.})
    U = 2.0; H = s.config["lz_m"]; mu = s.config["dynamic_viscosity_pa_s"]
    profile = U * s.z / H
    u = np.zeros((3, *s.rho_bg3.shape)); u[0] = profile[None, None, :]
    s.q = s._conservative(s.rho_bg3.copy(), u, s.p_bg3.copy())
    tau_num = 2.0 * mu * u[0, :, :, 0] / s.dz
    tau_exact = mu * U / H
    rel = float(abs(np.mean(tau_num) - tau_exact) / tau_exact)
    grad = np.gradient(profile, s.dz, edge_order=2)
    return {
        "benchmark": "prescribed linear Couette profile over a stationary lower wall",
        "grid": [10, 10, 16], "U_top_ms": U, "height_m": H, "mu_pa_s": mu,
        "analytic_wall_shear_pa": tau_exact,
        "computed_wall_face_shear_mean_pa": float(np.mean(tau_num)),
        "relative_wall_shear_error": rel,
        "interior_profile_gradient_mean_s1": float(np.mean(grad)),
        "analytic_profile_gradient_s1": U / H,
        "scope": "Checks wall-face stress reconstruction on an imposed analytic profile. "
                 "It is not a computed steady Couette solution because the current upper "
                 "boundary is open, not a moving lid.",
    }


def neutral_radial_seed_experiment():
    # No radial velocity initially. Low-pressure core and azimuthal vortex are
    # explicit initial data.
    s = AtmosphericFiniteVolume({"nx": 24, "ny": 24, "nz": 12, "lx_m": 6000.,
                                 "ly_m": 6000., "lz_m": 3000., "velocity_scale_ms": 1.0,
                                 "radial_inflow": 0.0, "updraft": 0.0, "circulation_scale": 0.0})
    r = np.sqrt(s.X * s.X + s.Y * s.Y); sigma = 900.0
    dp0 = 600.0 * np.exp(-0.5 * (r / sigma) ** 2)
    p = s.p_bg3 - dp0
    rho = p / (s.R * s.config["temperature_k"])
    vtheta = 8.0 * (r / sigma) * np.exp(-0.5 * (r / sigma) ** 2)
    u = np.zeros((3, *rho.shape)); mask = r > 0
    u[0, mask] = -vtheta[mask] * s.Y[mask] / r[mask]
    u[1, mask] = vtheta[mask] * s.X[mask] / r[mask]
    s.q = s._conservative(rho, u, p)
    annulus = (r > 250.0) & (r < 2200.0)

    def annular_ur():
        _, vel, _, _ = s.primitive()
        rr = np.sqrt(s.X * s.X + s.Y * s.Y)
        radial = np.zeros_like(rr); m = rr > 0
        radial[m] = (vel[0][m] * s.X[m] + vel[1][m] * s.Y[m]) / rr[m]
        return float(np.mean(radial[:, :, s.config["nz"] // 2]
                             [annulus[:, :, s.config["nz"] // 2]]))

    ur0 = annular_ur()
    dt = 0.02
    for _ in range(12):
        s.step_once(dt)
    urf = annular_ur()
    return {
        "grid": [24, 24, 12], "dt_s": dt, "steps": 12, "final_time_s": float(s.time),
        "initial_radial_velocity_max_abs_ms": float(np.max(np.abs(
            u[0] * s.X / np.maximum(r, 1e-30) + u[1] * s.Y / np.maximum(r, 1e-30)))),
        "initial_radial_velocity_annulus_mean_ms": ur0,
        "final_radial_velocity_annulus_mean_ms": urf,
        "initial_vertical_velocity_max_abs_ms": float(np.max(np.abs(u[2]))),
        "initial_vtheta_max_ms": float(np.max(vtheta)),
        "initial_pressure_deficit_peak_pa": float(np.max(dp0)),
        "interpretation": "Tests whether radial motion develops from zero initial radial "
                          "velocity. The inward pressure-gradient anomaly is explicitly "
                          "seeded; therefore this is not spontaneous inflow from a "
                          "horizontally neutral atmosphere and does not isolate "
                          "vortex-only self-organization.",
    }


def task_validation1(cfg: dict) -> dict:
    """Controlled validation I: acoustic pulse, wall Couette, radial seed."""
    out_dir: Path = cfg["out_dir"]
    result = {
        "block": "validation1",
        "acoustic_pulse_comparison": [acoustic_pulse(False), acoustic_pulse(True)],
        "couette_wall_check": wall_couette_check(),
        "zero_initial_radial_velocity_experiment": neutral_radial_seed_experiment(),
        "global_limitations": [
            "single-probe acoustic peak ratio is not a validated reflection coefficient",
            "Couette check verifies wall stress reconstruction only, not a steady "
            "wall-bounded flow solution",
            "radial-flow test starts with a pressure deficit and swirl; pressure forcing "
            "is part of initial conditions",
            "all cases are idealized numerical tests, not observations or empirical "
            "tornado validation"],
    }
    write_json(out_dir / "validation1.json", result, allow_nan=True)
    ratio = [c["reflection_amplitude_ratio"] for c in result["acoustic_pulse_comparison"]]
    return {"artifacts": ["validation1.json"],
            "reflection_ratio_reservoir": ratio[0], "reflection_ratio_characteristic": ratio[1],
            "relative_wall_shear_error": result["couette_wall_check"]["relative_wall_shear_error"]}


def _fast_step(sim, dt):
    q0 = sim.q; k1 = sim.rhs(q0); q1 = q0 + dt * k1; sim.primitive(q1)
    k2 = sim.rhs(q1); qn = 0.5 * (q0 + q1 + dt * k2); sim.primitive(qn)
    sim.q = qn; sim.time += dt


def _acoustic_case(n, amp_ms, boundary, probe_x_m=(500., 1500.)):
    cfg = {"nx": n, "ny": 8, "nz": 8, "lx_m": 6000., "ly_m": 6000., "lz_m": 3000.,
           "characteristic_boundaries": boundary, "velocity_scale_ms": 1.0}
    s = AtmosphericFiniteVolume(cfg)
    iz = s.config["nz"] // 2; jy = s.config["ny"] // 2
    rho0 = s.rho_bg3.copy(); p0 = s.p_bg3.copy(); c0 = np.sqrt(s.gamma * p0 / rho0)
    x0 = -1000.; sigma = 500.
    dp_line = amp_ms * float(rho0[0, jy, iz] * c0[0, jy, iz]) * np.exp(-0.5 * ((s.x - x0) / sigma) ** 2)
    dp = np.broadcast_to(dp_line[:, None, None], p0.shape).copy()
    vel = np.zeros((3, *p0.shape)); vel[0] = dp / (rho0 * c0)
    s.q = s._conservative(rho0 + dp / (c0 * c0), vel, p0 + dp)
    probes = []
    for target in probe_x_m:
        ix = int(np.argmin(np.abs(s.x - target))); xp = float(s.x[ix])
        probes.append({"ix": ix, "x": xp, "rho": float(rho0[ix, jy, iz]),
                       "c": float(c0[ix, jy, iz]), "wp": [], "wm": []})
    dt = 0.04; final = 22.0; steps = int(round(final / dt))
    for _ in range(steps):
        _fast_step(s, dt)
        rr, uu, pp, _ = s.primitive()
        for pr in probes:
            du = uu[0, pr["ix"], jy, iz]
            dpress = pp[pr["ix"], jy, iz] - p0[pr["ix"], jy, iz]
            pr["wp"].append(du + dpress / (pr["rho"] * pr["c"]))
            pr["wm"].append(du - dpress / (pr["rho"] * pr["c"]))
    times = np.arange(1, steps + 1) * dt; results = []
    for pr in probes:
        c = float(c0[0, jy, iz])
        t_inc = (pr["x"] - x0) / c
        t_ref = (2 * (s.config["lx_m"] / 2) - pr["x"] - x0) / c
        half_window = 1.25 * sigma / c
        inc_mask = np.abs(times - t_inc) < half_window
        ref_mask = np.abs(times - t_ref) < half_window
        wp = np.asarray(pr["wp"]); wm = np.asarray(pr["wm"])
        inc = float(np.max(np.abs(wp[inc_mask]))) if np.any(inc_mask) else float("nan")
        ref = float(np.max(np.abs(wm[ref_mask]))) if np.any(ref_mask) else float("nan")
        results.append({"probe_x_m": pr["x"], "incident_window_center_s": t_inc,
                        "reflected_window_center_s": t_ref,
                        "incident_characteristic_peak_ms": inc,
                        "reflected_characteristic_peak_ms": ref,
                        "reflection_ratio": ref / inc if inc > 0 and np.isfinite(inc) else None,
                        "window_half_width_s": half_window})
    return {"grid_nx": n, "boundary": "linearized_characteristic" if boundary
            else "fixed_ambient_reservoir", "amplitude_ms": amp_ms, "dt_s": dt,
            "final_time_s": float(s.time), "steps": steps, "probes": results,
            "caveat": "Single-pulse narrowband estimates; finite-volume dispersion, pulse "
                      "broadening, stratification, and window overlap limit interpretation."}


def _unsteady_couette_case(nz, final_time=0.10):
    # Low-density ideal-gas benchmark: viscous diffusion resolvable without
    # altering the acoustic CFL restriction. Not ambient air.
    s = AtmosphericFiniteVolume({"nx": 8, "ny": 8, "nz": nz, "lx_m": 100.0, "ly_m": 100.0,
                                 "lz_m": 1.0, "p_surface_pa": 1.0, "temperature_k": 288.15,
                                 "dynamic_viscosity_pa_s": 1.81e-5,
                                 "characteristic_boundaries": False,
                                 "periodic_horizontal": True, "top_boundary": "moving_wall",
                                 "top_wall_velocity_ms": 0.01, "velocity_scale_ms": 1.0})
    rho = s.rho_bg3.copy(); u = np.zeros((3, *rho.shape))
    s.q = s._conservative(rho, u, s.p_bg3.copy())
    dt0 = s.stable_dt(); steps = 0
    while s.time < final_time - 1e-14:
        dt = min(dt0, final_time - s.time); _fast_step(s, dt); steps += 1
    _, vel, _, _ = s.primitive(); prof = np.mean(vel[0], axis=(0, 1))
    H = s.config["lz_m"]; U = s.config["top_wall_velocity_ms"]
    mu = s.config["dynamic_viscosity_pa_s"]
    rho_mid = float(np.mean(rho)); nu = mu / rho_mid; Fo = nu * s.time / (H * H)
    z = s.z / H; exact = np.full_like(z, U * z)
    for k in range(1, 100):
        exact += U * (2 * ((-1.) ** k) / (k * math.pi)) * np.sin(k * math.pi * z) \
            * math.exp(-(k * k) * (math.pi ** 2) * Fo)
    rel_l2 = float(np.linalg.norm(prof - exact) / max(np.linalg.norm(exact), 1e-30))
    tau_bottom = 2 * mu * prof[0] / s.dz
    tau_top = 2 * mu * (U - prof[-1]) / s.dz
    sum_bottom = sum(((-1.) ** k) * math.exp(-(k * k) * (math.pi ** 2) * Fo)
                     for k in range(1, 200))
    sum_top = sum(math.exp(-(k * k) * (math.pi ** 2) * Fo) for k in range(1, 200))
    tau_b_exact = mu * (U / H) * (1 + 2 * sum_bottom)
    tau_t_exact = mu * (U / H) * (1 + 2 * sum_top)
    return {"nz": nz, "grid": [8, 8, nz], "final_time_s": s.time, "steps": steps,
            "stable_dt_s": dt0,
            "benchmark": "unsteady planar Couette flow, initially at rest, stationary "
                         "lower wall, moving upper wall",
            "gas_note": "Low-pressure ideal-gas numerical benchmark (p_surface=1 Pa), "
                        "not a model of ambient atmospheric air.",
            "kinematic_viscosity_m2_s": nu, "fourier_time": Fo,
            "profile_relative_l2_error": rel_l2,
            "bottom_wall_shear_numeric_pa": float(tau_bottom),
            "bottom_wall_shear_analytic_pa": float(tau_b_exact),
            "bottom_wall_shear_relative_error": float(abs(tau_bottom - tau_b_exact)
                                                      / max(abs(tau_b_exact), 1e-30)),
            "top_wall_shear_numeric_pa": float(tau_top),
            "top_wall_shear_analytic_pa": float(tau_t_exact),
            "top_wall_shear_relative_error": float(abs(tau_top - tau_t_exact)
                                                   / max(abs(tau_t_exact), 1e-30)),
            "profile_numeric_ms": prof.tolist(), "profile_analytic_ms": exact.tolist(),
            "z_cell_m": s.z.tolist()}


def _radial_case(kind, steps=12, dt=0.02):
    s = AtmosphericFiniteVolume({"nx": 24, "ny": 24, "nz": 12, "lx_m": 6000., "ly_m": 6000.,
                                 "lz_m": 3000., "velocity_scale_ms": 1.0,
                                 "radial_inflow": 0.0, "updraft": 0.0,
                                 "circulation_scale": 0.0})
    r = np.sqrt(s.X * s.X + s.Y * s.Y); sigma = 900.
    p = s.p_bg3.copy(); rho = s.rho_bg3.copy()
    if kind in ("pressure_only", "vortex_plus_pressure"):
        deficit = 600. * np.exp(-0.5 * (r / sigma) ** 2)
        p = p - deficit; rho = p / (s.R * s.config["temperature_k"])
    if kind in ("vortex_only", "vortex_plus_pressure"):
        vt = 8.0 * (r / sigma) * np.exp(-0.5 * (r / sigma) ** 2)
    else:
        vt = np.zeros_like(r)
    u = np.zeros((3, *rho.shape)); mask = r > 0
    u[0, mask] = -vt[mask] * s.Y[mask] / r[mask]
    u[1, mask] = vt[mask] * s.X[mask] / r[mask]
    s.q = s._conservative(rho, u, p)
    iz = s.config["nz"] // 2; ann = (r > 250.) & (r < 2200.)

    def means():
        _, v, _, _ = s.primitive()
        rr = np.sqrt(s.X * s.X + s.Y * s.Y); ur = np.zeros_like(rr); m = rr > 0
        ur[m] = (v[0][m] * s.X[m] + v[1][m] * s.Y[m]) / rr[m]
        return (float(np.mean(ur[:, :, iz][ann[:, :, iz]])),
                float(np.mean(v[0, :, :, iz][ann[:, :, iz]] ** 2
                              + v[1, :, :, iz][ann[:, :, iz]] ** 2) ** 0.5))

    ur0, speed0 = means()
    init_radial = float(np.max(np.abs(u[0] * s.X / np.maximum(r, 1e-30)
                                      + u[1] * s.Y / np.maximum(r, 1e-30))))
    for _ in range(steps):
        _fast_step(s, dt)
    urf, speedf = means()
    return {"case": kind, "grid": [24, 24, 12], "dt_s": dt, "steps": steps,
            "final_time_s": s.time, "initial_radial_velocity_max_abs_ms": init_radial,
            "initial_annular_mean_radial_velocity_ms": ur0,
            "final_annular_mean_radial_velocity_ms": urf,
            "initial_annular_horizontal_speed_rms_ms": speed0,
            "final_annular_horizontal_speed_rms_ms": speedf,
            "initial_pressure_deficit_peak_pa": 600. if kind in
            ("pressure_only", "vortex_plus_pressure") else 0.,
            "initial_peak_azimuthal_speed_ms": float(np.max(vt)),
            "interpretation": {"vortex_only": "No initial radial velocity or imposed "
                               "pressure deficit; centrifugal response is allowed.",
                               "pressure_only": "Pressure-gradient control with no "
                               "initial swirl.",
                               "vortex_plus_pressure": "Combined swirl and "
                               "pressure-deficit control."}[kind]}


def task_validation2(cfg: dict) -> dict:
    """Validation II: acoustic sweep, moving-lid Couette, radial controls.

    Heavy per-case results are cached next to the protocol so interrupted
    sweeps resume.
    """
    out_dir: Path = cfg["out_dir"]
    grids = tuple(int(g) for g in cfg.get("acoustic_grids", "48,96").split(","))
    amps = tuple(float(a) for a in cfg.get("acoustic_amps", "0.25,1.0").split(","))
    couette_nz = tuple(int(n) for n in cfg.get("couette_nz", "16,32").split(","))

    rows = []
    for n in grids:
        for amp in amps:
            for bc in (False, True):
                cache = _read_artifact(out_dir, f"acoustic_n{n}_a{amp}_b{bc}.json")
                if cache.exists():
                    row = json.loads(cache.read_text(encoding="utf-8"))
                else:
                    row = _acoustic_case(n, amp, bc, (500., 1500.))
                    write_json(cache, row, allow_nan=True)
                rows.append(row)
    paired = []
    for n in grids:
        for amp in amps:
            a = next(x for x in rows if x["grid_nx"] == n and x["amplitude_ms"] == amp
                     and x["boundary"] == "fixed_ambient_reservoir")
            b = next(x for x in rows if x["grid_nx"] == n and x["amplitude_ms"] == amp
                     and x["boundary"] == "linearized_characteristic")
            for pa, pb in zip(a["probes"], b["probes"]):
                x = pa["reflection_ratio"]; y = pb["reflection_ratio"]
                paired.append({"grid_nx": n, "amplitude_ms": amp,
                               "probe_x_m": pa["probe_x_m"], "reservoir_ratio": x,
                               "characteristic_ratio": y,
                               "characteristic_relative_change_percent": 100 * (y - x) / x})
    acoustic = {"design": "2 resolutions x 2 amplitudes x 2 probe positions x 2 boundary "
                          "conditions; both probes recorded in each run",
                "cases": rows, "paired_comparisons": paired,
                "interpretation": "No boundary is declared superior without consistent "
                                  "reduction across resolutions, amplitudes, and probe locations."}

    couette = []
    for n in couette_nz:
        cache = _read_artifact(out_dir, f"couette_n{n}.json")
        if cache.exists():
            row = json.loads(cache.read_text(encoding="utf-8"))
        else:
            row = _unsteady_couette_case(n)
            write_json(cache, row, allow_nan=True)
        couette.append(row)
    radial_cache = _read_artifact(out_dir, "validation2_radial.json")
    if radial_cache.exists():
        radial = json.loads(radial_cache.read_text(encoding="utf-8"))
    else:
        radial = [_radial_case(k) for k in ("vortex_only", "pressure_only",
                                            "vortex_plus_pressure")]
        write_json(radial_cache, radial, allow_nan=True)
    result = {"block": "validation2", "acoustic_sweep": acoustic,
              "unsteady_couette": couette, "radial_controls": radial,
              "limitations": [
                  "Acoustic ratios are narrowband single-pulse estimates, not broadband "
                  "boundary certification.",
                  "Couette benchmark uses a deliberately low-pressure ideal gas to make "
                  "viscous diffusion computationally resolvable; it validates the numerical "
                  "wall treatment, not atmospheric boundary-layer physics.",
                  "Radial controls are short idealized experiments; a nonzero radial "
                  "response is not evidence of a self-sustaining tornado.",
                  "No empirical observations or calibration are used."]}
    write_json(out_dir / "validation2.json", result, allow_nan=True)
    return {"artifacts": ["validation2.json"],
            "acoustic_cases": len(rows), "couette_grids": list(couette_nz),
            "max_couette_profile_l2_error": max(c["profile_relative_l2_error"]
                                                for c in couette)}


def task_dynamics_studies(cfg: dict) -> dict:
    """Atmospheric dynamics: boundary comparison, ghost check, large-grid smoke."""
    out_dir: Path = cfg["out_dir"]
    matched_grid = int(cfg.get("matched_grid", 24))
    matched_steps = int(cfg.get("matched_steps", 4))
    ghost_grid = int(cfg.get("ghost_grid", 16))
    large_grid = int(cfg.get("large_grid", 48))
    large_steps = int(cfg.get("large_steps", 2))
    matched = []
    for characteristic in (False, True):
        sim = AtmosphericFiniteVolume({"nx": matched_grid, "ny": matched_grid,
                                       "nz": matched_grid,
                                       "characteristic_boundaries": characteristic})
        initial = sim.diagnostics()
        dt = 0.01
        for _ in range(matched_steps):
            sim.step_once(dt)
        matched.append({"boundary": "linearized_characteristic" if characteristic
                        else "fixed_ambient_reservoir", "dt_s": dt,
                        "steps": matched_steps, "final_time_s": sim.time,
                        "initial": initial, "final": sim.diagnostics()})

    probe = AtmosphericFiniteVolume({"nx": ghost_grid, "ny": ghost_grid, "nz": ghost_grid})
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
        "interpretation": "algebraic check of the linearized ghost-state construction; "
                          "not a propagating-wave reflection test",
    }

    large = AtmosphericFiniteVolume({"nx": large_grid, "ny": large_grid, "nz": large_grid})
    large_dt = 0.012
    large_initial = large.diagnostics()
    for _ in range(large_steps):
        large.step_once(large_dt)
    large_final = large.diagnostics()
    fields_name = f"stage5_atmospheric_{large_grid}_fields.npz"
    large.export_fields(out_dir / fields_name)

    report = {
        "block": "dynamics_studies",
        "title": "Atmospheric dynamics: characteristic boundaries, wall stress, "
                 "emergent-flow diagnostics",
        "units": "SI",
        "boundary_comparison": matched,
        "characteristic_ghost_check": characteristic_check,
        "wall_model": {
            "lower_boundary": "impermeable no-slip wall; tangential wall-face stress uses "
                              "2*mu*u_t/dz for first cell-centre distance dz/2",
            "thermal_boundary": "adiabatic zero conductive heat flux at lower wall",
            "limitation": "simple flat-wall treatment; no roughness, terrain, wall "
                          "functions, or resolved atmospheric surface layer",
        },
        "dynamic_diagnostics": [
            "domain-centred mean/minimum radial velocity (negative indicates inward motion)",
            "mean vertical-vorticity stretching contribution omega dot grad(w)",
            "covariance of vertical velocity and temperature anomaly",
            "temperature-anomaly RMS relative to configured isothermal reference temperature",
        ],
        "large_grid_smoke_run": {
            "grid": [large_grid, large_grid, large_grid], "dt_s": large_dt,
            "steps": large_steps, "final_time_s": large.time,
            "initial": large_initial, "final": large_final,
            "fields": fields_name,
        },
        "limitations": [
            "characteristic boundary is linearized Euler/acoustic, not nonlinear NSCBC; "
            "no measured reflection coefficient yet",
            "boundary comparison is a short sensitivity run and does not establish lower "
            "physical reflection",
            "radial inflow is measured from the evolving velocity field; no artificial "
            "radial forcing was added",
            "temperature-velocity covariance and vorticity-stretching diagnostics are "
            "correlations/terms, not causal proof",
            "the seed, atmosphere, transport values, and domain remain assumed and are "
            "not observationally calibrated",
            "no terrain, roughness closure, moisture, phase changes, radiation, Coriolis, "
            "or cloud microphysics",
        ],
    }
    write_json(out_dir / "dynamics_studies.json", report, allow_nan=True)
    return {"artifacts": ["dynamics_studies.json", fields_name],
            "incoming_characteristic_linf_ms":
                characteristic_check["incoming_characteristic_linf_ms"],
            "large_grid": large_grid}


def task_boussinesq_studies(cfg: dict) -> dict:
    """Boussinesq branch: grid and time-step sensitivity studies."""
    out_dir: Path = cfg["out_dir"]
    base = {"grid": 16, "re": 400.0, "prandtl": 0.71, "n2": 0.25, "dt": 0.001,
            "radial_inflow": 0.04, "updraft": 0.12, "seed": 424242,
            "circulation_scale": 0.035, "tornado_seed": 1.0}
    spatial = run_grid_convergence(base, grids=(8, 16, 24, 32), steps=20)
    temporal = run_timestep_convergence(base, dts=(0.002, 0.001, 0.0005), steps=20)
    payload = {"source": "parameters and initial fields defined in this archive; "
                         "no external observations",
               "spatial_sensitivity": spatial, "timestep_sensitivity": temporal}
    write_json(out_dir / "boussinesq_sensitivity.json", payload)
    for name, study in (("boussinesq_grid_sensitivity.csv", spatial),
                        ("boussinesq_dt_sensitivity.csv", temporal)):
        write_csv_rows(out_dir / name, study["results"])
    return {"artifacts": ["boussinesq_sensitivity.json",
                          "boussinesq_grid_sensitivity.csv",
                          "boussinesq_dt_sensitivity.csv"],
            "spatial_cases": len(spatial["results"]),
            "temporal_cases": len(temporal["results"])}


def task_compressible_studies(cfg: dict) -> dict:
    """Compressible branch: DNS/LES pair and resolution/time-step studies."""
    out_dir: Path = cfg["out_dir"]
    base = {"dt": 2e-4, "steps": 10, "reynolds": 400.0, "prandtl": 0.71, "gamma": 1.4,
            "rho_stratification": 0.05, "gravity_z": -0.1, "radial_inflow": 0.04,
            "updraft": 0.12}
    results = {
        "dns_les_pair": run_dns_les_pair({**base, "grid": 16}, final_time=0.002),
        "resolution": run_resolution_study(base, grids=(8, 16, 24, 32), final_time=0.002),
        "timestep": run_timestep_study({**base, "grid": 16}, dts=(2e-4, 1e-4, 5e-5),
                                       final_time=0.002),
    }
    write_json(out_dir / "compressible_studies.json", results)
    write_csv_rows(out_dir / "compressible_resolution.csv",
                   results["resolution"]["results"])
    write_csv_rows(out_dir / "compressible_timestep.csv",
                   results["timestep"]["results"])
    return {"artifacts": ["compressible_studies.json",
                          "compressible_resolution.csv", "compressible_timestep.csv"],
            "resolution_cases": len(results["resolution"]["results"])}


def task_les_studies(cfg: dict) -> dict:
    """LES on/off comparison and LES grid/time-step sensitivity."""
    out_dir: Path = cfg["out_dir"]
    base = {"grid": 16, "re": 400.0, "prandtl": 0.71, "n2": 0.25, "dt": 0.0005,
            "steps": 40, "radial_inflow": 0.04, "updraft": 0.12, "seed": 424242,
            "circulation_scale": 0.035, "tornado_seed": 1.0, "smagorinsky_cs": 0.16,
            "turbulent_prandtl": 0.7}
    comparison = {}
    for enabled in (False, True):
        cfg_les = {**base, "les_enabled": enabled}
        sim = BoussinesqTornadoSimulation(cfg_les)
        sim.step(base["steps"])
        comparison["les_on" if enabled else "les_off"] = {
            "config": cfg_les, "initial": sim.history[0], "final": sim.history[-1]}
    les_base = {**base, "les_enabled": True}
    spatial = run_grid_convergence(les_base, grids=(8, 16, 24, 32), steps=20)
    temporal = run_timestep_convergence(les_base, dts=(0.001, 0.0005, 0.00025), steps=20)
    payload = {
        "provenance": "All parameters and initial fields are defined by this archive; "
                      "no external observations or empirical calibration.",
        "model": "dimensionless periodic Boussinesq with constant-Cs Smagorinsky LES closure",
        "les_on_off_comparison": comparison,
        "les_spatial_sensitivity": spatial,
        "les_timestep_sensitivity": temporal,
        "interpretation": [
            "The SGS momentum term has non-positive resolved kinetic-energy production "
            "in the tested periodic run.",
            "The time-step comparison is close for the selected short-time metrics.",
            "The spatial comparison remains resolution-sensitive, especially for "
            "enstrophy and maximum vorticity; spatial convergence is not established.",
            "This remains a dimensionless idealized model, not an empirically calibrated "
            "atmospheric tornado simulation."]}
    write_json(out_dir / "les_studies.json", payload)
    for name, study in (("les_grid_sensitivity.csv", spatial),
                        ("les_dt_sensitivity.csv", temporal)):
        write_csv_rows(out_dir / name, study["results"])
    return {"artifacts": ["les_studies.json", "les_grid_sensitivity.csv",
                          "les_dt_sensitivity.csv"],
            "spatial_cases": len(spatial["results"])}

# ---------------------------------------------------------------------------
# Observation coupling: Moore-2013 unified case (R1-R4)
# ---------------------------------------------------------------------------
def _sounding_ensemble() -> dict:
    """12 vs 18 UTC observed profiles: surface state and anomaly statistics."""
    profiles = {utc: load_sounding(utc) for utc in (UTC_12, UTC_18)}
    grid = np.linspace(0.0, 3000.0, 101)
    temps = {utc: np.interp(grid, p["height_agl_m"], p["temperature_k"])
             for utc, p in profiles.items()}
    rms_diff = _finite(np.sqrt(np.mean((temps[UTC_12] - temps[UTC_18]) ** 2)))
    out: dict = {"grid_range_m": [0.0, 3000.0], "profiles": {}}
    for utc, prof in profiles.items():
        meta = prof["meta"]
        out["profiles"][utc] = {
            "n_levels": meta["n_levels"],
            "height_max_m": meta["height_max_m"],
            "surface_pressure_pa": _finite(meta["surface_pressure_pa"]),
            "surface_temperature_k": _finite(meta["surface_temperature_k"]),
            "temperature_at_1000m_k": _finite(float(np.interp(
                1000.0, prof["height_agl_m"], prof["temperature_k"]))),
            "temperature_at_2000m_k": _finite(float(np.interp(
                2000.0, prof["height_agl_m"], prof["temperature_k"]))),
            "temperature_at_3000m_k": _finite(float(np.interp(
                3000.0, prof["height_agl_m"], prof["temperature_k"]))),
            "density_surface_kg_m3": _finite(meta["surface_pressure_pa"]
                                             / (287.05 * meta["surface_temperature_k"])),
        }
    out["temperature_rms_difference_0_3km_k"] = rms_diff
    out["note"] = "both profiles initialize the same solver as alternative reference " \
                  "states (R1 ensemble)"
    return out


def _cross_branch_invariants(spectral_steps: int, atmospheric_steps: int) -> dict:
    """Run all four physics branches and tabulate the common invariant set.

    The invariants are the Boussinesq diagnostics family transferred to SI
    units in atmospheric_fv.py (plan item В): kinetic energy, enstrophy, peak
    vorticity, viscous/SGS dissipation and divergence.  Branches are compared
    on their own terms (dimensionless vs SI); the table documents both so
    nothing is silently rescaled.
    """
    runs = []
    for mode in ("control", "gyre"):
        sim = TornadoSimulation({"grid": 16, "mode": mode})
        for _ in range(int(spectral_steps)):  # step() caps at 30; exact count here
            sim.step_once()
        last = sim.history[-1]
        runs.append({
            "branch": f"ns_{mode}", "units": "dimensionless", "grid": "16^3",
            "time": _finite(last["time"]), "kinetic_energy": _finite(last["energy"]),
            "enstrophy": _finite(last["enstrophy"]),
            "vorticity_max": _finite(last["vorticity_max"]),
            "viscous_dissipation": _finite(last["dissipation"]), "sgs_dissipation": 0.0,
            "vortex_stretching_mean": None,
            "divergence_max": _finite(last["divergence_max"]),
        })
    sim = BoussinesqTornadoSimulation({"grid": 16, "steps": 0})
    sim.step(spectral_steps)
    last = sim.history[-1]
    runs.append({
        "branch": "boussinesq", "units": "dimensionless", "grid": "16^3",
        "time": _finite(last["time"]), "kinetic_energy": _finite(last["kinetic_energy"]),
        "enstrophy": _finite(last["enstrophy"]),
        "vorticity_max": _finite(last["vorticity_max"]),
        "viscous_dissipation": _finite(last["viscous_dissipation"]),
        "sgs_dissipation": _finite(last["sgs_kinetic_dissipation"]),
        "vortex_stretching_mean": _finite(last["vortex_stretching_mean"]),
        "divergence_max": _finite(last["divergence_max"]),
    })
    sim = CompressibleTornadoSimulation({"grid": 16, "steps": 0})
    sim.step(spectral_steps)
    last = sim.history[-1]
    runs.append({
        "branch": "compressible", "units": "dimensionless", "grid": "16^3",
        "time": _finite(last["time"]), "kinetic_energy": _finite(last["kinetic_energy"]),
        "enstrophy": _finite(last["enstrophy"]),
        "vorticity_max": _finite(last["vorticity_max"]),
        "viscous_dissipation": _finite(last["viscous_dissipation"]), "sgs_dissipation": 0.0,
        "vortex_stretching_mean": None, "divergence_max": _finite(last["divergence_rms"]),
    })
    sim = AtmosphericFiniteVolume({"nx": 24, "ny": 24, "nz": 24, "les_enabled": True})
    for _ in range(atmospheric_steps):
        sim.step_once()
    last = sim.history[-1]
    runs.append({
        "branch": "atmospheric_fv", "units": "SI", "grid": "24^3",
        "time": _finite(last["time_s"]),
        "kinetic_energy": _finite(last["kinetic_energy_density_j_m3"]),
        "enstrophy": _finite(last["enstrophy_s2"]),
        "vorticity_max": _finite(last["vorticity_max_s1"]),
        "viscous_dissipation": _finite(last["viscous_dissipation_w_m3"]),
        "sgs_dissipation": _finite(last["sgs_dissipation_w_m3"]),
        "vortex_stretching_mean": _finite(last["vortex_stretching_mean_s2"]),
        "divergence_max": _finite(last["divergence_rms_s1"]),
    })
    return {
        "study": "cross-branch invariant tabulation; branches keep their own "
                 "nondimensionalization (ns/boussinesq/compressible dimensionless, "
                 "atmospheric_fv SI) - this table documents the same invariant family "
                 "across the unified core, not a rescaled comparison",
        "spectral_steps": int(spectral_steps),
        "atmospheric_steps": int(atmospheric_steps),
        "runs": runs,
    }


def _run_moore_case(label: str, grid: int, steps: int, les: bool,
                    sounding: bool, rotation: bool) -> dict:
    """One Moore coupled-case run; returns the protocol block (and the sim)."""
    config: dict = {"nx": grid, "ny": grid, "nz": grid,
                    "les_enabled": bool(les), "rotation": bool(rotation)}
    if sounding:
        config.update({"sounding_csv": str(SOUNDING_CSV), "sounding_utc": UTC_12})
    if rotation:
        config["coriolis_f_s1"] = moore_coriolis_f_s1()
    started = time.time()
    sim = AtmosphericFiniteVolume(config)
    dt_sum = 0.0
    for _ in range(int(steps)):
        record = sim.step_once()
        dt_sum += record["dt_s"]
    wall = time.time() - started
    final = sim.history[-1]

    def _final_value(value: Any) -> Any:
        # bool is a subclass of int: keep flags as booleans, coerce real numbers.
        if isinstance(value, bool) or not isinstance(value, (int, float)):
            return value
        return _finite(value)

    return {
        "case": label,
        "config": dict(sim.config),
        "wall_seconds": _finite(wall),
        "steps": int(steps),
        "mean_dt_s": _finite(dt_sum / max(int(steps), 1)),
        "final_time_s": _finite(sim.time),
        "final": {key: _final_value(value) for key, value in final.items()},
        "history": sim.history,
        "_sim": sim,
    }


def task_unified_moore(cfg: dict) -> dict:
    """Unified Moore-2013 case: invariants, coupled cases, radar pairs.

    The step default (500) reproduces the committed protocol documented in
    the per-code READMEs under tasks/.
    """
    out_dir: Path = cfg["out_dir"]
    grid = int(cfg.get("grid", 32))
    steps = int(cfg.get("steps", 500))
    spectral_steps = int(cfg.get("spectral_steps", 40))
    atmospheric_steps = int(cfg.get("atmospheric_steps", 30))
    les = not cfg.get("no_les", False)
    with_radar = not cfg.get("no_radar", False)
    f_coriolis = moore_coriolis_f_s1()

    invariants = _cross_branch_invariants(spectral_steps, atmospheric_steps)
    invariants["sounding_ensemble"] = _sounding_ensemble()
    invariants_path = write_json(out_dir / "unified_invariants.json", invariants)

    cases = [
        _run_moore_case("moore_sounding_rotation", grid, steps, les,
                        sounding=True, rotation=True),
        _run_moore_case("isothermal_control", grid, steps, les,
                        sounding=False, rotation=False),
    ]
    moore_block: dict = {
        "study": "Unified Moore case: observed OUN 12 UTC reference state with "
                 "planetary Coriolis at the SPC track latitude, against the isothermal "
                 "non-rotating control. Scheme-level coupled experiment; not a validation "
                 "against the radar (see pair protocol).",
        "coriolis_f_s1": _finite(f_coriolis),
        "coriolis_latitude_deg": MOORE_MEAN_LATITUDE_DEG,
        "omega_earth_rad_s": OMEGA_EARTH_RAD_S,
        "cases": [],
    }
    field_paths: dict = {}
    for case in cases:
        sim: AtmosphericFiniteVolume = case.pop("_sim")
        field_path = out_dir / f"unified_moore_{case['case']}_fields.npz"
        sim.export_fields(field_path)
        field_paths[case["case"]] = field_path
        moore_block["cases"].append(case)
    moore_path = write_json(out_dir / "unified_moore.json", moore_block)

    pairs_name = None
    pairs_path = None
    if with_radar:
        radar = load_radar_volume()
        track = spc_track()
        anchored = observed_tornado_couplets(radar, track, sweep=1)
        global_extrema = observed_velocity_couplet(radar, sweep=1)
        model_ref = model_vortex_reference(field_paths["moore_sounding_rotation"])
        protocol = comparability_pairs(anchored, model_ref)
        protocol["observed_reference"] = {
            "tornado_couplets_track_anchored": anchored,
            "global_extrema_couplets": global_extrema,
            "spc_track": track,
        }
        protocol["model_reference_case"] = "moore_sounding_rotation"
        pairs_path = write_json(out_dir / "unified_radar_pairs.json", protocol)
        pairs_name = pairs_path.name

    return {"artifacts": ["unified_invariants.json", "unified_moore.json",
                          "unified_moore_moore_sounding_rotation_fields.npz",
                          "unified_moore_isothermal_control_fields.npz",
                          pairs_name] if pairs_name else
            ["unified_invariants.json", "unified_moore.json",
             "unified_moore_moore_sounding_rotation_fields.npz",
             "unified_moore_isothermal_control_fields.npz"],
            "grid": grid, "steps": steps,
            "coriolis_f_s1": _finite(f_coriolis),
            "final_vorticity": {c["case"]: c["final"]["vorticity_max_s1"]
                                for c in moore_block["cases"]},
            "paths": {"invariants": str(invariants_path), "moore": str(moore_path),
                      "radar_pairs": str(pairs_path) if pairs_name else None,
                      "fields": {name: str(path)
                                 for name, path in field_paths.items()}}}


def task_r2_r3(cfg: dict) -> dict:
    """R2+R3: moving-frame seed, coupled moist run, forward operator, flips."""
    out_dir: Path = cfg["out_dir"]
    grid = int(cfg.get("grid", 24))
    steps = int(cfg.get("steps", 24))
    les = not cfg.get("no_les", False)

    timing = load_track_timing()
    pairs_path = _handoff(out_dir, "unified_radar_pairs.json")
    pairs_json = load_committed_couplets(pairs_path)
    couplet = pairs_json["observed_reference"]["tornado_couplets_track_anchored"]
    radar = load_radar_volume()
    track = spc_track()
    alignment = time_alignment(timing, radar)
    frame = frame_velocity_vector(timing)
    bound = radar_bound_velocity_scale(couplet)
    coriolis_f = moore_coriolis_f_s1()

    z_grid = np.linspace(0.0, 3000.0, 61)
    wind_profile = storm_relative_wind_profile(SOUNDING_CSV, UTC_12, frame, z_grid)
    config = build_seed_config(timing, alignment, frame, couplet, bound,
                               SOUNDING_CSV, UTC_12, coriolis_f,
                               grid=grid, les=les)

    r2 = seed_protocol(timing, alignment, frame, couplet, bound, wind_profile, config)
    r2["inputs"]["radar_pairs"] = str(pairs_path.relative_to(_REPO))
    r2_path = write_json(out_dir / "r2_seed.json", _clean(r2))

    started = time.time()
    sim = MoistAtmosphericFiniteVolume(config)
    for _ in range(steps):
        sim.step_once()
    wall = time.time() - started
    fields_path = out_dir / "r2_moore_moist_fields.npz"
    sim.export_fields(fields_path)
    r2["run"] = {
        "steps": steps, "grid": grid, "wall_seconds": _finite(wall),
        "final_time_s": _finite(sim.time),
        "final_diagnostics": _clean(sim.history[-1]),
        "fields_npz": str(fields_path),
    }
    write_json(r2_path, _clean(r2))

    with np.load(fields_path, allow_pickle=False) as data:
        fields = {key: data[key] for key in data.files}
    model_forward = forward_operate_fields(fields, radar, sweep=1, track=track,
                                           origin_deg=r2["frame_origin_deg"],
                                           bearing_deg=frame["bearing_deg"],
                                           sounding_csv=SOUNDING_CSV)
    observed_grid = observed_common_grid(radar, sweep=1)
    dx = float(fields["x"][1] - fields["x"][0])
    protocol = comparability_pairs_v2(couplet, observed_grid, model_forward, model_dx_m=dx)
    protocol["observed_reference"] = {
        "tornado_couplets_track_anchored": _clean(couplet),
        "spc_track": _clean(track),
        "common_grid_operators": observed_grid["fields"] is not None,
    }
    protocol["model_reference_case"] = "r2_moore_moist"
    protocol["model_fields"] = str(fields_path)
    protocol["run"] = r2["run"]

    if out_dir == DATA:
        r3_dir = _REPO / "empirical" / "data" / "curated"
        r3_path = write_json(r3_dir / "r3_comparison.json", _clean(protocol))
        # Keep the descriptive manifest intact and attach the coupled-pair block.
        manifest_path = r3_dir / "comparison_manifest.json"
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
        manifest["coupled_pairs"] = {
            "status": "comparability earned per pair through the R3 forward operator",
            "protocol_reference": "empirical/data/curated/r3_comparison.json",
            "pairs": protocol["pairs"],
        }
        write_json(manifest_path, manifest)
        r3_name = "empirical/data/curated/r3_comparison.json"
    else:
        r3_path = write_json(out_dir / "r3_comparison.json", _clean(protocol))
        r3_name = r3_path.name

    flipped = [p["pair_id"] for p in protocol["pairs"] if p["comparable"]]
    return {"artifacts": ["r2_seed.json", "r2_moore_moist_fields.npz",
                          r3_name],
            "grid": grid, "steps": steps, "wall_seconds": _finite(wall),
            "flipped_pairs": flipped}


def task_radial_fit(cfg: dict) -> dict:
    """Radial fit: Doppler snapshot -> generalized profile -> Delta p -> R_funnel -> EF catalog.

    One task that closes the gap between the hard Rankine ansatz (alpha=beta=1)
    and a profile fitted from the observed radial-velocity field, with the
    cyclostrophic integral, a condensation closure for R_funnel and a
    comparison against the SPC EF catalogue.
    """
    out_dir: Path = cfg["out_dir"]
    sweep = int(cfg.get("sweep", 1))

    radar = load_radar_volume()
    track = spc_track()
    sounding = load_sounding(UTC_12)

    # 1. Full polar field V_r(r, phi) on the common grid.
    observed_grid = observed_common_grid(radar, sweep=sweep)
    V_r = observed_grid["fields"]["v_r"]
    az = radar[f"sweep{sweep}_azimuth_deg"]
    rng = radar["range_m"]

    anchored = observed_tornado_couplets(radar, track, sweep=sweep)
    cr = float(np.mean(anchored["couplet_range_m"]))
    ca = float(np.mean(anchored["couplet_azimuth_deg"]))

    # 2. Fit generalized profile.
    from radial_fit import (  # noqa: E402
        condensation_funnel_radius,
        cyclostrophic_integral,
        ef_catalog_comparison,
        fit_profile_from_snapshot,
        generalized_profile,
        surface_dewpoint_k_from_csv,
    )

    fit = fit_profile_from_snapshot(V_r, rng, az, center_range_m=cr, center_azimuth_deg=ca)
    alpha = float(fit["alpha"])
    beta = float(fit["beta"])
    V_m = float(fit["V_m_ms"])
    R_m = float(fit["R_m_m"])

    # 3. Cyclostrophic pressure from the fit (not from Rankine).
    rho = float(sounding["meta"]["surface_pressure_pa"]) / (
        287.05 * float(sounding["meta"]["surface_temperature_k"])
    )
    I0 = cyclostrophic_integral(0.0, alpha, beta)
    I1 = cyclostrophic_integral(1.0, alpha, beta)
    dp_center = rho * V_m * V_m * I0
    dp_rm = rho * V_m * V_m * I1

    # 4. Condensation closure -> R_funnel (metres), using the surface dewpoint.
    dewpoint_k = surface_dewpoint_k_from_csv(SOUNDING_CSV, UTC_12)
    r_funnel = condensation_funnel_radius(
        dp_center, sounding, alpha=alpha, beta=beta, R_m_m=R_m, dewpoint_k=dewpoint_k,
    )
    phi_ratio_observed = float(r_funnel / max(R_m, 1e-12))

    # 5. EF catalogue comparison.
    ef_stats = ef_catalog_comparison()

    # 6. Generalized profile samples for the artifact.
    r_samples = np.linspace(0.0, max(5.0 * R_m, 1.0), 201)
    profile_samples = generalized_profile(r_samples, V_m, R_m, alpha, beta)

    result = {
        "fit": fit,
        "rho_surface_kg_m3": _finite(rho),
        "I0_integral": _finite(I0),
        "I1_integral": _finite(I1),
        "dp_center_pa": _finite(dp_center),
        "dp_at_rm_pa": _finite(dp_rm),
        "dewpoint_surface_k": _finite(dewpoint_k),
        "r_funnel_m": _finite(float(r_funnel)),
        "phi_ratio_observed": _finite(phi_ratio_observed),
        "phi_ratio_ansatz": 1.618033988749895,
        "ef_stats": ef_stats,
        "profile_samples": {
            "r_m": [float(v) for v in r_samples[::10]],
            "V_ms": [float(v) for v in np.asarray(profile_samples)[::10]],
        },
        "interpretation": "fit from the observed polar field; phi ratio is an output, not an ansatz",
        "caveats": [
            "V_r is beam-projected and Nyquist-folded; the envelope fit is a proxy",
            "condensation closure uses the surface dewpoint only; for this fit the "
            "pressure deficit is far below the moisture deficit, so R_funnel collapses "
            "to the core (phi ratio 0) - a proper treatment needs cloud-base height",
            "F/EF ratings are damage-based, not direct wind measurements",
        ],
    }
    write_json(out_dir / "radial_fit.json", _clean(result))

    return {
        "artifacts": ["radial_fit.json"],
        "V_m_ms": _finite(V_m),
        "R_m_m": _finite(R_m),
        "alpha": _finite(alpha),
        "beta": _finite(beta),
        "dp_center_pa": _finite(dp_center),
        "dp_at_rm_pa": _finite(dp_rm),
        "r_funnel_m": _finite(float(r_funnel)),
        "phi_ratio_observed": _finite(phi_ratio_observed),
        "ef_spearman_rho": ef_stats.get("spearman_rho_rating_vs_lambda_r"),
    }

def task_r4_harness(cfg: dict) -> dict:
    """R4: convergence and sensitivity policy for the coupled configuration."""
    out_dir: Path = cfg["out_dir"]
    cache_dir = out_dir / "r4_cache"
    if not cache_dir.exists() and out_dir == DATA:
        moved = _TASKS / "vortex_grid_lab" / "results" / "r4_cache"
        if moved.exists():
            cache_dir = moved
    ladder = [int(x) for x in cfg.get("ladder", "24,32").split(",")]
    steps = int(cfg.get("steps", 12))
    dt_factors = [float(x) for x in cfg.get("dt_factors", "1.0,0.5").split(",")]
    use_cache = not cfg.get("no_cache", False)
    pairs_path = _handoff(out_dir, "unified_radar_pairs.json")

    def coupled_config(grid: int, velocity_scale_factor: float = 1.0,
                       rotation: bool = True) -> dict:
        timing = load_track_timing()
        couplet = load_committed_couplets(pairs_path)["observed_reference"][
            "tornado_couplets_track_anchored"]
        volume = load_radar_volume()
        radar = {"volume_start_utc": str(volume["volume_start_utc"]),
                 "volume_end_utc": str(volume["volume_end_utc"])}
        alignment = time_alignment(timing, radar)
        frame = frame_velocity_vector(timing)
        bound = radar_bound_velocity_scale(couplet)
        config = build_seed_config(timing, alignment, frame, couplet, bound,
                                   SOUNDING_CSV, UTC_12, moore_coriolis_f_s1(),
                                   grid=grid, les=True)
        config["velocity_scale_ms"] *= velocity_scale_factor
        if not rotation:
            config["rotation"] = False
            config["coriolis_f_s1"] = 0.0
        return config

    def run_case(tag: str, config: dict, steps_: int, dt_factor: float = 1.0) -> dict:
        cache_path = cache_dir / f"{tag}.json"
        if use_cache and cache_path.exists():
            return json.loads(cache_path.read_text(encoding="utf-8"))
        started = time.time()
        sim = MoistAtmosphericFiniteVolume(config)
        dt = sim.stable_dt() * dt_factor
        steps_eff = max(int(round(steps_ / dt_factor)), 2) if dt_factor > 0 else int(steps_)
        for _ in range(steps_eff):
            sim.step_once(dt)
        wall = time.time() - started
        final = sim.history[-1]
        summary = {
            "tag": tag,
            "config": {k: v for k, v in sim.config.items()},
            "steps": steps_eff, "dt_factor": dt_factor,
            "dt_base_s": sim.stable_dt(), "mean_dt_s": dt,
            "final_time_s": final["time_s"], "wall_seconds": wall,
            "metrics": {
                "enstrophy_s2": final["enstrophy_s2"],
                "vorticity_max_s1": final["vorticity_max_s1"],
                "speed_max_ms": final["speed_max_ms"],
                "radial_velocity_mean_ms": final["radial_velocity_mean_ms"],
                "viscous_dissipation_w_m3": final["viscous_dissipation_w_m3"],
                "sgs_dissipation_w_m3": final["sgs_dissipation_w_m3"],
                "surface_mixing_ratio_g_kg": final.get("surface_mixing_ratio_g_kg"),
                "column_water_vapour_kg_m2": final.get("column_water_vapour_kg_m2"),
            },
        }
        write_json(cache_path, summary)
        return summary

    def resolution_pair(coarse: float, fine: float) -> dict:
        if not fine or not np.isfinite(fine) or abs(fine) < 1e-30:
            return {"relative_difference_percent": None}
        eps = (coarse - fine) / fine
        return {"relative_difference_percent": 100.0 * eps}

    def resolution_table(runs: list) -> list:
        rows = []
        for a, b in zip(runs[:-1], runs[1:]):
            for metric, value in a["metrics"].items():
                fine_v = b["metrics"].get(metric)
                if fine_v is None:
                    continue
                g = resolution_pair(value, fine_v)
                rows.append({"pair": f"{a['config']['nx']}^3 -> {b['config']['nx']}^3",
                             "metric": metric, "coarse": value, "fine": fine_v, **g})
        return rows

    result: dict = {
        "block": "r4_harness",
        "study": "convergence and sensitivity policy for the coupled Moore "
                 "configuration (R2 seed: sounding + Coriolis + moisture + "
                 "storm-relative wind)",
        "design": {"grid_ladder": ladder, "steps_per_run": steps,
                   "dt_factors": dt_factors, "seed_ensemble": [-0.10, +0.10],
                   "coriolis_control": True},
        "interpretation": "sensitivity/resolution-difference report with raw relative "
                          "differences; NOT a convergence proof (the ladder is too "
                          "short to claim one)",
        "runs": {},
    }
    ladder_runs = []
    for n in ladder:
        run = run_case(f"grid_{n}", coupled_config(n), steps)
        ladder_runs.append(run)
        result["runs"][f"grid_{n}"] = run
    result["resolution_table"] = resolution_table(ladder_runs)

    finest = ladder[-1]
    for factor in dt_factors:
        if abs(factor - 1.0) < 1e-12:
            continue
        tag = f"dt_{finest}_x{factor}"
        result["runs"][tag] = run_case(tag, coupled_config(finest), steps,
                                       dt_factor=factor)
    fine_ref = result["runs"][f"grid_{finest}"]
    dt_rows = []
    for factor in dt_factors:
        if abs(factor - 1.0) < 1e-12:
            continue
        run = result["runs"][f"dt_{finest}_x{factor}"]
        for metric, value in fine_ref["metrics"].items():
            other = run["metrics"].get(metric)
            if value is None or other is None:
                continue
            eps = (other - value) / value if abs(value) > 1e-30 else None
            dt_rows.append({"pair": f"dt x{1.0} -> x{factor}", "metric": metric,
                            "relative_difference_percent":
                            100.0 * eps if eps is not None else None})
    result["dt_refinement_table"] = dt_rows

    seed_tags = {}
    for factor in (0.9, 1.1):
        tag = f"seed_{finest}_{factor:+.2f}".replace(".", "p") \
            .replace("+", "plus").replace("-", "minus")
        seed_tags[factor] = tag
        result["runs"][tag] = run_case(
            tag, coupled_config(finest, velocity_scale_factor=factor), steps)
    ens_rows = []
    base = result["runs"][f"grid_{finest}"]
    for factor in (0.9, 1.1):
        run = result["runs"][seed_tags[factor]]
        for metric, value in base["metrics"].items():
            other = run["metrics"].get(metric)
            if value is None or other is None or abs(value) < 1e-30:
                continue
            ens_rows.append({"pair": f"seed x1.00 -> x{factor:.2f}", "metric": metric,
                             "relative_difference_percent": 100.0 * (other - value) / value})
    result["seed_ensemble_table"] = ens_rows

    result["runs"][f"norot_{finest}"] = run_case(
        f"norot_{finest}", coupled_config(finest, rotation=False), steps)
    cor_rows = []
    for metric, value in base["metrics"].items():
        other = result["runs"][f"norot_{finest}"]["metrics"].get(metric)
        if value is None or other is None or abs(value) < 1e-30:
            continue
        cor_rows.append({"pair": "Coriolis on -> off", "metric": metric,
                         "relative_difference_percent": 100.0 * (other - value) / value})
    result["coriolis_table"] = cor_rows

    result["limitations"] = [
        "short-horizon sensitivity differences, not a convergence proof",
        "raw relative differences between ladder pairs; monotonicity across the full "
        "ROADMAP ladder (48, 64, 96) is required before any convergence claim",
        "the coupled configuration is the R2 seed: results inherit its documented "
        "approximations (moisture operator splitting, upwind tracers, phi-seed choice)",
    ]
    write_json(out_dir / "r4_sensitivity.json", result)
    return {"artifacts": ["r4_sensitivity.json"],
            "ladder": ladder, "runs": sorted(result["runs"].keys())}


# ---------------------------------------------------------------------------
# Derived functions and lattice
# ---------------------------------------------------------------------------
def task_full_functions(cfg: dict) -> dict:
    """Full derived-function suite on the committed coupled-case snapshot."""
    out_dir: Path = cfg["out_dir"]
    fields_path = Path(cfg.get("fields", str(_handoff(out_dir, "r2_moore_moist_fields.npz"))))
    nu = float(cfg.get("nu", 0.0))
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
                           nu_vorticity=nu)
    scalars = suite["scalars"]
    out_fields = suite["fields"]
    for label, prof in profiles.items():
        srh = storm_relative_helicity(prof["wind"]["height_agl_m"],
                                      prof["wind"]["u_ms"], prof["wind"]["v_ms"],
                                      frame_ms[0], frame_ms[1])
        scalars[f"srh_{label}"] = srh
        scalars[f"reported_indices_{label}"] = prof["indices"]
        scalars[f"theta_e_lapse_{label}"] = theta_e_lapse_rate(
            prof["moisture"]["height_agl_m"], prof["moisture"]["theta_e_k"])
    scalars["provenance"] = {
        "source_fields": str(fields_path.relative_to(_REPO)),
        "source_time_s": float(snap["time_s"]),
        "sounding_csv": str(SOUNDING_CSV.relative_to(_REPO)),
        "storm_motion_east_ms": frame_ms[0],
        "storm_motion_north_ms": frame_ms[1],
        "storm_speed_ms": fr["speed_ms"],
        "storm_bearing_deg": fr["bearing_deg"],
        "nu_vorticity_m2_s": nu,
        "modules": ["operators.py", "full_functions.py"],
        "note": "all quantities derived from the committed coupled-case snapshot "
                "and the curated observations; no new solver runs were needed",
    }
    out_npz = out_dir / "full_functions.npz"
    out_json = out_dir / "full_functions.json"
    np.savez_compressed(out_npz, **{k: np.asarray(v) for k, v in out_fields.items()})
    write_json(out_json, scalars, sort_keys=True)
    pp = scalars["pressure_perturbation"]
    return {"artifacts": ["full_functions.json", "full_functions.npz"],
            "wz_max_s1": _finite(scalars["wz_max_s1"]),
            "p_prime_min_pa": _finite(pp["p_prime_min_pa"]),
            "p_prime_max_pa": _finite(pp["p_prime_max_pa"]),
            "column_water_vapour_kg_m2": _finite(scalars["column_water_vapour_kg_m2"]),
            "srh_utc18_m2_s2": _finite(scalars["srh_utc18"]["srh_m2_s2"])}


def task_lattice(cfg: dict) -> dict:
    """Lattice matrix of the RHS on the closed box + directional FD check."""
    out_dir: Path = cfg["out_dir"]
    n = int(cfg.get("grid", 8))
    cfg_sim = {"nx": n, "ny": n, "nz": n,
               "sounding_csv": str(SOUNDING_CSV), "sounding_utc": UTC_12,
               "moisture": True, "ambient_wind": True,
               "frame_velocity_east_ms": 9.108, "frame_velocity_north_ms": 2.789,
               "frame_bearing_deg": 72.974, "seed_cyclonic": True,
               "periodic_horizontal": True, "top_boundary": "moving_wall",
               "characteristic_boundaries": False, "les_enabled": False}
    sim = MoistAtmosphericFiniteVolume(cfg_sim)
    started = time.time()
    mat = LatticeMatrix(sim)
    A = mat.assemble()
    wall = time.time() - started
    rng = np.random.default_rng(0)
    dq = rng.standard_normal(sim.q.shape) * 1e-4
    dw = rng.standard_normal(sim.w_v.shape) * 1e-4
    check = mat.directional_check(dq, dw)
    result = {
        "block": "lattice",
        "status": "verified",
        "grid": [n, n, n],
        "matrix_shape": list(A.shape),
        "nonzeros": int(A.nnz),
        "assembly_seconds": wall,
        "directional_check": check,
        "fd_step": 1e-3,
        "scope": "closed-box lattice: periodic lateral, explicit wall fluxes top/bottom",
        "limitations": [
            "directional-check residual is the double-precision central-difference "
            "noise floor of the RHS (1e6-scale flux arithmetic), not a Jacobian error",
            "LES eddy viscosity is frozen at the state: the viscous block is exact "
            "for the molecular operator and a frozen-coefficient linearisation for SGS",
            "moving-wall viscous work with nonzero wall velocity and the viscous "
            "top face under a characteristic top boundary are not part of the matrix",
            "open characteristic lateral boundary is not part of this matrix",
        ],
    }
    write_json(out_dir / "lattice.json", result)
    return {"artifacts": ["lattice.json"], "grid": n,
            "matrix_shape": result["matrix_shape"], "nonzeros": result["nonzeros"],
            "directional_check_relative_error": check.get("relative_error"),
            "assembly_seconds": _finite(wall)}


def task_needle_ensemble(cfg: dict) -> dict:
    """Mixed vortex-needle ensemble scenarios."""
    out_dir: Path = cfg["out_dir"]
    cfg_needles = NeedleConfig(axial_count_per_class=int(cfg.get("count", 6)))
    scenarios = [
        ("balanced", {"filament": 1.0, "subvortex": 1.0, "kelvin": 1.0}),
        ("filament_dominant", {"filament": 1.8, "subvortex": 0.8, "kelvin": 0.7}),
        ("subvortex_dominant", {"filament": 0.8, "subvortex": 1.8, "kelvin": 0.7}),
        ("wave_dominant", {"filament": 0.8, "subvortex": 0.7, "kelvin": 1.8}),
    ]
    payload = {
        "block": "needle_ensemble",
        "title": "Mixed vortex-needle ensemble",
        "config": {
            "box_length": cfg_needles.box_length,
            "transverse_diameter": cfg_needles.transverse_diameter,
            "needle_length": cfg_needles.needle_length,
            "core_radius": cfg_needles.core_radius,
            "viscosity": cfg_needles.viscosity,
            "axial_count_per_class": cfg_needles.axial_count_per_class,
            "points_per_loop": cfg_needles.points_per_loop,
            "kelvin_points": cfg_needles.kelvin_points,
        },
        "scenarios": [needle_run_scenario(n, m, cfg_needles) for n, m in scenarios],
        "interpretation": "All scenarios contain all three classes; mix changes "
                          "relative circulation only.",
    }
    write_json(out_dir / "needle_ensemble.json", payload)
    return {"artifacts": ["needle_ensemble.json"],
            "scenarios": [name for name, _ in scenarios]}

# ---------------------------------------------------------------------------
# Needle antenna protocols
# ---------------------------------------------------------------------------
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


def _bias(sig_ap, sig_pt) -> dict:
    return {name: float(np.max(np.abs(sig_ap[name] - sig_pt[name])))
            for name in sig_ap}


def _needles_run_grid(n: int, cfg: dict, horizon: float | None) -> dict:
    """One needle rung: coupled run + aperture/point needle readout."""
    timing = load_track_timing()
    pairs_path = _handoff(Path(cfg["out_dir"]), "unified_radar_pairs.json")
    couplet = load_committed_couplets(pairs_path)["observed_reference"][
        "tornado_couplets_track_anchored"]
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
    aperture_meta = needles.aperture_meta(cfg.get("nr", 3), cfg.get("na", 6),
                                          cfg.get("nz", 4))
    dt0 = sim.stable_dt()
    steps = int(cfg.get("steps", 24))
    if horizon is not None:
        steps = max(1, int(round(horizon / dt0)))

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
    # sides); skipped above the memory guard grid or when the predicted
    # assembly memory does not fit the machine
    antenna = {"computed": False}
    G_keep = None
    predicted_gb = _assembly_predicted_gb(n)
    available_gb = _mem_available_gb()
    if n <= int(cfg.get("antenna_max_grid", 48)) and predicted_gb > 0.7 * available_gb:
        antenna = {"computed": False,
                   "skipped_reason": (
                       f"memory guard: predicted assembly peak ~{predicted_gb:.1f} GB "
                       f"vs {available_gb:.1f} GB available; the builder scales as "
                       "n^3 nnz and does not fit this machine")}
    elif n <= int(cfg.get("antenna_max_grid", 48)):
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
                       f"grid {n} exceeds the antenna memory guard "
                       f"{cfg.get('antenna_max_grid', 48)}: the lattice assembly scales "
                       "as n^3 nnz and does not fit the run machine's memory")}

    feedback = needles.feedback_force(wz1, gain=float(cfg.get("gain", 0.0)))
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
            "gain": float(cfg.get("gain", 0.0)),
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


def task_needles(cfg: dict) -> dict:
    """Needle antenna: single-grid protocol + aperture ladder (brick 2)."""
    out_dir: Path = cfg["out_dir"]
    pairs_path = _handoff(out_dir, "unified_radar_pairs.json")
    inputs = {
        "sounding": "empirical/data/curated/moore_soundings.csv",
        "radar_pairs": str(pairs_path.relative_to(_REPO)),
        "spc_track": "empirical/data/curated/moore_spc_whole_track.csv",
    }
    summary = {}

    # -- single grid (legacy v1 protocol, aperture added)
    rung = _needles_run_grid(int(cfg.get("grid", 24)), cfg, None)
    e = rung["entry"]
    result = {
        "block": "needles",
        "title": "Needle antenna lattice along the vortex trunk",
        "status": "diagnostic/anchoring layer (invented construct, documented)",
        "geometry": {
            "torus_thickness": "pi/1200",
            "torus_length": "pi/30",
            "radius_m": e["aperture_meta_entry"]["radius_m"],
            "length_m": e["aperture_meta_entry"]["length_m"],
            "count": int(round(2.0 * np.pi / (np.pi / 30.0))),
            "axis_xy_m": [0.0, 0.0],
            "aperture_note": "the aperture weight matrix W_ap is in the loop; "
                             "point readout kept for comparison",
        },
        "aperture": e.pop("aperture_meta_entry", None),
        "run": {
            "grid": int(cfg.get("grid", 24)),
            "steps": int(cfg.get("steps", 24)),
            "final_time_s": e["final_time_s"],
            "wall_seconds": e["wall_seconds"],
        },
        **{k: v for k, v in e.items()
           if k not in ("grid", "dx_m", "steps", "dt_first_s", "final_time_s",
                        "horizon_s", "wall_seconds")},
        "inputs": inputs,
    }
    write_json(out_dir / "needles.json", _clean(result))
    np.savez_compressed(out_dir / "needles.npz", **rung["arrays"])
    summary["single_grid"] = {
        "grid": e["grid"],
        "wander_m": [e["wander_m"]["start"], e["wander_m"]["end"]],
        "aperture_bias_wz_end": e["aperture_bias_max"]["end"]["wz"],
    }

    # -- aperture ladder (brick 2)
    grids = [int(g) for g in cfg.get("ladder", "48,96").split(",") if g.strip()]
    horizon = float(cfg.get("horizon", COMMITTED_HORIZON_S))
    ladder = {
        "block": "needles-ladder",
        "title": "Needle antenna aperture ladder " + " -> ".join(str(g) for g in grids),
        "status": "diagnostic/anchoring layer (invented construct, documented); "
                  "aperture weight matrix in the loop",
        "geometry": {
            "torus_thickness": "pi/1200",
            "torus_length": "pi/30",
            "count": int(round(2.0 * np.pi / (np.pi / 30.0))),
            "axis_xy_m": [0.0, 0.0],
        },
        "aperture": None,
        "horizon_s": horizon,
        "steps_rule": "steps = round(horizon / stable_dt) per grid",
        "grids": [],
        "notes": [
            "the aperture weight matrix integrates the repository's trilinear "
            "sampler over each needle's cylinder (radius pi/1200, length pi/30 of "
            "the torus); rows sum to 1, linear fields read exactly the axis value "
            "(verified in tests)",
            "the trunk reconstruction window stays grid-resolved (2*dx) and is "
            "independent of the aperture",
            "the antenna matrix G = H_state A H_state^T uses the aperture sampler "
            "on every grid where the lattice assembly fits the memory guard",
        ],
        "inputs": inputs,
    }
    arrays = {}
    for g in grids:
        rung = _needles_run_grid(g, cfg, horizon)
        if ladder["aperture"] is None:
            ladder["aperture"] = rung["entry"].pop("aperture_meta_entry", None)
        rung["entry"].pop("aperture_meta_entry", None)
        ladder["grids"].append(rung["entry"])
        arrays.update(rung["arrays"])
        e = rung["entry"]
        summary.setdefault("ladder", []).append(
            {"grid": e["grid"], "steps": e["steps"],
             "wander_m": [e["wander_m"]["start"], e["wander_m"]["end"]],
             "antenna_computed": e["antenna_matrix"]["computed"]})
    write_json(out_dir / "needle_ladder.json", _clean(ladder))
    np.savez_compressed(out_dir / "needle_ladder.npz", **arrays)
    return {"artifacts": ["needles.json", "needles.npz",
                          "needle_ladder.json", "needle_ladder.npz"],
            **summary}


def task_needle_coupling(cfg: dict) -> dict:
    """Divergence-free mixed-needle perturbations in atmospheric FV."""
    out_dir: Path = cfg["out_dir"]
    grid = int(cfg.get("grid", 24))
    steps = int(cfg.get("steps", 12))
    peak_ms = float(cfg.get("peak_perturbation_ms", 0.25))
    les = bool(cfg.get("les", False))
    SCENARIOS = {
        "mixed_balanced": (("filament", 1.0), ("subvortex", 1.0), ("kelvin", 1.0)),
        "filament_dominant": (("filament", 1.8), ("subvortex", 0.8), ("kelvin", 0.7)),
        "subvortex_dominant": (("filament", 0.8), ("subvortex", 1.8), ("kelvin", 0.7)),
        "wave_dominant": (("filament", 0.8), ("subvortex", 0.7), ("kelvin", 1.8)),
    }

    def coherence_diagnostics(sim):
        """Column-axis coherence from |vertical vorticity| on horizontal slices."""
        rho, u, p, T = sim.primitive()
        omega_z = (np.gradient(u[1], sim.dx, axis=0, edge_order=2)
                   - np.gradient(u[0], sim.dy, axis=1, edge_order=2))
        w = np.abs(omega_z)
        x2 = sim.x[:, None]
        y2 = sim.y[None, :]
        centers = []
        slices = []
        for k in range(w.shape[2]):
            wk = w[:, :, k]
            total = float(np.sum(wk))
            if total <= 1e-30:
                continue
            centers.append((float(np.sum(wk * x2) / total),
                            float(np.sum(wk * y2) / total)))
            slices.append(wk.ravel())
        if len(centers) < 2:
            return {"vortex_axis_offset_rms_m": 0.0,
                    "vertical_vorticity_overlap_mean": 0.0}
        centers = np.asarray(centers)
        jitter = centers - np.mean(centers, axis=0, keepdims=True)
        overlaps = []
        for a, b in zip(slices[:-1], slices[1:]):
            den = float(np.linalg.norm(a) * np.linalg.norm(b))
            overlaps.append(float(np.dot(a, b) / den) if den > 1e-30 else 0.0)
        return {"vortex_axis_offset_rms_m": float(np.sqrt(np.mean(
                    np.sum(jitter * jitter, axis=1)))),
                "vertical_vorticity_overlap_mean": float(np.mean(overlaps))}

    def collect_diagnostics(sim):
        d = sim.diagnostics()
        d.update(coherence_diagnostics(sim))
        return d

    def run_case(name, config, steps_, mix=None, peak=0.25):
        sim = AtmosphericFiniteVolume(dict(config))
        coupling = None
        injection = None
        if mix is not None:
            cc = CouplingConfig(mix=tuple(mix), peak_perturbation_ms=peak)
            delta, coupling = build_divergence_free_perturbation(sim, cc)
            injection = inject_perturbation(sim, delta)
        initial = collect_diagnostics(sim)
        history = [initial]
        for _ in range(steps_):
            sim.step_once()
            history.append(collect_diagnostics(sim))
        return {
            "name": name,
            "needle_coupling": coupling,
            "injection_energy": injection,
            "initial": initial,
            "final": history[-1],
            "history": history,
        }

    config = {"nx": grid, "ny": grid, "nz": grid, "les_enabled": les, "seed": 424242}
    if cfg.get("sounding_csv"):
        config["sounding_csv"] = cfg["sounding_csv"]
        config["sounding_utc"] = cfg.get("sounding_utc", "")
    baseline = run_case("control_no_needles", config, steps)
    cases = [run_case(name, config, steps, mix, peak_ms)
             for name, mix in SCENARIOS.items()]
    base = baseline["final"]
    comparisons = []
    keys = ("vorticity_max_s1", "enstrophy_s2", "kinetic_energy_density_j_m3",
            "radial_velocity_mean_ms", "divergence_rms_s1", "speed_max_ms",
            "vortex_axis_offset_rms_m", "vertical_vorticity_overlap_mean")
    for case in cases:
        row = {"scenario": case["name"]}
        for key in keys:
            a, b = base[key], case["final"][key]
            row[key] = {"control": a, "needles": b, "absolute_delta": b - a,
                        "relative_delta": (b - a) / max(abs(a), 1e-30)}
        comparisons.append(row)
    payload = {
        "block": "needle_coupling",
        "title": "Filtered divergence-free mixed-needle perturbations in atmospheric FV",
        "config": config, "steps": steps, "peak_perturbation_ms": peak_ms,
        "control": baseline, "needle_scenarios": cases,
        "paired_final_comparisons": comparisons,
        "interpretation": "Exploratory paired sensitivity experiment. Nominal needle "
                          "scales are sub-grid in the coupled mesh; the applied "
                          "perturbation is filtered. Differences are not evidence of "
                          "physical stabilization or observational validation.",
    }
    write_json(out_dir / "atmospheric_needle_comparison.json", payload)
    return {"artifacts": ["atmospheric_needle_comparison.json"],
            "grid": grid, "steps": steps,
            "peak_vorticity_deltas": {row["scenario"]:
                                      row["vorticity_max_s1"]["absolute_delta"]
                                      for row in comparisons}}


def _axis_xy_weights(sim) -> dict:
    """The repository sampler's (x, y) weights at the trunk axis (0, 0)."""
    idx, wts = _trilinear_weights(sim.x, sim.y, sim.z, 0.0, 0.0, float(sim.z[0]))
    nz = int(sim.config["nz"])
    ny = int(sim.config["ny"])
    acc: dict = {}
    for c, w in zip(idx, wts):
        kk = c % nz
        ij = (c - kk) // nz
        jj = ij % ny
        ii = ij // ny
        acc[(int(ii), int(jj))] = acc.get((int(ii), int(jj)), 0.0) + float(w)
    return acc


def _axial_column(field3d: np.ndarray, sim) -> np.ndarray:
    """The trunk-axis axial profile through the sampler's own (x, y) weights."""
    nz = int(sim.config["nz"])
    acc = _axis_xy_weights(sim)
    col = np.zeros(nz)
    for (ii, jj), w in acc.items():
        col += w * field3d[ii, jj, :]
    return col


def _vertical_vorticity(sim) -> np.ndarray:
    _, u, _, _ = sim.primitive()
    return (np.gradient(u[1], sim.dx, axis=0, edge_order=2)
            - np.gradient(u[0], sim.dy, axis=1, edge_order=2))


def _horizontal_speed(sim) -> np.ndarray:
    _, u, _, _ = sim.primitive()
    return np.hypot(u[0], u[1])


def _continuous_span_average(mid: float, ell: float, beta: float,
                             nodes: int = 4001) -> complex:
    """The continuous antenna readout of e^{i beta z} over one span."""
    ts = np.linspace(mid - 0.5 * ell, mid + 0.5 * ell, nodes)
    trap = getattr(np, "trapezoid", None) or getattr(np, "trapz")
    return complex(trap(np.exp(1j * beta * ts), ts) / ell)


def task_needle_derivation(cfg: dict) -> dict:
    """Analytic derivation and inevitability audit of the needle constants."""
    out_dir: Path = cfg["out_dir"]
    grids = [int(g) for g in cfg.get("ladder", "24,48,96").split(",") if g.strip()]
    horizon = float(cfg.get("horizon", COMMITTED_HORIZON_S))
    nr, na, nz = int(cfg.get("nr", 3)), int(cfg.get("na", 6)), int(cfg.get("nz", 4))

    pairs_path = _handoff(out_dir, "unified_radar_pairs.json")

    def run_rung(n: int) -> dict:
        timing = load_track_timing()
        couplet = load_committed_couplets(pairs_path)["observed_reference"][
            "tornado_couplets_track_anchored"]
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
        out: dict = {"grid": int(n)}

        # closed form vs quadrature on the actual grid
        W_exact = analytic_aperture_matrix(sim.x, sim.y, sim.z, needles.count,
                                           needles.length_m)
        W_quad = needles.aperture_weight_matrix(n_r=nr, n_a=na, n_z=nz)
        diff_mat = (W_quad - W_exact).tocoo()
        diff = float(np.max(np.abs(diff_mat.data))) if diff_mat.nnz else 0.0
        row_sums = np.asarray(W_exact.sum(axis=1)).ravel()
        out["closed_form_vs_quadrature_max_abs"] = diff
        out["closed_form_row_sum_max_error"] = float(np.max(np.abs(row_sums - 1.0)))

        # trunk axial content, seed (t0)
        wz0 = _vertical_vorticity(sim)
        uh0 = _horizontal_speed(sim)
        out["axial_content_t0"] = {
            "wz": axial_mode_content(_axial_column(wz0, sim)),
            "horizontal_speed": axial_mode_content(_axial_column(uh0, sim)),
        }

        # step to the committed horizon (protocol parity with the ladder)
        dt0 = sim.stable_dt()
        steps = max(1, int(round(horizon / dt0)))
        for _ in range(steps):
            sim.step_once()
        wz1 = _vertical_vorticity(sim)
        uh1 = _horizontal_speed(sim)
        out["axial_content_t_end"] = {
            "wz": axial_mode_content(_axial_column(wz1, sim)),
            "horizontal_speed": axial_mode_content(_axial_column(uh1, sim)),
        }
        out["steps"] = int(steps)
        out["dt_first_s"] = float(dt0)
        out["final_time_s"] = float(sim.time)

        out["span_kinks"] = span_kink_fraction(sim.z, needles.count)

        counts = range(4, int(sim.config["nz"]) + 1)
        sweep = conditioning_sweep(sim.z, counts)
        curve = sweep.pop("curve")
        out["conditioning"] = sweep
        kappa_lookup = {node["count"]: node["gram_condition"] for node in curve}
        out["conditioning_kappa_at_60_if_full_rank"] = (
            None if OWNER_COUNT > int(sim.config["nz"])
            else kappa_lookup[OWNER_COUNT])

        col = _axial_column(wz1, sim)
        out["reconstruction_error_wz"] = {
            str(c): reconstruction_error(sim.z, col, c) for c in
            (12, 24, 30, 48, 60, 96, 192)
        }
        out["quadrature_points_per_needle"] = int(nr * na * nz)
        out["wall_seconds"] = time.time() - started

        arrays = {
            f"z_m_g{n}": np.asarray(sim.z, dtype=float),
            f"wz_axis_t0_g{n}": _axial_column(wz0, sim),
            f"wz_axis_tend_g{n}": _axial_column(wz1, sim),
            f"uh_axis_t0_g{n}": _axial_column(uh0, sim),
            f"uh_axis_tend_g{n}": _axial_column(uh1, sim),
            f"kappa_curve_counts_g{n}": np.asarray([c["count"] for c in curve],
                                                   dtype=float),
            f"kappa_curve_values_g{n}": np.asarray([c["gram_condition"] for c in curve],
                                                   dtype=float),
        }
        del sim, needles, W_exact, W_quad
        gc.collect()
        return {"entry": out, "arrays": arrays}

    identities = {
        "tiling_count_from_pi_over_30": tiling_count(math.pi / 30.0),
        "si_length_lz_over_N": si_length(3000.0, OWNER_COUNT),
        "footprints": {str(g): axial_footprint(OWNER_COUNT, g) for g in (24, 48, 96)},
        "switch_on_grid": switch_on_grid(OWNER_COUNT),
        "torus_aspect": (math.pi / 30.0) / (math.pi / 1200.0),
        "radius_grid_identities": radius_identity_checks(6000.0, 3000.0),
        "committed_ladder_brackets_of_60": [
            [a, b] for a, b in zip((24, 48, 96), (48, 96)) if a < 60 < b],
    }
    beta60 = 2.0 * math.pi * 60.0 / 3000.0
    cont_nulls = [abs(_continuous_span_average((k + 0.5) * 50.0, 50.0, beta60))
                  for k in (10, 30, 50)]
    dz256 = 3000.0 / 256
    z256 = (np.arange(256) + 0.5) * dz256
    f60 = np.exp(1j * beta60 * z256)
    sig60 = needle_z_profiles(z256, 60) @ f60
    f5 = np.exp(1j * (2.0 * math.pi * 5.0 / 3000.0) * z256)
    sig5 = needle_z_profiles(z256, 60) @ f5
    cont5 = needle_transfer(5, 60)
    null_audit = {
        "continuous_filter_sinc_null_at_60": needle_transfer(60, 60),
        "continuous_span_average_abs_interior_needles": cont_nulls,
        "sampled_readout_mode60_max_abs_interior_n256": float(np.max(np.abs(sig60[6:54]))),
        "sampled_readout_mode5_max_dev_from_sinc_n256":
            float(np.max(np.abs(np.abs(sig5[6:54]) - abs(cont5)))),
        "mode60_resolved_on_committed_rungs": False,
        "nyquist_note": "torus mode 60 needs n >= 120; the committed ladder tops "
                        "out at 96, so the null mode cannot appear there",
    }
    trans60 = transversality_report(OWNER_COUNT, (24, 48, 96))
    admissible = admissible_counts((24, 48, 96), 25, 95)

    grids_out = []
    arrays = {}
    for g in grids:
        rung = run_rung(g)
        grids_out.append(rung["entry"])
        arrays.update(rung["arrays"])

    per_rung = []
    for e in grids_out:
        n_rung = e["grid"]
        per_rung.append({
            "rung": n_rung,
            "M_seed_t0": e["axial_content_t0"]["wz"]["m_max_threshold"],
            "M_end_t_end": e["axial_content_t_end"]["wz"]["m_max_threshold"],
            "grid_nyquist": n_rung // 2,
            "antenna_fraction": e["span_kinks"]["antenna_fraction"],
            "footprint": e["span_kinks"]["footprint_cells"],
            "reconstruction_error_at_60": e["reconstruction_error_wz"]["60"],
            "gram_kappa_at_60": e["conditioning_kappa_at_60_if_full_rank"],
            "closed_form_vs_quadrature": e["closed_form_vs_quadrature_max_abs"],
        })
    sinc_at_grid_band = needle_transfer(48, OWNER_COUNT)
    nyquist_verdict = {
        "per_rung": per_rung,
        "computed_fact": ("the trunk's axial spectrum at the 1e-3 relative floor "
                          "reaches the grid Nyquist on every rung (M ~ n/2): the "
                          "floor catches grid-scale noise, not coherent trunk structure"),
        "axial_nyquist_demand": "N ~ 2M ~ n (96 at the finest rung)",
        "owner_count": OWNER_COUNT,
        "design_filter_at_grid_band": sinc_at_grid_band,
        "verdict": ("rejected as a derivation of N: axial Nyquist would demand N ~ n, "
                    "and the owner's N = 60 samples below the grid's noise band on "
                    "purpose -- the continuous design filter sinc(m*pi/60) attenuates "
                    "the grid band (0.234 at m = 48, exact null at m = 60), which is "
                    "the antenna behaviour the design calls for, not a Nyquist "
                    "sampling lattice.  The coherent trunk is nonetheless captured: "
                    "the reconstruction error at N = 60 is ~0.3% of the trunk rms on "
                    "every rung.  Reported, not hidden."),
    }
    dx96_half = 6000.0 / 96.0 / 2.0
    radius = 2.5
    invisibility_verdict = {
        "finest_rung_half_cell_m": dx96_half,
        "owner_radius_m": radius,
        "margin_factor": dx96_half / radius,
        "verdict": ("the aperture sits strictly inside the exact-invisibility window "
                    "with a 12.5x margin at the finest rung; the threshold itself "
                    "would give 31.25 m, so the owner's radius is a design margin "
                    "inside the window, not the threshold value.  Reported, not hidden."),
    }
    verdict = {
        "question": "are the owner's two torus constants arbitrary?",
        "independent_design_degrees_of_freedom": [
            {"choice": "needle count N = 60",
             "forced_consequences": ["torus length pi/30 = 2*pi/60",
                                     "SI length lz/60 = 50 m",
                                     "switch-on grid n* = 60 (identity)",
                                     "footprints 0.4 / 0.8 / 1.6 on 24/48/96",
                                     "continuous null mode m = 60"]},
            {"choice": "radius-to-length ratio 1/20",
             "forced_consequences": ["torus radius pi/1200",
                                     "SI radius lx/2400 = 2.5 m",
                                     "radius = dz(60)/20 (switch-on cell)",
                                     "radius = dx(96)/25 (finest rung)"]},
        ],
        "what_the_machinery_does_not_force": (
            "no equation in the repository forces N = 60 versus another admissible "
            "count, or the ratio 1/20 versus another sub-grid ratio; the audit "
            "computes what each candidate postulate would give (Nyquist, "
            "invisibility threshold) and reports the differences honestly"),
        "rejected_postulates": {"axial_nyquist": nyquist_verdict,
                                "invisibility_threshold": invisibility_verdict},
        "closed_form_statement": (
            "on the committed even-grid ladder the aperture weight matrix has an "
            "exact closed form (clamped-tent antiderivative); in it the radius "
            "drops out identically and the whole aperture signal is the exact lz/N "
            "span average of the repository's interpolant"),
    }
    result = {
        "block": "needle_derivation",
        "title": "Analytic derivation and inevitability audit",
        "status": "closed-form needle weight matrix; the audit computes what the "
                  "machinery forces and what it leaves as design choice",
        "identities": identities,
        "null_mode_audit": null_audit,
        "transversality_owner_count": trans60,
        "admissible_counts_committed_rungs": admissible,
        "grids": grids_out,
        "verdict": verdict,
        "horizon_s": horizon,
        "inputs": {
            "sounding": "empirical/data/curated/moore_soundings.csv",
            "radar_pairs": str(pairs_path.relative_to(_REPO)),
            "spc_track": "empirical/data/curated/moore_spc_whole_track.csv",
        },
    }
    write_json(out_dir / "needle_derivation.json", _clean(result))
    np.savez_compressed(out_dir / "needle_derivation.npz", **arrays)
    return {"artifacts": ["needle_derivation.json", "needle_derivation.npz"],
            "ladder": grids,
            "torus_aspect": identities["torus_aspect"],
            "reconstruction_error_at_60_finest":
                per_rung[-1]["reconstruction_error_at_60"]}


def task_pi_needles(cfg: dict) -> dict:
    """Pi-needle antenna certificate: deterministic identity suite."""
    out_dir: Path = cfg["out_dir"]
    report = build_report()
    json_path = write_json(out_dir / "pi_antenna.json", report)
    md_path = write_text(out_dir / "pi_antenna_report.md",
                         format_markdown(report))
    scales = report["scales"]
    return {"artifacts": [json_path.name, md_path.name],
            "gamma_s": _finite(scales["gamma_s"]),
            "tau_s": _finite(scales["tau_s"]),
            "survival_over_moore": _finite(scales["survival_over_moore"]),
            "needle_length_m": _finite(scales["needle_length_m"])}

# ---------------------------------------------------------------------------
# Tornado constructor and core stability
# ---------------------------------------------------------------------------
VORTEX_CORE_SCOPE_NOTE = (
    "Reduced-order sensitivity harness: the modal closure sigma_m = g0 - "
    "nu(k^2+m^2) - d_m + cross_m is a declared experiment parameterization. "
    "The structure coefficients (needles, rings, helical ties, azimuthal "
    "fasteners) are hypotheses, not derived forces; the scenario ranking is "
    "not evidence that these structures stabilize real tornadoes. Not DNS, "
    "not a linearized Navier-Stokes eigenvalue solver, not coupled to the "
    "atmospheric FV solver. The suggested next step (linearized Euler/NS "
    "eigenproblem validated against published Rankine/Lamb-Oseen benchmarks) "
    "is roadmap T-track work; the 2.2 lattice Jacobian is the discretization "
    "where it lands."
)


def task_warm_core(cfg: dict) -> dict:
    """T1: compare unforced design states on the Moore column."""
    n = int(cfg.get("grid", 32))
    sim = MoistAtmosphericFiniteVolume({
        "nx": n, "ny": n, "nz": int(cfg.get("nz", 8)),
        "sounding_csv": str(SOUNDING_CSV), "sounding_utc": UTC_12,
        "moisture": True, "ambient_wind": False, "periodic_horizontal": True,
        "top_boundary": "moving_wall", "characteristic_boundaries": False,
        "les_enabled": False})
    result = warm_core_comparison(sim, float(cfg.get("u_max", 30.0)),
                                  float(cfg.get("rc", 900.0)), float(cfg.get("decay_m", 5000.0)))
    result["sounding_utc"] = UTC_12
    write_json(cfg["out_dir"] / "warm_core.json", result)
    return {"artifacts": ["warm_core.json"],
            "control_top_error": result["barotropic"]["radial_relative_l2"][-1],
            "warm_top_error": result["warm_core"]["radial_relative_l2"][-1],
            "warm_w_max": result["warm_core"]["w_momentum_max_abs_n_m3"]}


def task_tornado_state(cfg: dict) -> dict:
    """Construct, balance, hold and analyse a tornado state on the lattice."""
    out_dir: Path = cfg["out_dir"]
    n = int(cfg.get("grid", 8))
    u_max = float(cfg.get("u_max", 30.0))
    rc = float(cfg["rc"]) if cfg.get("rc") is not None else 2.5 * (6000.0 / n)
    corrections = int(cfg.get("corrections", 2))
    hold_steps = int(cfg.get("hold_steps", 3))
    with_spectrum = not cfg.get("no_spectrum", False)

    cfg_sim = {"nx": n, "ny": n, "nz": n,
               "sounding_csv": str(SOUNDING_CSV),
               "sounding_utc": UTC_12,
               "moisture": True, "ambient_wind": False,
               "periodic_horizontal": True, "top_boundary": "moving_wall",
               "characteristic_boundaries": False, "les_enabled": False}
    sim = MoistAtmosphericFiniteVolume(cfg_sim)

    t0 = time.time()
    q, meta = build_tornado_state(sim, u_max=u_max, rc=rc, corrections=corrections)
    build_seconds = time.time() - t0
    dec = residual_decomposition(sim, q)
    force = holding_force(sim, q)
    force_t = holding_force_tracer(sim, q)
    fixed_point_residual = float(np.max(np.abs(sim.rhs(q) + force)))
    w0 = np.array(sim.w_v, dtype=float)
    qn, wvn = q.copy(), w0.copy()
    dt = 0.05
    for _ in range(hold_steps):
        qn, wvn = step_held(sim, qn, wvn, force, force_t, dt)
    hold_drift = float(np.max(np.abs(qn - q)))

    result = {
        "block": "tornado_state",
        "status": "verified-construct",
        "grid": meta["grid"],
        "spacing_m": meta["spacing_m"],
        "design": {"u_max_ms": meta["u_max_design_ms"],
                   "core_radius_m": meta["core_radius_design_m"],
                   "rc_over_dx": float(rc / (6000.0 / n)),
                   "barotropic": meta["barotropic"],
                   "depth_uniform_correction": meta["depth_uniform_correction"]},
        "vortex_metrics": {
            "tangential_max_ms": meta["tangential_max_ms"],
            "vorticity_max_s1": meta["vorticity_max_s1"],
            "core_vorticity_identity_s1": meta["core_vorticity_identity_s1"],
            "pressure_deficit_center_pa": meta["pressure_deficit_center_pa"],
            "pressure_deficit_identity_pa": meta["pressure_deficit_identity_pa"],
            "circulation_1km_m2_s": meta["circulation_1km_m2_s"]},
        "residual_history": meta["residual_history"],
        "residual_before": meta["residual_before"],
        "residual_after": meta["residual_after"],
        "residual_decomposition": dec,
        "forcing_scale_n_m3": float(np.mean(sim.rho_bg3[:, :, 0]) * u_max ** 2 / rc),
        "holding": {"fixed_point_residual_max": fixed_point_residual,
                    "held_steps": hold_steps,
                    "held_drift_max": hold_drift},
        "build_seconds": build_seconds,
        "scope": "closed-box lattice: periodic lateral, wall top/bottom, "
                 "barotropic design state over the observed moist sounding",
        "limitations": [
            "the tangential profile is a design parameter of the construct, "
            "not a literature import; its consequences are derived identities",
            "the residual floor is the shear-aware Rusanov dissipation "
            "(numerical viscosity ~0.5 a dx at the core): it is not a gradient, "
            "cannot be pressure-balanced, and is held exactly by the holding force",
            "the barotropic depth-uniform equilibrium carries the O(dDelta rho/rho) "
            "stratification compromise aloft; a warm-core density perturbation "
            "is a documented next step",
            "the spectral abscissa is a measured property of the discrete "
            "spectrum at this resolution, not a real-tornado stability claim",
        ],
    }
    if with_spectrum:
        t0 = time.time()
        gb = linear_growth_bound(sim, q, k=6)
        result["linear_spectrum"] = gb
        result["spectrum_seconds"] = time.time() - t0
    write_json(out_dir / "tornado_state.json", result)
    metrics = result["vortex_metrics"]
    return {"artifacts": ["tornado_state.json"], "grid": n,
            "tangential_max_ms": _finite(metrics["tangential_max_ms"]),
            "residual_after_momentum_rms":
                _finite(result["residual_after"]["momentum_rms"]),
            "fixed_point_residual_max": _finite(fixed_point_residual),
            "held_drift_max": _finite(hold_drift),
            "spectrum_abscissa": _finite(result["linear_spectrum"]["growth_rate_max_s1"])
            if with_spectrum else None}


def task_vortex_core(cfg: dict) -> dict:
    """Vortex-core stability certificate: Rayleigh signs + modal sweep."""
    out_dir: Path = cfg["out_dir"]
    out = vortex_core_experiment()
    out["scope_note"] = VORTEX_CORE_SCOPE_NOTE
    sweep = []
    for d in np.linspace(0, 0.25, 26):
        p = ModalParameters(base_growth=0.16, viscosity=0.012, needle_damping=float(d),
                            ring_damping=float(d), helix_damping=float(d),
                            azimuthal_fastener_damping=float(d))
        rates = modal_growth_rates(range(6), p)
        sweep.append({"common_damping": float(d),
                      "max_growth": float(max(rates.values()))})
    write_json(out_dir / "vortex_core.json", out, sort_keys=True)
    write_json(out_dir / "vortex_core_sweep.json", sweep)
    return {"artifacts": ["vortex_core.json", "vortex_core_sweep.json"],
            "profiles": {name: {"min_rayleigh_discriminant":
                                prof["min_rayleigh_discriminant"],
                                "negative_fraction": prof["negative_fraction"]}
                         for name, prof in out["profiles"].items()},
            "scenario_max_growth": {k: v["max_growth_rate"]
                                    for k, v in out["scenarios"].items()},
            "damping_sweep": {"d0": sweep[0]["max_growth"],
                              "d025": sweep[-1]["max_growth"]}}


def _closure_rates(out_dir: Path) -> dict:
    """The modal closure's declared per-m rates for the control scenario.

    Read from the vortex-core protocol produced earlier in the same run
    (falling back to the committed protocol for an isolated --only run),
    so the confrontation compares against exactly what that protocol
    declares, not a re-derivation.
    """
    path = _handoff(out_dir, "vortex_core.json")
    data = json.loads(path.read_text(encoding="utf-8"))
    scen = data["scenarios"]["control"]
    rates = scen["growth_rates"]
    return {int(m): float(rates[str(m)]) for m in (0, 1, 2)}


def task_lattice_eigen(cfg: dict) -> dict:
    """Linearized-Euler eigenproblem on the lattice about the tornado state."""
    out_dir: Path = cfg["out_dir"]
    n = int(cfg.get("grid", 8))
    grid2 = int(cfg.get("grid2", 12))
    k = int(cfg.get("k", 10))
    m_max = int(cfg.get("m_max", 6))
    refine = not cfg.get("no_refine", False)

    closure = _closure_rates(out_dir)
    started = time.time()
    rc = float(cfg["rc"]) if cfg.get("rc") is not None else 2.5 * (6000.0 / n)
    cfg_sim = {"nx": n, "ny": n, "nz": n,
               "sounding_csv": str(SOUNDING_CSV),
               "sounding_utc": UTC_12,
               "moisture": True, "ambient_wind": False,
               "periodic_horizontal": True, "top_boundary": "moving_wall",
               "characteristic_boundaries": False, "les_enabled": False}
    sim = MoistAtmosphericFiniteVolume(cfg_sim)
    report = eigen_build_report(sim, u_max=float(cfg.get("u_max", 30.0)), rc=rc,
                                k=k, m_max=m_max, closure_rates=closure,
                                closure_source="vortex_core.json scenario "
                                               "'control', modal_growth_rates")
    report["runtime_seconds"] = time.time() - started

    if refine and grid2 > n:
        t1 = time.time()
        rc2 = 2.5 * (6000.0 / grid2)
        cfg2 = dict(cfg_sim)
        cfg2.update({"nx": grid2, "ny": grid2, "nz": grid2})
        sim2 = MoistAtmosphericFiniteVolume(cfg2)
        rep2 = eigen_build_report(sim2, u_max=float(cfg.get("u_max", 30.0)), rc=rc2,
                                  k=k, m_max=m_max, closure_rates=closure,
                                  closure_source="vortex_core.json scenario "
                                                 "'control', modal_growth_rates")
        rep2["runtime_seconds"] = time.time() - t1
        report["refinement"] = rep2

    write_json(out_dir / "lattice_eigen.json", report)
    torn = report["tornado_spectrum"]
    return {"artifacts": ["lattice_eigen.json"], "grid": n,
            "control_resting": report.get("control_resting"),
            "tornado_abscissa_s1": _finite(torn["growth_rate_max_s1"]),
            "refined": bool("refinement" in report)}


def task_grid_lab(cfg: dict) -> dict:
    """Periodic-grid numerical verification laboratory."""
    out_dir: Path = cfg["out_dir"]
    resolutions = tuple(int(r) for r in cfg.get("resolutions", "16,32,64,128").split(","))
    data = run_benchmarks(resolutions)
    write_json(out_dir / "benchmark.json", data)
    return {"artifacts": ["benchmark.json"],
            "resolutions": list(resolutions),
            "advection_cases": len(data["advection"]),
            "projection_cases": len(data["projection"]),
            "best_projection_reduction": max(p["reduction_factor"]
                                             for p in data["projection"])}


# ----------------------------------------------------------- analytic synthesis --
# The two synthesis blocks close the ensemble: the corkscrew identities (2.12)
# are verified first, then the master equation consumes every committed protocol
# (including stage13) and checks every letter. Both write the same artifacts as
# their standalone CLIs, byte-identically (see _write_standalone_protocol).
def _write_standalone_protocol(path: Path, payload: dict) -> Path:
    """Write a standalone protocol with the exact serializer of the module CLIs.

    ``python -m lab.master_equation`` and ``python -m lab.two_cylinder`` store
    their artifacts with ``json.dumps(..., indent=1, ensure_ascii=False)`` and
    no trailing newline. The pipeline blocks reuse exactly that format so a
    full ensemble run regenerates the committed protocols byte-for-byte —
    the protocols stay immutable experimental records.
    """
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, indent=1, ensure_ascii=False),
                    encoding="utf-8")
    return path


def _artifact_label(path: Path) -> str:
    """Repo-relative artifact label; falls back to the absolute path
    when the protocol was written outside the repository (tests)."""
    try:
        return str(path.relative_to(_REPO))
    except ValueError:
        return str(path)


def task_two_cylinder(cfg: dict) -> dict:
    """Verify the unified corkscrew principle (field-axes-cores-phase-envelope).

    Same inputs and same artifact as ``python -m lab.two_cylinder``: 17 closed
    identities of the conical helix (chi, cot(beta), Frenet-Serret, L_helix,
    Bragg synchronism, phi-ladder), no particles and no RK4.
    """
    out_dir: Path = cfg["out_dir"]
    art = tc_build_protocol(TCCorkscrewParams())
    path = _write_standalone_protocol(out_dir / TWO_CYLINDER_PROTOCOL, art)
    ver = art["verification"]
    design = art["design"]
    return {
        "status": "ok" if ver["all_ok"] else "failed_identities",
        "identities": ver["n_checks"],
        "all_ok": bool(ver["all_ok"]),
        "Omega_p_rad_s": design["phase"]["Omega_p_rad_s"],
        "w_pump_max_ms": design["corkscrew"]["w_pump_max_ms"],
        "bragg_n_res": design["corkscrew"]["bragg_n_res"],
        "artifacts": [_artifact_label(path)],
    }


def task_master_equation(cfg: dict) -> dict:
    """Assemble the master equation and verify every letter.

    Same inputs and same artifact as ``python -m lab.master_equation``:
    the assembly reads the committed ensemble protocols (stage9/stage11/
    stage12/stage13, experiment.json) and checks each letter phi...H of the
    20-term operator. No new closures are introduced.
    """
    out_dir: Path = cfg["out_dir"]
    art = me_build_assembly(CORE_DATA, MEControlVector())
    path = _write_standalone_protocol(out_dir / "master_equation_assembly.json",
                                      art)
    ver = art["verification"]
    return {
        "status": "ok" if ver["all_ok"] else "failed_identities",
        "terms": len(art["terms"]),
        "letters_checked": len(ver["checks"]),
        "all_ok": bool(ver["all_ok"]),
        "artifacts": [_artifact_label(path)],
    }


# ---------------------------------------------------------------------------
# One task: the unified ensemble of all blocks and formulas
# ---------------------------------------------------------------------------
class Block:
    """One formula block inside the single ensemble task."""

    def __init__(self, name: str, section: str, weight: str, description: str,
                 func: Callable, fast: dict):
        self.name = name
        self.section = section
        self.weight = weight
        self.description = description
        self.func = func
        self.fast = fast  # parameter overrides for the smoke profile


# Internal blocks of the one ensemble task, in physics-flow order.
BLOCKS: list[Block] = [
    Block("gyre_experiment", "core", "S",
          "Spectral NS + phase-gyre control vs baseline (2.x core branch)",
          task_gyre_experiment,
          {"grid": 8, "steps": 40}),
    Block("atmospheric_studies", "validation", "M",
          "SI finite-volume branch: grid study, DNS/LES pair, well-balanced rest",
          task_atmospheric_studies,
          {"grids": "12,16", "dns_grid": 16}),
    Block("validation1", "validation", "M",
          "Acoustic pulse, wall Couette, zero-radial-velocity seed",
          task_validation1, {}),
    Block("validation2", "validation", "L",
          "Acoustic sweep, moving-lid Couette, radial controls (cached)",
          task_validation2,
          {"acoustic_grids": "24", "acoustic_amps": "0.25", "couette_nz": "16"}),
    Block("dynamics_studies", "validation", "M",
          "Boundary comparison, characteristic ghost check, large-grid smoke",
          task_dynamics_studies,
          {"matched_grid": 16, "matched_steps": 2, "ghost_grid": 12,
           "large_grid": 24, "large_steps": 1}),
    Block("boussinesq_studies", "branches", "S",
          "Boussinesq grid/time-step sensitivity",
          task_boussinesq_studies, {}),
    Block("compressible_studies", "branches", "S",
          "Compressible DNS/LES pair and resolution/time-step studies",
          task_compressible_studies, {}),
    Block("les_studies", "branches", "S",
          "LES on/off and LES grid/time-step sensitivity",
          task_les_studies, {}),
    Block("unified_moore", "coupling", "L",
          "Cross-branch invariants, Moore coupled cases, radar pair protocol (R1)",
          task_unified_moore,
          {"grid": 16, "steps": 8, "spectral_steps": 6, "atmospheric_steps": 4}),
    Block("r2_r3", "coupling", "M",
          "Storm-relative seed, coupled moist run, forward operator flips (R2+R3)",
          task_r2_r3,
          {"grid": 12, "steps": 4}),
    Block("radial_fit", "coupling", "M",
          "Generalized radial profile fit from Doppler snapshot (alpha, beta, modes, Delta p, R_funnel, EF catalog)",
          task_radial_fit,
          {"sweep": 1}),
    Block("r4_harness", "coupling", "M",
          "Grid ladder, dt refinement, seed ensemble, Coriolis control (R4)",
          task_r4_harness,
          {"ladder": "12,16", "steps": 3}),
    Block("full_functions", "coupling", "S",
          "Full derived-function suite on the coupled snapshot (2.1)",
          task_full_functions, {}),
    Block("lattice", "lattice", "M",
          "Lattice matrix + directional finite-difference check (2.2)",
          task_lattice,
          {"grid": 8}),
    Block("needle_ensemble", "needles", "S",
          "Mixed vortex-needle ensemble scenarios (2.3a)",
          task_needle_ensemble, {}),
    Block("needles", "needles", "L",
          "Needle antenna: single grid + aperture ladder (2.3b)",
          task_needles,
          {"grid": 12, "steps": 3, "ladder": "12,24", "antenna_max_grid": 24}),
    Block("needle_derivation", "needles", "L",
          "Analytic derivation and inevitability audit (2.3c)",
          task_needle_derivation,
          {"ladder": "12,24"}),
    Block("needle_coupling", "needles", "M",
          "Divergence-free needle perturbations in atmospheric FV (2.4)",
          task_needle_coupling,
          {"grid": 12, "steps": 3}),
    Block("pi_needles", "needles", "S",
          "Pi-needle antenna certificate (2.7)",
          task_pi_needles, {}),
    Block("grid_lab", "lattice", "M",
          "Periodic-grid discretization laboratory (2.5)",
          task_grid_lab,
          {"resolutions": "16,32"}),
    Block("tornado_state", "core", "M",
          "Tornado state construct, hold and spectrum (2.6)",
          task_tornado_state, {}),
    Block("warm_core", "core", "S", "Stratified warm-core comparison (T1)",
          task_warm_core, {}),
    Block("vortex_core", "core", "S",
          "Vortex-core stability certificate + damping sweep (2.8)",
          task_vortex_core, {}),
    Block("lattice_eigen", "lattice", "L",
          "Linearized-Euler eigenproblem on the lattice (2.10)",
          task_lattice_eigen,
          {"grid": 8, "grid2": 8, "k": 6, "no_refine": True}),
    Block("two_cylinder", "master", "S",
          "Two-cylinder corkscrew: unified principle, 17 identities (2.12) — must run before master_equation",
          task_two_cylinder, {}),
    Block("master_equation", "master", "S",
          "Master equation: assembly of all applied formulas into one evolution operator + metric set, letters verified against committed protocols",
          task_master_equation, {}),
]

# Formula families that are active together inside the one ensemble task.
FORMULA_FAMILIES: list[dict] = [
    {"family": "spectral_ns_phase_gyre",
     "modules": ["tasks/solver/solver.py", "tasks/moving_frame/moving_frame.py"],
     "formulas": "incompressible NS, Coriolis term, Phase-Gyre/Btheta"},
    {"family": "boussinesq_les",
     "modules": ["tasks/boussinesq/boussinesq.py"],
     "formulas": "Boussinesq buoyancy + constant-Cs Smagorinsky LES"},
    {"family": "compressible_dns_les",
     "modules": ["tasks/compressible/compressible.py"],
     "formulas": "conservative compressible ideal-gas equations"},
    {"family": "atmospheric_fv_si",
     "modules": ["tasks/atmospheric_fv/atmospheric_fv.py", "tasks/moisture/moisture.py", "tasks/sounding/sounding.py"],
     "formulas": "SI finite-volume atmosphere, moisture, Coriolis, sounding profiles"},
    {"family": "radar_forward_operator",
     "modules": ["tasks/radar_reference/radar_reference.py", "tasks/forward_operator/forward_operator.py",
                 "tasks/moving_frame/moving_frame.py"],
     "formulas": "radar couplets, storm-relative frame, forward comparability"},
    {"family": "derived_functions",
     "modules": ["tasks/operators/operators.py", "tasks/full_functions/full_functions.py"],
     "formulas": "sparse operators and full derived-function suite"},
    {"family": "lattice_jacobian",
     "modules": ["tasks/lattice/lattice.py"],
     "formulas": "semi-discrete RHS Jacobian and directional check"},
    {"family": "needle_models",
     "modules": ["tasks/needle_model/needle_model.py", "tasks/needles/needles.py", "tasks/needle_derivation/needle_derivation.py"],
     "formulas": "needle ensemble, aperture matrix, analytical derivation"},
    {"family": "needle_coupling",
     "modules": ["tasks/needle_coupling/needle_coupling.py"],
     "formulas": "divergence-free filtered needle perturbation"},
    {"family": "pi_needles",
     "modules": ["tasks/pi_needles/pi_needles.py"],
     "formulas": "Pi-needle Goldstone-mode stabilizer certificate"},
    {"family": "grid_lab",
     "modules": ["tasks/vortex_grid_lab/vortex_grid_lab.py"],
     "formulas": "FD2/FD4/Fourier, MAC projection, stretch identity"},
    {"family": "tornado_state",
     "modules": ["tasks/tornado_state/tornado_state.py"],
     "formulas": "tornado construct, holding force, linear spectrum"},
    {"family": "vortex_core",
     "modules": ["tasks/vortex_core_stability/vortex_core_stability.py"],
     "formulas": "Rayleigh discriminant and modal closure"},
    {"family": "lattice_eigen",
     "modules": ["tasks/lattice_eigen/lattice_eigen.py"],
     "formulas": "linearized-Euler lattice eigenproblem"},
    {"family": "two_cylinder_corkscrew",
     "modules": ["tasks/two_cylinder/two_cylinder.py"],
     "formulas": "unified corkscrew principle: chi(z), cot(beta)=2z/H, "
                 "k_h=2/(H tan alpha), Frenet-Serret conical helix, L_helix, "
                 "n_res, Omega_p, phi-ladder invariants (letters T2/W/K/H)"},
    {"family": "master_equation",
     "modules": ["tasks/master_equation/master_equation.py"],
     "formulas": "evolution operator M(q;k) and metric functionals: 20 terms "
                 "assembled from the ensemble formulas, every letter verified "
                 "against the committed protocols"},
]


def task_ensemble(cfg: dict) -> dict:
    """Run every block and formula in one call: the single ensemble task.

    All blocks run in the same process and the same invocation; their results
    go into one combined summary. ``blocks``/``fast``/``sets`` only narrow the
    subset or the parameter profile inside this same task.
    """
    out_dir: Path = cfg["out_dir"]
    fast = bool(cfg.get("fast", False))
    sets: dict[str, dict] = cfg.get("sets") or {}
    wanted = cfg.get("blocks")
    unknown = sorted(set(wanted or []) - {b.name for b in BLOCKS})
    if unknown:
        raise ValueError(f"unknown blocks: {', '.join(unknown)}")
    selected = [b for b in BLOCKS if wanted is None or b.name in wanted]

    print(f"      blocks: {len(selected)}/{len(BLOCKS)}, "
          f"formula families: {len(FORMULA_FAMILIES)}, one task")
    metrics: dict[str, dict] = {}
    artifacts: list[str] = []
    failed: list[str] = []
    total_block_seconds = 0.0
    for i, block in enumerate(selected, 1):
        bcfg: dict[str, Any] = {"out_dir": out_dir}
        if fast:
            bcfg.update({k: v for k, v in block.fast.items()
                         if not k.endswith("_note")})
        if block.name in sets:
            bcfg.update(sets[block.name])
        label = f"      [{i:>2}/{len(selected)}] {block.name}"
        print(f"{label:<48} ({block.section}, weight {block.weight}) ...",
              flush=True)
        t0 = time.time()
        try:
            summary = block.func(bcfg)
            wall = time.time() - t0
            block_artifacts = summary.pop("artifacts", [])
            artifacts.extend(block_artifacts)
            metrics[block.name] = {
                "status": "ok", "wall_seconds": round(wall, 2),
                "artifacts": block_artifacts, "metrics": summary,
            }
            total_block_seconds += wall
            print(f"{'':<48}ok   {wall:7.1f}s  "
                  f"{json.dumps(summary, default=str)[:150]}")
        except Exception:
            wall = time.time() - t0
            err = traceback.format_exc(limit=6)
            failed.append(block.name)
            total_block_seconds += wall
            metrics[block.name] = {
                "status": "error", "wall_seconds": round(wall, 2),
                "artifacts": [], "error": err.strip().splitlines()[-1],
            }
            print(f"{'':<48}FAIL {wall:7.1f}s  "
                  f"{err.strip().splitlines()[-1]}")

    return {
        "title": "PHI-GYRE unified ensemble: all blocks and formulas in one task",
        "task": "ensemble",
        "profile": "fast" if fast else "full",
        "blocks_total": len(selected),
        "blocks_ok": len(selected) - len(failed),
        "failed_blocks": failed,
        "formula_families": FORMULA_FAMILIES,
        "block_metrics": metrics,
        "artifacts": artifacts,
        "total_block_seconds": round(total_block_seconds, 2),
    }


class Task:
    """The single public task of the pipeline: everything in one ensemble."""

    def __init__(self, name: str, section: str, weight: str, description: str,
                 func: Callable, fast: dict):
        self.name = name
        self.section = section
        self.weight = weight
        self.description = description
        self.func = func
        self.fast = fast


TASKS: list[Task] = [
    Task("ensemble", "ensemble", "L",
         "ALL blocks and formulas of the repository in one unified ensemble task",
         task_ensemble, {}),
]


# --------------------------------------------------------------- CLI runner --
def _parse_value(raw: str) -> Any:
    low = raw.lower()
    if low in ("true", "yes"):
        return True
    if low in ("false", "no"):
        return False
    try:
        return int(raw)
    except ValueError:
        pass
    try:
        return float(raw)
    except ValueError:
        return raw


def run_pipeline(only: list[str] | None = None, fast: bool = False,
                 sets: dict[str, dict] | None = None) -> int:
    sets = sets or {}
    out_dir = FAST_DATA if fast else DATA
    out_dir.mkdir(parents=True, exist_ok=True)
    selected = [b for b in BLOCKS if only is None or b.name in only]
    unknown = sorted(set(only or []) - {b.name for b in BLOCKS})
    if unknown:
        print(f"unknown blocks: {', '.join(unknown)}")
        return 2

    started_all = time.time()
    profile = "fast (smoke parameters)" if fast else "full (committed protocols)"
    print("PHI-GYRE unified ensemble — ONE task, all blocks and formulas together")
    print(f"profile: {profile}")
    print(f"output: {out_dir}")
    print(f"blocks: {len(selected)} in 1 task, formula families: {len(FORMULA_FAMILIES)}")
    print("-" * 96)

    t0 = time.time()
    cfg: dict[str, Any] = {"out_dir": out_dir, "fast": fast, "sets": sets}
    if only is not None:
        cfg["blocks"] = only
    summary: dict | None = None
    try:
        summary = task_ensemble(cfg)
        wall = time.time() - t0
        failed_blocks = summary["failed_blocks"]
        record: dict[str, Any] = {
            "task": "ensemble", "section": "ensemble",
            "status": "error" if failed_blocks else "ok",
            "wall_seconds": round(wall, 2),
            "artifacts": summary.get("artifacts", []),
            "summary": {k: v for k, v in summary.items() if k != "artifacts"},
        }
        if failed_blocks:
            record["error"] = "failed blocks: " + ", ".join(failed_blocks)
        records = [record]
        failed = ["ensemble"] if failed_blocks else []
    except Exception:
        wall = time.time() - t0
        err = traceback.format_exc(limit=6)
        records = [{
            "task": "ensemble", "section": "ensemble", "status": "error",
            "wall_seconds": round(wall, 2), "artifacts": [],
            "error": err.strip().splitlines()[-1],
        }]
        failed = ["ensemble"]
        print(f"FAIL {wall:7.1f}s  {err.strip().splitlines()[-1]}")
    print("-" * 96)

    try:
        out_label = str(out_dir.relative_to(_REPO))
    except ValueError:
        out_label = str(out_dir)
    unified = {
        "title": "PHI-GYRE unified ensemble result (one task)",
        "profile": "fast" if fast else "full",
        "output_dir": out_label,
        "elapsed_seconds": round(time.time() - started_all, 2),
        "task_count": 1,
        "ok": 1 - len(failed),
        "failed": failed,
        "tasks": records,
    }
    result_path = _redirect_artifact(out_dir / "unified_results.json")
    write_json(result_path, unified, allow_nan=True)

    if summary is not None:
        print(f"\nsummary: ensemble task {records[0]['status']} — "
              f"{summary['blocks_ok']}/{summary['blocks_total']} blocks, "
              f"{len(summary['formula_families'])} formula families, "
              f"total {records[0]['wall_seconds']:.1f}s")
        if failed:
            print("failed blocks: " + ", ".join(summary["failed_blocks"]))
    else:
        print(f"\nsummary: ensemble task error, total {records[0]['wall_seconds']:.1f}s")
    print(f"unified result: {result_path}")
    return 1 if failed else 0


def main(argv: list[str] | None = None) -> int:
    import argparse
    parser = argparse.ArgumentParser(
        description="PHI-GYRE unified ensemble: ONE task with all blocks and formulas")
    parser.add_argument("--list", action="store_true",
                        help="show the one task and its blocks, then exit")
    parser.add_argument("--only", type=str, default=None,
                        help="comma-separated block subset inside the single "
                             "ensemble task (see --list)")
    parser.add_argument("--fast", action="store_true",
                        help="smoke profile: reduced parameters, artifacts to "
                             "data/_fast/")
    parser.add_argument("--set", action="append", default=[], metavar="BLOCK.KEY=VALUE",
                        help="override a block parameter, e.g. --set lattice.grid=6")
    args = parser.parse_args(argv)

    if args.list:
        print(f"{'task':<12} {'section':<9} {'weight':<7} description")
        for t in TASKS:
            print(f"{t.name:<12} {t.section:<9} {t.weight:<7} {t.description}")
        print("\nblocks of the ensemble task (all run together by default):")
        for b in BLOCKS:
            print(f"  {b.name:<20} {b.section:<11} {b.description}")
        return 0

    sets: dict[str, dict] = {}
    for raw in args.set:
        if "=" not in raw or "." not in raw.split("=", 1)[0]:
            parser.error(f"--set expects BLOCK.KEY=VALUE, got {raw!r}")
        block_key, value = raw.split("=", 1)
        block_name, key = block_key.split(".", 1)
        sets.setdefault(block_name, {})[key] = _parse_value(value)

    only = [x.strip() for x in args.only.split(",")] if args.only else None
    return run_pipeline(only=only, fast=args.fast, sets=sets)


if __name__ == "__main__":
    raise SystemExit(main())
