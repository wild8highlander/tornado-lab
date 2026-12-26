"""Tests of the precise solver layer: solvers, scaling console, 3D scenes.

This layer embeds the dimensional SI (r, z) solver, high-precision numerical
verifiers (quad, DOP853, brentq/Newton, eigensolver), the unlimited scaling
console and the Sculta-Pipe scene generators into the single master-equation
file. The Sculta engine itself is optional: scene scripts are always written,
exports run only when the binary is found.
"""
from __future__ import annotations

import math
from pathlib import Path

import numpy as np
import pytest

from master_equation import (
    CorkscrewParams,
    GAMMA_PI_CERTIFIED,
    BURGERS_ROTT_X,
    ScultaEngine,
    ScalingProfile,
    SCALABLE_FIELDS,
    SCENE_BUILDERS,
    SiConfig,
    ScultaEngineError,
    burgers_rott_root_brentq,
    burgers_rott_root_newton,
    chirality_mean_quad,
    core_diffusion_ode_check,
    corkscrew_tube_points,
    empirical_benchmark,
    envelope_straight,
    evaluate_si_conical_master,
    funnel_envelope_profile,
    helix_length,
    helix_length_gauss,
    kelvin_wave_profile,
    mean_chirality,
    modal_growth_eigensolver_check,
    precise_solver_verification,
    pumping_mean_quad,
    scale_cost_estimate,
    screw_axis,
    si_condensation_funnel_radius,
    straight_axis_offset,
    unified_task,
    wobble_phase_ode_check,
)

DATA = Path(__file__).resolve().parent.parent / "data"


# ---------------------------------------------------------------------------
# Precise numerical verifiers
# ---------------------------------------------------------------------------
def test_burgers_rott_brentq_matches_bisection():
    assert burgers_rott_root_brentq() == pytest.approx(BURGERS_ROTT_X, rel=1e-12)


def test_burgers_rott_newton_matches_bisection():
    x = burgers_rott_root_newton()
    assert x == pytest.approx(BURGERS_ROTT_X, rel=1e-12)
    assert math.exp(x) - 1.0 - 2.0 * x < 1e-12


def test_chirality_mean_quad_matches_closed_form():
    p = CorkscrewParams()
    value, _ = chirality_mean_quad(p)
    assert value == pytest.approx(mean_chirality(p), rel=1e-11)
    assert value == pytest.approx(math.log(5.0) / 4.0, rel=1e-11)


def test_helix_length_gauss_matches_closed_form():
    p = CorkscrewParams()
    value, _ = helix_length_gauss(p)
    assert value == pytest.approx(helix_length(p), rel=1e-11)


def test_pumping_mean_quad_positive():
    p = CorkscrewParams()
    value, _ = pumping_mean_quad(p)
    assert 0.0 < value < 30.0


def test_core_diffusion_dop853_reproduces_exact_law():
    result = core_diffusion_ode_check(CorkscrewParams())
    assert result["ok"] is True
    assert result["max_abs_error_m"] < 1e-9


def test_wobble_phase_dop853_one_turn_per_period():
    result = wobble_phase_ode_check(CorkscrewParams())
    assert result["ok"] is True
    assert result["phase_advance_minus_2pi_error"] < 1e-9


def test_modal_eigensolver_reproduces_closed_rates():
    result = modal_growth_eigensolver_check()
    assert result["ok"] is True
    assert result["eig_abs_error"] == 0.0


# ---------------------------------------------------------------------------
# SI (r, z) solver
# ---------------------------------------------------------------------------
def test_si_solver_cyclo_identity_and_convergence():
    cfg = SiConfig()
    result = evaluate_si_conical_master(cfg)
    m = result["metrics"]
    fine = evaluate_si_conical_master(SiConfig(nr=cfg.nr * 2))
    ratio = m["cyclostrophic_residual_pa_per_m"] / \
        fine["metrics"]["cyclostrophic_residual_pa_per_m"]
    assert 2.5 < ratio < 6.0  # 2nd-order central differences
    assert m["cyclostrophic_residual_pa_per_m"] < 1.0


def test_si_funnel_radius_bounded_and_tapering():
    cfg = SiConfig()
    z = np.linspace(0.0, cfg.z_top_m, 257)
    r_f = si_condensation_funnel_radius(z, cfg)
    assert float(np.max(r_f)) > 0.0
    assert float(r_f[0]) >= 0.0 and float(r_f[-1]) == 0.0  # no funnel at the cloud base
    solid = r_f > 0
    assert bool(np.all(np.diff(r_f[solid]) < 2.0))  # monotone taper within the funnel


def test_si_divergence_free_small():
    result = evaluate_si_conical_master(SiConfig())
    assert result["metrics"]["divergence_rms_1_s"] < 0.05


# ---------------------------------------------------------------------------
# Precise-solver verification as a whole
# ---------------------------------------------------------------------------
def test_precise_solver_verification_all_ok():
    report = precise_solver_verification(CorkscrewParams(), SiConfig())
    assert report["all_ok"] is True
    assert report["n_checks"] == 10


# ---------------------------------------------------------------------------
# Scaling console: unlimited values
# ---------------------------------------------------------------------------
def test_scaling_profile_accepts_huge_values():
    prof = ScalingProfile(overrides={"si_grid_nr": 10 ** 6, "scene_segs": 10 ** 4,
                                     "reynolds": 10 ** 12})
    assert prof.get("si_grid_nr") == 10 ** 6
    assert prof.get("reynolds") == 1e12


def test_scaling_profile_rejects_unknown_field():
    with pytest.raises(KeyError):
        ScalingProfile(overrides={"no_such_knob": 1})


def test_scaling_from_pairs_and_type_coercion():
    prof = ScalingProfile.from_pairs(["si_grid_nr=320", "reynolds=2500"])
    assert prof.get("si_grid_nr") == 320
    assert prof.get("reynolds") == 2500.0


def test_scale_cost_estimate_warns_on_huge_grid():
    text = scale_cost_estimate("si_grid_nr", 10 ** 7)
    assert "GiB" in text or "MiB" in text
    huge = scale_cost_estimate("si_grid_nr", 10 ** 9)
    assert "[!]" in huge


def test_scaling_profile_si_config_override():
    prof = ScalingProfile(overrides={"si_grid_nr": 160, "si_grid_nz": 128})
    cfg = prof.si_config(SiConfig())
    assert cfg.nr == 160 and cfg.nz == 128
    assert cfg.r0_m == SiConfig().r0_m  # physics untouched by the scaling


# ---------------------------------------------------------------------------
# 3D scene generators (scripts always; engine optional)
# ---------------------------------------------------------------------------
def test_scene_builders_registry_complete():
    # The five physics scenes of the lab are mandatory; the Tor - LAB shell
    # may register extra scenes (storm_cinematic) on top of this baseline.
    assert {"full", "corkscrew", "kelvin", "needles", "si_field"} <= set(SCENE_BUILDERS)


@pytest.mark.parametrize("name", ["full", "corkscrew", "kelvin", "si_field"])
def test_scene_scripts_are_valid_sculta_pipe(name):
    prof = ScalingProfile(overrides={"tube_points": 120, "debris_rings": 6})
    code, meta = SCENE_BUILDERS[name](CorkscrewParams(), SiConfig(), prof, 0.0)
    assert 'units("m")' in code
    assert "revolve([" in code or "tube([" in code
    assert "mat(" in code
    assert meta["segs"] == prof.get("scene_segs")
    for line in code.splitlines():
        assert len(line) < 4096


def test_scene_needles_script_has_30_tiers_and_4_needles():
    prof = ScalingProfile(overrides={"tube_points": 120})
    code, meta = SCENE_BUILDERS["needles"](CorkscrewParams(), SiConfig(), prof, 0.0)
    tiers = [line for line in code.splitlines() if line.startswith("tier_")]
    needles = [line for line in code.splitlines() if line.startswith("needle_")]
    assert len(tiers) == 30
    assert len(needles) == 4
    assert meta["gamma_pi_certified_s1"] == GAMMA_PI_CERTIFIED


def test_funnel_envelope_profile_matches_letter_t2():
    p = CorkscrewParams()
    pts = funnel_envelope_profile(p, 64)
    z_grid = np.array([z for _, z in pts[1:-2]])
    r_grid = np.array([r for r, _ in pts[1:-2]])
    expected = envelope_straight(z_grid, p, t=0.0)
    assert np.max(np.abs(r_grid - expected)) < 1e-9
    assert pts[0] == (0.0, 0.0) and pts[-1] == (0.0, pytest.approx(p.H))


def test_corkscrew_tube_points_preserve_cone():
    p = CorkscrewParams()
    for t in (0.0, 30.0, 137.5):
        pts = corkscrew_tube_points(p, t, 64)
        zz = np.array([z for _, _, z in pts])
        rr = np.array([math.hypot(x, y) for x, y, _ in pts])
        assert np.max(np.abs(rr - straight_axis_offset(zz, p))) < 1e-10


def test_kelvin_wave_profile_amplitude_bounded():
    p = CorkscrewParams()
    pts = kelvin_wave_profile(p, 5.0, 128)
    zz = np.array([z for _, _, z in pts])
    d0 = straight_axis_offset(zz, p)
    disp = np.array([x for x, _, _ in pts]) - \
        np.array([screw_axis(np.array([z]), 5.0, p)[0][0] for z in zz])
    assert float(np.max(np.abs(disp))) <= p.A_snake * float(np.max(d0)) * (1.0 + 1e-12)


def test_engine_search_raises_with_instructions(tmp_path, monkeypatch):
    monkeypatch.delenv("SCULTA_BIN", raising=False)
    monkeypatch.setattr(ScultaEngine, "_cache_dir", lambda self: tmp_path / "cache")
    engine = ScultaEngine(project_dir=tmp_path)
    with pytest.raises(ScultaEngineError):
        engine.find_binary()


def test_engine_finds_binary_when_available():
    pack_root = Path(__file__).resolve().parent.parent
    engine = ScultaEngine(project_dir=pack_root)
    if not engine.available():
        pytest.skip("sculta binary not present (no kit, no PATH, no SCULTA_BIN)")
    assert "0.5" in engine.version()
    assert Path(engine.find_binary()).is_file()


def test_engine_extracts_vendored_kit(tmp_path):
    import sys
    vendor = tmp_path / "vendor"
    vendor.mkdir()
    kit_src = Path(__file__).resolve().parent.parent / "vendor"
    platform = "linux" if sys.platform.startswith("linux") else (
        "windows" if sys.platform.startswith("win") else "macos")
    kits = list(kit_src.glob(f"sculta-*{platform}*.zip"))
    if not kits:
        pytest.skip(f"no vendored kit for {platform}")
    (vendor / kits[0].name).write_bytes(kits[0].read_bytes())
    engine = ScultaEngine(project_dir=tmp_path)
    binary = engine.find_binary()
    assert Path(binary).is_file()


# ---------------------------------------------------------------------------
# Unified task and empirical benchmark
# ---------------------------------------------------------------------------
def test_empirical_benchmark_all_ok():
    bench = empirical_benchmark(DATA)
    assert bench["all_ok"] is True
    assert len(bench["rows"]) == 11
    moore = [r for r in bench["rows"] if "azimuthal shear" in r["quantity"]][0]
    assert moore["rel_error"] < 1e-12


def test_unified_task_all_ok(tmp_path, capsys):
    report = unified_task(DATA, ScalingProfile(), write_report=True,
                          out_dir=tmp_path)
    captured = capsys.readouterr()
    assert report["all_ok"] is True
    assert "UNIFIED TASK RESULT: ALL OK" in captured.out
    report_file = tmp_path / "unified_task_report.json"
    assert report_file.is_file()
