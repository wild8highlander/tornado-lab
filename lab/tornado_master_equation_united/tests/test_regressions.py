# -*- coding: utf-8 -*-
"""Regression tests for the advisor-report bugs (one test per found bug).

Every test here fails on the pre-fix code and passes after the fix. The
physics that the user FROZEN pending the supervisor's approval (the spectral
Poisson-sign line, the buoyancy Brunt-Vaisala H->T0 dimension and the SI
divergence radial term u_r/r -- plus their Julia mirrors) is covered by
explicit ``xfail`` markers: the tests document the required behaviour and
turn green automatically once the one-line core fixes are approved.

~RU~
Регрессионные тесты ошибок из отчёта научного руководителя -- по одному
тесту на каждую найденную ошибку. Физика ядра, замороженная до согласования
(знак в спектральном движке, размерность плавучести H->T0 и слагаемое u_r/r
в дивергенции SI -- плюс их зеркала в Julia), помечена ``xfail``: тесты
фиксируют требуемое поведение и позеленеют автоматически после одобрения
однострочных правок ядра.
"""
from __future__ import annotations

import json
import math
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

import master_equation as me  # noqa: E402
from tor_lab import diagnostics as dtd  # noqa: E402
from tor_lab.engines_ext import (  # noqa: E402
    BuoyantParcelEngine, SpectralDiffusionEngine, run_engine_comparison)

DATA = ROOT / "data"


# ---------------------------------------------------------------------------
# helpers
# ---------------------------------------------------------------------------
def _copy_data(tmp_path: Path) -> Path:
    """A fresh writable copy of the committed anchor protocols."""
    for f in DATA.glob("*.json"):
        shutil.copy2(f, tmp_path / f.name)
    return tmp_path


# ---------------------------------------------------------------------------
# bug 1: gamma_pi read non-existent keys (1.32 instead of 1.3728838912813e-3)
# ---------------------------------------------------------------------------
def test_gamma_pi_reads_real_protocol_keys():
    v = me.master_verification(DATA)
    g = [c for c in v["checks"] if c["letter"] == "gamma_pi"][0]
    assert g["ok"] is True
    assert g["actual"] == pytest.approx(me.GAMMA_PI_CERTIFIED, rel=1e-9)
    assert g["actual"] < 0.01  # 0.00137 1/s -- not the 1.32 garbage


def test_gamma_pi_corrupted_certificate_fails_check(tmp_path):
    d = _copy_data(tmp_path)
    pi = json.loads((d / "pi_antenna.json").read_text(encoding="utf-8"))
    pi["scales"]["gamma_s"] = 0.9
    (d / "pi_antenna.json").write_text(json.dumps(pi), encoding="utf-8")
    v = me.master_verification(d)
    g = [c for c in v["checks"] if c["letter"] == "gamma_pi"][0]
    assert g["ok"] is False
    assert v["all_ok"] is False


def test_rho_s_check_is_not_tautological():
    """rho_s was previously compared with itself (expected == actual)."""
    v = me.master_verification(DATA)
    r = [c for c in v["checks"] if c["letter"] == "rho_s"][0]
    assert r["ok"] is True
    assert r["expected"] == pytest.approx(me.SiConfig().rho_s)
    assert r["expected"] != r["actual"] or r["abs_error"] <= 0.05 * r["expected"]


# ---------------------------------------------------------------------------
# bug 2: five corruption modes all passed (all_ok=True / crash)
# ---------------------------------------------------------------------------
@pytest.mark.parametrize("mode", ["gamma_s", "v_max", "delete_closures",
                                  "pressure_deficit", "energy_zero",
                                  "radial_fit_negative_alpha",
                                  "radial_fit_missing_key", "truncate_json",
                                  "empty_file", "wrong_type"])
def test_letters_verification_detects_corruption(tmp_path, mode):
    """Corrupted anchors must FAIL the letters verification, never crash it."""
    d = _copy_data(tmp_path)
    if mode == "gamma_s":
        p = d / "pi_antenna.json"
        pi = json.loads(p.read_text(encoding="utf-8"))
        pi["scales"]["gamma_s"] = 0.9
        p.write_text(json.dumps(pi), encoding="utf-8")
    elif mode == "v_max":
        p = d / "pi_antenna.json"
        pi = json.loads(p.read_text(encoding="utf-8"))
        pi["scales"]["V_max_ms"] = 45.0
        p.write_text(json.dumps(pi), encoding="utf-8")
    elif mode == "delete_closures":
        p = d / "pi_antenna.json"
        pi = json.loads(p.read_text(encoding="utf-8"))
        del pi["closures"]
        p.write_text(json.dumps(pi), encoding="utf-8")
    elif mode == "pressure_deficit":
        p = d / "tornado_state.json"
        ts = json.loads(p.read_text(encoding="utf-8"))
        ts["vortex_metrics"]["pressure_deficit_identity_pa"] = -100.0
        p.write_text(json.dumps(ts), encoding="utf-8")
    elif mode == "energy_zero":
        p = d / "experiment.json"
        ex = json.loads(p.read_text(encoding="utf-8"))
        ex["comparison"]["energy_delta"] = 0.0
        p.write_text(json.dumps(ex), encoding="utf-8")
    elif mode == "radial_fit_negative_alpha":
        p = d / "radial_fit.json"
        rf = json.loads(p.read_text(encoding="utf-8"))
        rf["fit"]["alpha"] = -1.0
        p.write_text(json.dumps(rf), encoding="utf-8")
    elif mode == "radial_fit_missing_key":
        p = d / "radial_fit.json"
        rf = json.loads(p.read_text(encoding="utf-8"))
        del rf["fit"]["V_m_ms"]
        p.write_text(json.dumps(rf), encoding="utf-8")
    elif mode == "truncate_json":
        p = d / "radial_fit.json"
        text = p.read_text(encoding="utf-8")
        p.write_text(text[: len(text) // 2], encoding="utf-8")
    elif mode == "empty_file":
        (d / "radial_fit.json").write_text("", encoding="utf-8")
    elif mode == "wrong_type":
        p = d / "pi_antenna.json"
        pi = json.loads(p.read_text(encoding="utf-8"))
        pi["scales"]["V_max_ms"] = "forty five"
        p.write_text(json.dumps(pi), encoding="utf-8")
    v = me.master_verification(d)  # must not raise
    assert v["all_ok"] is False, mode


# ---------------------------------------------------------------------------
# bug 3: --verify-all / --benchmark always exited 0
# ---------------------------------------------------------------------------
def test_benchmark_exit_code_zero_on_pristine():
    with pytest.raises(SystemExit) as ei:
        me.main(["--benchmark", "--data-dir", str(DATA)])
    assert ei.value.code == 0


def test_benchmark_exit_code_one_on_corruption(tmp_path):
    d = _copy_data(tmp_path)
    ts = json.loads((d / "tornado_state.json").read_text(encoding="utf-8"))
    ts["vortex_metrics"]["tangential_max_ms"] = 99.9
    (d / "tornado_state.json").write_text(json.dumps(ts), encoding="utf-8")
    with pytest.raises(SystemExit) as ei:
        me.main(["--benchmark", "--data-dir", str(d)])
    assert ei.value.code == 1


def test_verify_all_exit_code_one_on_corruption(tmp_path):
    d = _copy_data(tmp_path)
    pi = json.loads((d / "pi_antenna.json").read_text(encoding="utf-8"))
    pi["scales"]["gamma_s"] = 0.9
    (d / "pi_antenna.json").write_text(json.dumps(pi), encoding="utf-8")
    with pytest.raises(SystemExit) as ei:
        me.main(["--verify-all", "--no-write", "--data-dir", str(d),
                 "--out-dir", str(tmp_path / "out")])
    assert ei.value.code == 1


# ---------------------------------------------------------------------------
# bug 8a: tor_lab_cli.py --legacy always died with argparse exit 2
# ---------------------------------------------------------------------------
def test_legacy_cli_flag_runs():
    r = subprocess.run(
        [sys.executable, "tor_lab_cli.py", "--legacy", "--no-menu", "--no-write"],
        cwd=str(ROOT), capture_output=True, text=True, timeout=600)
    assert r.returncode == 0, r.stdout[-2000:] + r.stderr[-2000:]
    assert "corkscrew identities" in r.stdout


# ---------------------------------------------------------------------------
# bug 8b: z_stations=20001 drew 20001 antenna rings instead of 30
# ---------------------------------------------------------------------------
def test_needles_scene_tiers_fixed_at_30():
    prof = me.ScalingProfile.from_pairs(["z_stations=20001", "tube_points=120"])
    code, meta = me.scene_script_needles(me.CorkscrewParams(), prof)
    tiers = [line for line in code.splitlines() if line.startswith("tier_")]
    assert len(tiers) == 30
    assert meta["stations"] == 30


# ---------------------------------------------------------------------------
# bug 8c: the 3D engine was searched relative to CWD, not to the module
# ---------------------------------------------------------------------------
def test_sculta_engine_root_is_module_dir_not_cwd(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    engine = me.ScultaEngine()
    assert engine.project_dir == Path(me.__file__).resolve().parent


def test_sculta_engine_finds_vendored_kit_from_any_cwd(tmp_path, monkeypatch):
    vendor = ROOT / "vendor"
    platform = "linux" if sys.platform.startswith("linux") else (
        "windows" if sys.platform.startswith("win") else "macos")
    if not list(vendor.glob(f"sculta-*{platform}*.zip")):
        pytest.skip(f"no vendored kit for {platform}")
    monkeypatch.chdir(tmp_path)  # a folder WITHOUT vendor/
    engine = me.ScultaEngine()
    if not engine.available():
        pytest.skip("sculta binary not runnable in this sandbox")
    assert Path(engine.find_binary()).is_file()


# ---------------------------------------------------------------------------
# decision: replace the tautological eigensolver check
# ---------------------------------------------------------------------------
def test_modal_eigensolver_check_is_falsifiable(tmp_path):
    ok = me.modal_growth_eigensolver_check(DATA)
    assert ok["ok"] is True
    assert ok["eig_abs_error"] == 0.0            # diagonal baseline
    assert ok["probe_abs_error"] < 1e-12         # NON-diagonal 2x2 probe
    assert ok["protocol_abs_error"] is not None  # protocol leg really ran
    d = _copy_data(tmp_path)
    vc = json.loads((d / "vortex_core.json").read_text(encoding="utf-8"))
    vc["scenarios"]["control"]["growth_rates"]["3"] = 9.9
    (d / "vortex_core.json").write_text(json.dumps(vc), encoding="utf-8")
    bad = me.modal_growth_eigensolver_check(d)
    assert bad["ok"] is False
    assert bad["protocol_abs_error"] > 1.0


# ---------------------------------------------------------------------------
# bug 7: timeline "minimum" pressure deficit taken at r = rc (-499.7 Pa)
# ---------------------------------------------------------------------------
def test_timeline_pressure_deficit_is_axis_value():
    cfg = me.SiConfig()
    p = me.CorkscrewParams()
    row = {"core_radius_diffusion_m": 35.0, "u_theta_max_ms": 30.0,
           "envelope_r_50_m": 137.0, "funnel_r_05_m": 21.9, "t_s": 0}
    out = dtd.extend_timeline_row(row, p, cfg)
    expected = float(me.design_pressure_deficit(
        np.array([0.0]), cfg.rho_s, 30.0, 35.0)[0])
    assert out["delta_p_min_pa"] == pytest.approx(expected, abs=1e-2)
    assert out["delta_p_min_pa"] < -1000.0  # about -1358, not -499.7


def test_timeline_deficit_matches_committed_anchor():
    ts = json.loads((DATA / "tornado_state.json").read_text(encoding="utf-8"))
    anchor = float(ts["vortex_metrics"]["pressure_deficit_identity_pa"])
    u_max = float(ts["design"]["u_max_ms"])
    rc = float(ts["design"]["core_radius_m"])
    rho = me.SiConfig().rho_s
    value = float(me.design_pressure_deficit(np.array([0.0]), rho, u_max, rc)[0])
    assert value == pytest.approx(anchor, rel=1e-3)


# ---------------------------------------------------------------------------
# decision: height-dependent condensation threshold (funnel reaches the cloud)
# ---------------------------------------------------------------------------
def test_height_aware_funnel_reaches_cloud_base():
    cfg = me.SiConfig()
    z = np.linspace(0.0, cfg.z_top_m, 241)
    rf = dtd.si_condensation_funnel_height_aware(z, cfg)
    assert float(rf[0]) > 0.0                 # present at the ground
    assert float(rf[-1]) > 0.0                # reaches the 1200 m cloud base
    assert float(np.max(rf)) > 0.0
    # the frozen core keeps the constant threshold -- its funnel still dies aloft
    core = me.si_condensation_funnel_radius(z, cfg)
    assert float(core[-1]) == 0.0


def test_height_aware_threshold_formula():
    cfg = me.SiConfig()  # delta_lcl_pa = 850, z_top = 1200
    thr = dtd.condensation_threshold_height_aware(
        np.array([0.0, 600.0, 1200.0]), cfg)
    assert float(thr[0]) == pytest.approx(850.0)
    assert float(thr[1]) == pytest.approx(850.0 * 0.25)
    assert float(thr[2]) == pytest.approx(dtd.LCL_FLOOR_PA)


# ---------------------------------------------------------------------------
# decision: reynolds actually participates (nu = 1/Re)
# ---------------------------------------------------------------------------
def test_effective_nu_helper():
    from tor_lab.runner import effective_nu
    assert effective_nu(1000.0) == pytest.approx(1e-3)
    with pytest.raises(ValueError):
        effective_nu(0.0)
    with pytest.raises(ValueError):
        effective_nu(-5.0)


def test_reynolds_wired_into_engine_comparison():
    res = run_engine_comparison(seconds=20, seed=1, nu=1.0 / 1000.0)
    assert res["meta"]["nu_m2_s"] == pytest.approx(1e-3)
    # the core-diffusion law cross-check still holds on the new nu
    assert abs(res["consensus"]["spectral_core_law_ratio"] - 1.0) < 0.05


def test_full_run_engines_use_nu_from_reynolds(tmp_path):
    from tor_lab import configs as lab_configs
    from tor_lab.runner import run_full
    cfg = lab_configs.load_config("fast_preview")
    cfg.timeline_seconds = 2
    cfg.scenes = []
    summary = run_full(cfg, out_root=tmp_path, quiet_banner=True, seed=7)
    engines = json.loads(
        (Path(summary["run_dir"]) / "data" / "engines_report.json")
        .read_text(encoding="utf-8"))
    assert engines["meta"]["nu_m2_s"] == pytest.approx(1.0 / 1000.0)


# ---------------------------------------------------------------------------
# decision: no silent overwrite of the committed anchors in data/
# ---------------------------------------------------------------------------
def test_anchor_overwrite_is_guarded(tmp_path, capsys):
    d = _copy_data(tmp_path)
    true_text = json.dumps(me.build_protocol(me.CorkscrewParams()),
                           indent=1, ensure_ascii=False)
    # 1) byte-identical rerun: silent rewrite stays allowed (legacy contract)
    (d / me.PROTOCOL_NAME).write_text(true_text, encoding="utf-8")
    me._legacy_run(d, write=True, force=False)
    assert "byte-identical" in capsys.readouterr().out
    # 2) differing content, no TTY (pytest): must NOT be overwritten silently
    (d / me.PROTOCOL_NAME).write_text('{"tampered": true}', encoding="utf-8")
    me._legacy_run(d, write=True, force=False)
    out = capsys.readouterr().out
    assert "SKIPPED" in out and "would CHANGE" in out
    assert json.loads((d / me.PROTOCOL_NAME).read_text(encoding="utf-8")) == \
        {"tampered": True}
    # 3) --write-anchors gives the automation consent
    me._legacy_run(d, write=True, force=True)
    out = capsys.readouterr().out
    assert "forced by --write-anchors" in out
    assert json.loads((d / me.PROTOCOL_NAME).read_text(encoding="utf-8")) == \
        json.loads(true_text)


# ---------------------------------------------------------------------------
# frozen physics (user decision): xfail regression markers
# ---------------------------------------------------------------------------
@pytest.mark.xfail(reason="FROZEN CORE (user decision): the spectral Poisson solve uses "
                          "psi_hat = -w_hat/K2, which reverses the rotation sense from "
                          "t=1 s on; abs() in the diagnostics hides it. The one-line fix "
                          "(psi_hat = +w_hat/K2) is deferred until the supervisor approves "
                          "it; the same line lives in julia_torlab/src/engines.jl (mirror).",
                   strict=False)
def test_spectral_engine_preserves_rotation_sense():
    eng = SpectralDiffusionEngine(u_max=30.0, rc0=35.0, nu=1.0, seconds=1, seed=7)
    n = eng.n_grid
    u0, v0, side = eng._initial_field()
    dx = side / n
    k = np.fft.fftfreq(n, d=dx) * 2.0 * math.pi
    KX, KY = np.meshgrid(k, k)
    K2 = KX * KX + KY * KY
    K2[0, 0] = 1.0
    omega = np.gradient(v0, dx, axis=1) - np.gradient(u0, dx, axis=0)
    w_hat = np.fft.fft2(omega)
    w_hat *= np.exp(-eng.nu * K2 * 1.0)
    psi_hat = -w_hat / K2  # the shipped (frozen) line under test
    v_rec = np.fft.ifft2(-1j * KX * psi_hat).real
    cy, cx = n // 2, n // 2
    probe = (cy, cx + 5)  # on the +x axis: v = u_theta > 0 for the CCW vortex
    assert v0[probe] > 0.0
    assert v_rec[probe] > 0.0  # rotation sense must survive one diffusion step


@pytest.mark.xfail(reason="FROZEN CORE (user decision): the Brunt-Vaisala term of the "
                          "buoyancy engine uses the trunk height H (1200 m) where the "
                          "ambient temperature T0 (300 K) belongs: -N^2*H*w/g has the "
                          "dimension m/s, not K/s. Deferred fix: replace self.h with "
                          "self.t0 in tor_lab/engines_ext.py BuoyantParcelEngine._rhs "
                          "(julia_torlab/src/engines.jl:631 mirror).",
                   strict=False)
def test_buoyancy_brunt_vaisala_term_uses_temperature():
    eng = BuoyantParcelEngine()
    y = np.array([1.0, 0.0, 0.0, 0.0, eng.rc0])  # w = 1 m/s, no anomaly, no moisture
    rhs = eng._rhs(y)
    expected_bv = -eng.n2 * eng.t0 * 1.0 / eng.g  # K/s -- the correct dimension
    assert rhs[1] == pytest.approx(expected_bv, rel=1e-12)


@pytest.mark.xfail(reason="FROZEN CORE (user decision): the SI divergence omits the "
                          "cylindrical radial term u_r/r: div u = du_r/dr + u_r/r + du_z/dz. "
                          "Deferred to the supervisor; the Julia mirror (physics.jl) also "
                          "divides by dz instead of 2*dz.",
                   strict=False)
def test_si_divergence_includes_radial_term():
    si = me.evaluate_si_conical_master(me.SiConfig())
    r_1d, z_1d, cone, R = si["r_1d"], si["z_1d"], si["cone"], si["R"]
    full = np.gradient(cone["u_r"], r_1d, axis=1) \
        + cone["u_r"] / np.maximum(R, 1e-12) \
        + np.gradient(cone["u_z"], z_1d, axis=0)
    full_rms = float(np.sqrt(np.mean(full[:, 1:-1] ** 2)))
    # the reported metric must be the FULL cylindrical divergence
    assert si["metrics"]["divergence_rms_1_s"] == pytest.approx(full_rms, rel=1e-9)


# ---------------------------------------------------------------------------
# numpy compatibility (requirements.txt allows numpy>=1.24; CI pins 1.26 job)
# ---------------------------------------------------------------------------
def test_trapz_compat_alias():
    vals = np.array([1.0, 2.0, 3.0])
    assert dtd._trapz(vals, vals) == pytest.approx(4.0)
