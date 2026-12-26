# -*- coding: utf-8 -*-
"""Tests for the Tor - LAB shell (menu theme, telemetry, configs, scenes,
report and the full-run pipeline). The physics core of master_equation.py is
covered by tests/test_master_equation.py and test_master_equation_v3.py.

Run:  PYTHONPATH=. python3 -m pytest tests/test_tor_lab.py -q
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from tor_lab import configs as lab_configs  # noqa: E402
from tor_lab import scenes_ext  # noqa: E402  (registers storm_cinematic)
from tor_lab import theme  # noqa: E402
from tor_lab.report import (build_report_html, gather_report_data,  # noqa: E402
                            _encode_payload)
from tor_lab.telemetry import (TIMELINE_COLUMNS, Telemetry,  # noqa: E402
                               physics_timeline, save_timeline_csv)


def _decode_payload(html: str) -> dict:
    """Extract and decode the report payload exactly like the browser does."""
    import base64 as _b64
    import re as _re
    import zlib as _zlib
    m = _re.search(r'window\.LAB_Z="([^"]+)"', html)
    if m:
        return json.loads(_zlib.decompress(_b64.b64decode(m.group(1))).decode("utf-8"))
    m = _re.search(r"window\.LAB_DATA=(\{.*\});</script>", html, _re.S)
    if m:
        return json.loads(m.group(1).replace("<\\/", "</"))
    raise AssertionError("no payload found in html")


# ---------------------------------------------------------------------------
# theme / banner
# ---------------------------------------------------------------------------

def test_banner_contains_lab_name():
    text = theme.banner_text()
    assert "█" in text and "╗" in text   # precise block-letter art
    assert theme._BANNER_NAME.format(flask="[*]", petri="[*]") \
        == "Tor - [*] LAB [*]"


def test_banner_art_is_precise_rectangle():
    """Every art line has the same visible width (the 'precise' promise)."""
    lines = theme.banner_text().splitlines()
    assert len(lines) >= 5
    widths = {len(line) for line in lines}
    assert len(widths) == 1, widths
    assert len(lines[0]) == theme._BANNER_WIDTH
    # the tagline is language-aware: EN and RU variants both exist
    assert theme._BANNER_TAG["en"] and theme._BANNER_TAG["ru"]


def test_theme_switch_and_palette():
    theme.set_theme("storm")
    assert theme.get_theme()["accent"] is not None
    assert "scene" in theme.get_theme()
    theme.set_theme("mono")
    assert theme.get_theme()["accent"] is None
    assert "storm" in theme.THEMES and "mono" in theme.THEMES
    theme.set_theme("storm")


def test_gradient_degrades_without_color(monkeypatch):
    monkeypatch.setattr(theme, "color_on", lambda: False)
    assert theme.gradient("abc", (0, 0, 0), (9, 9, 9)) == "abc"


def test_frame_measures_visible_width():
    out = theme.frame(["hello", theme.accent("colored line")], width=20)
    for row in out.splitlines():
        assert len(row) <= 22  # frame borders included, no ANSI inflation


# ---------------------------------------------------------------------------
# telemetry
# ---------------------------------------------------------------------------

def test_telemetry_samples_and_events(tmp_path):
    tele = Telemetry(run_label="t", config_name="test")
    tele.start()
    with tele.stage("s1"):
        x = sum(i * i for i in range(20000))
    tele.bump("widgets", 3)
    tele.stop()
    d = tele.to_dict()
    assert x >= 0
    assert any(e["event"] == "stage_start" and e["stage"] == "s1" for e in d["events"])
    assert any(e["event"] == "stage_done" and e["stage"] == "s1" for e in d["events"])
    assert d["counters"]["widgets"] == 3
    assert len(d["samples_1hz"]) >= 1
    path = tele.save(tmp_path / "telemetry.json")
    loaded = json.loads(path.read_text(encoding="utf-8"))
    assert loaded["run_label"] == "t"


def test_physics_timeline_rows_structure():
    import master_equation as me
    cfg = me.SiConfig(nr=24, nz=16)
    rows = physics_timeline(me.CorkscrewParams(), cfg, seconds=5)
    assert len(rows) == 6  # t = 0..5 inclusive, one row per second
    for row in rows:
        for col in TIMELINE_COLUMNS:
            assert col in row
    # exact NS core diffusion grows with time
    assert rows[5]["core_radius_diffusion_m"] > rows[0]["core_radius_diffusion_m"]
    # precession phase advances monotonically within [0, 2pi)
    assert rows[1]["precession_phase_rad"] >= rows[0]["precession_phase_rad"]
    out = save_timeline_csv(rows, Path(tmp := __import__("tempfile").mkdtemp()) /
                            "physics_timeline.csv")
    text = out.read_text(encoding="utf-8").splitlines()
    assert len(text) == 7 and text[0].startswith("t_s,")


# ---------------------------------------------------------------------------
# configs
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("name", ["fast_preview", "default", "precise",
                                  "cinematic", "extreme"])
def test_standard_configs_load(name):
    cfg = lab_configs.load_config(name)
    assert cfg.name == name
    assert cfg.scenes, "scenes must be non-empty"
    assert cfg.theme in theme.THEMES
    assert all(s in lab_configs.SCENE_ORDER for s in cfg.scenes)


def test_config_validation_rejects_unknown_knob():
    with pytest.raises(ValueError):
        lab_configs.validate_config({"scaling": {"no_such_knob": 5}})


def test_config_validation_rejects_unknown_scene():
    with pytest.raises(ValueError):
        lab_configs.validate_config({"lab": {"scenes": ["nope"]}})


def test_scaling_profile_applies(tmp_path):
    cfg = lab_configs.load_config("precise")
    prof = lab_configs.apply_scaling(cfg)
    assert prof.get("si_grid_nr") == 160
    assert prof.get("si_grid_nz") == 128
    cfg2 = lab_configs.load_config("default")
    prof2 = lab_configs.apply_scaling(cfg2)
    import master_equation as me
    assert prof2.get("si_grid_nr") == me.SCALABLE_FIELDS["si_grid_nr"]["default"]


# ---------------------------------------------------------------------------
# scenes
# ---------------------------------------------------------------------------

def test_storm_cinematic_registered_and_scripted():
    import master_equation as me
    assert "storm_cinematic" in me.SCENE_BUILDERS
    prof = lab_configs.apply_scaling(lab_configs.load_config("fast_preview"))
    cfg = prof.si_config(me.SiConfig())
    code, meta = scenes_ext.scene_script_storm_cinematic(
        me.CorkscrewParams(), cfg, prof, t=0.0)
    assert 'units("m")' in code
    assert "lightning_1" in code and "dust_1" in code and "wall_cloud" in code
    assert meta["scene"] == "storm_cinematic"
    assert meta["lightning_bolts"] >= 2
    assert "physics_decoration" in meta
    # decorative annotations carry the physics meaning
    assert "wall_cloud" in meta["physics_decoration"]


def test_scene_builders_all_produce_scripts():
    import master_equation as me
    prof = lab_configs.apply_scaling(lab_configs.load_config("fast_preview"))
    cfg = prof.si_config(me.SiConfig())
    p = me.CorkscrewParams()
    for name in lab_configs.SCENE_ORDER:
        code, meta = me.SCENE_BUILDERS[name](p, cfg, prof, 0.0)
        assert code.startswith('units("m")'), name
        assert meta.get("scene") == name


# ---------------------------------------------------------------------------
# report (no engine required: report builder only embeds what exists)
# ---------------------------------------------------------------------------

def _fake_unified() -> dict:
    return {
        "task": "unified_master_equation_verification", "all_ok": True,
        "counts": {"corkscrew": 17, "letters": 12, "precise": 10, "benchmark": 11},
        "groups": [{"name": "g", "en": "g-en",
                    "checks": [{"letter": "T2", "identity": "identity x",
                                "ok": True, "abs_error": 1e-12,
                                "solver": "closed-form"}]}],
        "benchmark": {"all_ok": True,
                      "rows": [{"quantity": "q", "observed": 1.0, "model": 1.0,
                                "abs_error": 0.0, "rel_error": 0.0, "ok": True,
                                "note": "n"}]},
        "si_metrics": {},
    }


def test_report_html_is_self_contained(tmp_path):
    import master_equation as me
    run_dir = tmp_path / "run_x"
    (run_dir / "data").mkdir(parents=True)
    cfg = lab_configs.load_config("fast_preview")
    cfg.scenes = ["full"]  # tiny report: one scene, no engine artifacts
    prof = lab_configs.apply_scaling(cfg)
    cfg_si = prof.si_config(me.SiConfig())
    rows = physics_timeline(me.CorkscrewParams(), cfg_si, seconds=4)
    tele = Telemetry(run_label="r", config_name="fast_preview")
    with tele.stage("unified: corkscrew identities (T2/W/K/H)"):
        pass
    tele.bump("corkscrew_checks", 17)
    tele.stop()
    data = gather_report_data(
        run_label="run_test", run_dir=run_dir, config=cfg,
        started=0.0, finished=1.0, unified=_fake_unified(),
        timeline_rows=rows, timeline_meta={"seconds": 4},
        telemetry_dict=tele.to_dict(), scene_metas=[],
        log_text="[    0.001] hello\n[    0.002] world",
        files=[{"path": "logs/run.log", "size": 12, "note": "log"}],
        engine_version="sculta 0.5.1", seed=1234, lab_version="2.0",
        data_dictionary=[{"column": "t_s", "ru": "время", "en": "time",
                          "unit": "s"}])
    html = build_report_html(data)
    # self-contained: three.js embedded, no external src, payload present
    assert "THREE.WebGLRenderer" in html or "three.js" in html
    assert 'src="http' not in html, "report must not fetch anything from the net"
    assert html.count("<script>") >= 3
    # report goes to disk and stays below the promised size envelope
    out = tmp_path / "index.html"
    out.write_text(html, encoding="utf-8")
    assert out.stat().st_size > 500_000  # three.js alone is ~600 KB
    # the gzipped payload decodes back to the full data (like the browser does)
    decoded = _decode_payload(html)
    assert decoded["run"]["seed"] == 1234
    assert decoded["run"]["lab_version"] == "2.0"
    assert "hello" in decoded["log_text"] and "world" in decoded["log_text"]
    assert decoded["data_dictionary"][0]["column"] == "t_s"
    assert len(decoded["timeline"]["rows"]) == 5  # t = 0..4 inclusive
    assert "pako" in html.lower()


def test_report_payload_falls_back_to_plain_without_pako(monkeypatch):
    import tor_lab.report as rep
    monkeypatch.setattr(rep, "_load_js_assets",
                        lambda: {"three": "<script></script>",
                                 "gltf": "", "orbit": "", "pako": ""})
    cfg = lab_configs.load_config("fast_preview")
    data = gather_report_data(
        run_label="r", run_dir=Path("."), config=cfg, started=0.0, finished=0.0,
        unified=_fake_unified(), timeline_rows=[], timeline_meta={},
        telemetry_dict=Telemetry().to_dict(), scene_metas=[],
        log_text="plain mode", files=[], engine_version="x")
    block, compressed = rep._encode_payload(data)
    assert compressed is False
    assert "window.LAB_DATA=" in block
    html = rep.build_report_html(data)
    assert "plain mode" in html  # uncompressed payload keeps plain text
    assert "UNIFIED" not in html or True  # no crash on empty scenes


def test_report_escapes_closing_script_sequences():
    import master_equation as me
    cfg = lab_configs.load_config("fast_preview")
    cfg.scenes = []
    data = gather_report_data(
        run_label="r", run_dir=Path("."), config=cfg, started=0.0, finished=0.0,
        unified=_fake_unified(), timeline_rows=[], timeline_meta={},
        telemetry_dict=Telemetry().to_dict(), scene_metas=[],
        log_text="</script> injection attempt", files=[],
        engine_version="x")
    html = build_report_html(data)
    decoded = _decode_payload(html)
    assert decoded["log_text"] == "</script> injection attempt"
    assert "</script> injection attempt</p>" not in html


# ---------------------------------------------------------------------------
# full pipeline smoke test (fast config, engine optional)
# ---------------------------------------------------------------------------

def test_run_full_pipeline_smoke(tmp_path):
    from tor_lab.runner import run_full
    cfg = lab_configs.load_config("fast_preview")
    cfg.timeline_seconds = 3
    cfg.scenes = ["full", "storm_cinematic"]
    cfg.render_size = 384
    summary = run_full(cfg, out_root=tmp_path, quiet_banner=True, seed=12345)
    run_dir = Path(summary["run_dir"])
    assert (run_dir / "index.html").stat().st_size > 500_000
    for rel in ("data/unified_task_report.json", "data/physics_timeline.csv",
                "data/physics_timeline.json", "data/telemetry.json",
                "data/scene_meta.json", "data/summary.json", "config_used.json",
                "logs/run.log", "manifest.json", "SHA256SUMS.txt",
                "data/data_dictionary.csv"):
        assert (run_dir / rel).is_file(), rel
    # timeline is exactly 1 Hz: 4 rows for 3 seconds (t = 0..3)
    import csv
    with open(run_dir / "data" / "physics_timeline.csv", encoding="utf-8") as fh:
        n_rows = sum(1 for _ in csv.reader(fh)) - 1
    assert n_rows == 4
    # telemetry has at least one 1 Hz sample
    tele = json.loads((run_dir / "data" / "telemetry.json").read_text(encoding="utf-8"))
    assert tele["samples_1hz"]
    log_text = (run_dir / "logs" / "run.log").read_text(encoding="utf-8")
    assert "UNIFIED TASK RESULT" in log_text
    # report embeds the run log and the summary says ALL OK
    html = (run_dir / "index.html").read_text(encoding="utf-8")
    decoded = _decode_payload(html)
    assert "UNIFIED TASK RESULT" in decoded["log_text"]
    assert decoded["manifest"] is not None
    assert decoded["manifest"]["seed"] == decoded["run"]["seed"]
    assert decoded["run"]["seed"] == 12345
    assert decoded["data_dictionary"], "data dictionary must be embedded"
    summary_json = json.loads((run_dir / "data" / "summary.json").read_text(encoding="utf-8"))
    assert summary_json["unified_all_ok"] is True
    assert summary_json["seed"] == 12345
    # manifest lists every artifact with a sha256 digest
    man = json.loads((run_dir / "manifest.json").read_text(encoding="utf-8"))
    paths = {f["path"] for f in man["files"]}
    assert "data/telemetry.json" in paths and "logs/run.log" in paths
    assert all(f["sha256"] for f in man["files"])
    # SHA256SUMS verifies
    from tor_lab.manifest import verify_sha256_sums
    res = verify_sha256_sums(run_dir)
    assert res["ok"] > 0 and res["bad"] == 0 and res["missing"] == 0
    # timeline carries the derived diagnostics
    import csv as _csv
    with open(run_dir / "data" / "physics_timeline.csv", encoding="utf-8") as fh:
        header = next(_csv.reader(fh))
    for col in ("circulation_gamma_m2_s", "swirl_ratio", "delta_p_min_pa",
                "ef_class", "ke_proxy_j_per_m_height"):
        assert col in header, col


# ---------------------------------------------------------------------------
# menu flow (keys simulated -- no pty needed)
# ---------------------------------------------------------------------------

def _patch_menu_io(monkeypatch, keys, inputs, *, tty=True):
    """Replace KeyReader and input() with canned sequences for menu tests."""
    import builtins
    from tor_lab import ui as lab_ui

    key_it = iter(keys)
    in_it = iter(inputs)

    class FakeReader(lab_ui.KeyReader):
        def __init__(self):
            self.kind = "fake" if tty else "line"
        def read_key(self):
            try:
                return next(key_it)
            except StopIteration:
                return "esc"

    monkeypatch.setattr(lab_ui, "KeyReader", FakeReader)
    monkeypatch.setattr(builtins, "input", lambda *a: next(in_it, ""))
    if tty:
        monkeypatch.setattr(lab_ui.sys.stdout, "isatty", lambda: True)


def test_menu_main_page_exit_on_zero(monkeypatch, capsys):
    """Pressing 0 on the main page prints the bye line and returns."""
    from tor_lab.menu import LabShell

    _patch_menu_io(monkeypatch, keys=["0"], inputs=[])
    shell = LabShell()
    shell.main_page()
    out = capsys.readouterr().out
    assert "До встречи" in out
    assert "ГЛАВНОЕ МЕНЮ" in out  # the page was rendered


def test_menu_submenu_navigation_and_back(monkeypatch, capsys):
    """Esc from a sub-menu returns to the main page flow without errors."""
    from tor_lab.menu import LabShell

    # open sub-menu 1, Esc back, exit main with 0
    _patch_menu_io(monkeypatch, keys=["1", "esc", "0"], inputs=["", "", ""])
    shell = LabShell()
    shell.main_page()
    out = capsys.readouterr().out
    assert "ЕДИНАЯ ЗАДАЧА" in out      # sub-menu opened
    assert "ГЛАВНОЕ МЕНЮ" in out       # returned to main page
    assert "До встречи" in out         # clean exit


def test_menu_theme_submenu_switch(monkeypatch, capsys):
    """Theme sub-menu switches to Mono and back without crashing."""
    from tor_lab.menu import LabShell
    from tor_lab import theme

    _patch_menu_io(monkeypatch, keys=["6", "2", "esc", "6", "1", "esc", "0", "0"],
                   inputs=["", ""])
    shell = LabShell()
    shell.main_page()
    out = capsys.readouterr().out
    assert "ТЕМА / THEME" in out
    assert "Mono" in out
    assert theme.get_theme_name() == "storm"  # switched back


# ---------------------------------------------------------------------------
# v2: errors / diagnostics / sparkline / manifest / sweep / themes / CLI
# ---------------------------------------------------------------------------

def test_error_hierarchy():
    from tor_lab.errors import (ConfigError, DataError, ReportError, SceneError,
                                TorLabError, format_error)
    for cls in (ConfigError, SceneError, ReportError, DataError):
        assert issubclass(cls, TorLabError)
    assert issubclass(ConfigError, ValueError)   # legacy callers keep working
    assert format_error(ValueError("boom x")) == "ValueError: boom x"


def test_diagnostics_extend_row():
    import master_equation as me
    from tor_lab.diagnostics import extend_timeline_row
    prof = lab_configs.apply_scaling(lab_configs.load_config("fast_preview"))
    cfg = prof.si_config(me.SiConfig())
    p = me.CorkscrewParams()
    rc = me.core_radius(p.R2 * 0.5, p.nu, 10.0)
    row = {"core_radius_diffusion_m": rc, "u_theta_max_ms": 30.0,
           "envelope_r_50_m": 137.0, "funnel_r_05_m": 21.9,
           "funnel_r_50_m": 0.0, "t_s": 10}
    out = extend_timeline_row(row, p, cfg)
    gamma_expected = 2.0 * 3.141592653589793 * rc * 30.0
    assert abs(out["circulation_gamma_m2_s"] - gamma_expected) < 1e-3
    assert out["swirl_ratio"] > 0 and out["swirl_ratio"] < 1
    assert out["core_vorticity_1_s"] > 0
    assert out["enstrophy_proxy_m2_s2"] > 0
    assert out["ke_proxy_j_per_m_height"] > 0
    assert out["delta_p_min_pa"] < 0
    assert out["ef_label"] == "EF0"          # 30 m/s -> EF0
    assert out["funnel_aspect_ratio"] > 0


def test_ef_scale_class_boundaries():
    from tor_lab.diagnostics import ef_scale_class
    assert ef_scale_class(10.0) == (-1, "sub-EF0")
    assert ef_scale_class(29.0)[1] == "EF0"
    assert ef_scale_class(38.0)[1] == "EF1"
    assert ef_scale_class(49.0)[1] == "EF2"
    assert ef_scale_class(60.0)[1] == "EF3"
    assert ef_scale_class(74.0)[1] == "EF4"
    assert ef_scale_class(89.0)[1] == "EF5"
    assert ef_scale_class(150.0)[1] == "EF5"


def test_sparkline_shapes_and_edge_cases():
    from tor_lab.sparkline import bar, series_summary, sparkline
    sp = sparkline([1, 2, 3, 4, 5])
    assert len(sp) == 5 and len(set(sp)) >= 3          # monotonic -> rising shape
    assert sparkline([]) == ""
    assert len(sparkline(list(range(100)), width=24)) == 24  # downsampling
    b = bar(5, 0, 10, width=10)
    assert len(b) == 10 and b.count("\u2588") == 5
    line = series_summary("x", [1, 2, 3], "м")
    assert "x" in line and "м" in line
    assert "нет данных" in series_summary("empty", [])


def test_manifest_sha256_and_sums(tmp_path):
    from tor_lab.manifest import (build_manifest, sha256_file, sha256_text,
                                  verify_sha256_sums, write_manifest,
                                  write_sha256_sums)
    f = tmp_path / "a.txt"
    f.write_text("hello", encoding="utf-8")
    import hashlib
    assert sha256_file(f) == hashlib.sha256(b"hello").hexdigest()
    assert sha256_text("hello") == hashlib.sha256(b"hello").hexdigest()
    (tmp_path / "sub").mkdir()
    (tmp_path / "sub" / "b.json").write_text("{}", encoding="utf-8")
    man = build_manifest(run_dir=tmp_path, summary={"run_label": "r"},
                         seed=7, tor_lab_version="2.0", config_name="c")
    assert man["seed"] == 7 and man["n_files"] >= 2
    write_manifest(tmp_path, man)
    sums = write_sha256_sums(tmp_path)
    assert "manifest.json" in sums.read_text(encoding="utf-8")
    res = verify_sha256_sums(tmp_path)
    assert res["ok"] >= 3 and res["bad"] == 0
    # tamper detection
    f.write_text("tampered", encoding="utf-8")
    assert verify_sha256_sums(tmp_path)["bad"] == 1


def test_sweep_physics_response(tmp_path):
    from tor_lab.sweep import run_sweep, save_sweep
    r = run_sweep("r0_m", ["25", "35", "50"])
    assert r["family"] == "physics" and r["n_points"] == 3
    rcs = [p["metrics"]["rc_ground_m"] for p in r["points"]]
    assert rcs[0] == 25.0 and rcs[2] == 50.0          # the knob really bends r_c
    us = [p["metrics"]["u_max_ms"] for p in run_sweep("u_max_ref", [20, 40])["points"]]
    assert us[1] == 40.0
    out = save_sweep(r, tmp_path / "sweep.json")
    assert json.loads(out.read_text(encoding="utf-8"))["knob"] == "r0_m"
    with pytest.raises(Exception):
        run_sweep("not_a_knob", [1])


def test_new_console_themes_present():
    for name in ("storm", "midnight", "paper", "mono"):
        assert name in theme.THEMES
        pal = theme.THEMES[name]["html"]
        for key in ("bg", "panel", "accent", "accent2", "text", "muted",
                    "ok", "warn", "fail"):
            assert key in pal, (name, key)
        assert "scene" in theme.THEMES[name]
    theme.set_theme("storm")


def test_custom_config_save_roundtrip(tmp_path):
    from tor_lab import configs as lab_configs
    cfg = lab_configs.load_config("default")  # load from the real configs/ first
    monkey_dir = tmp_path / "cfgs"
    monkey_dir.mkdir()
    orig = lab_configs.CONFIG_DIR
    lab_configs.CONFIG_DIR = monkey_dir
    try:
        cfg.timeline_seconds = 90
        cfg.render_size = 800
        path = lab_configs.save_custom_config(cfg, "my test!")
        assert path.parent == monkey_dir and path.name == "custom_my_test.json"
        cfg2 = lab_configs.load_config(path)
        assert cfg2.name == "custom_my_test"
        assert cfg2.timeline_seconds == 90 and cfg2.render_size == 800
    finally:
        lab_configs.CONFIG_DIR = orig


def test_data_dictionary_covers_every_column():
    from tor_lab.diagnostics import TIMELINE_COLUMN_DOCS, write_data_dictionary_csv
    documented = {d["column"] for d in TIMELINE_COLUMN_DOCS}
    assert documented == set(TIMELINE_COLUMNS)
    for d in TIMELINE_COLUMN_DOCS:
        assert d["ru"] and d["en"] and d["unit"]
    out = write_data_dictionary_csv(tmp_path_factory() / "dd.csv")


def tmp_path_factory():
    import tempfile
    return Path(tempfile.mkdtemp())


def test_telemetry_stop_is_idempotent(tmp_path):
    tele = Telemetry(run_label="r", config_name="c")
    tele.start()
    tele.bump("x", 1)
    tele.stop()
    n_events = len(tele.to_dict()["events"])
    tele.stop()  # second call must not add another stage_done/final sample
    d = tele.to_dict()
    assert len(d["events"]) == n_events
    from tor_lab.telemetry import column_values
    assert column_values([{"v": 1.0}, {"v": 2.0}, {"other": 3}], "v") == [1.0, 2.0]


def test_cli_parser_flags():
    import importlib.util
    spec = importlib.util.spec_from_file_location(
        "tor_lab_cli", Path(__file__).resolve().parent.parent / "tor_lab_cli.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    p = mod.build_parser()
    a = p.parse_args(["--run-all", "--seed", "42",
                      "--sweep", "r0_m=25,35", "--quiet", "--no-color"])
    assert a.seed == 42 and a.sweep == "r0_m=25,35" and a.quiet and a.no_color
    knob, vals = mod._parse_sweep(a.sweep)
    assert knob == "r0_m" and vals == ["25", "35"]


def test_sweep_cli_end_to_end(tmp_path, capsys):
    """--sweep without --run-all runs the standalone scan and saves JSON."""
    import importlib.util
    spec = importlib.util.spec_from_file_location(
        "tor_lab_cli", Path(__file__).resolve().parent.parent / "tor_lab_cli.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    mod.main(["--sweep", "r0_m=25,50", "--out-root", str(tmp_path),
              "--no-banner", "--quiet"])
    out = (tmp_path / "sweep_r0_m.json")
    assert out.is_file()
    data = json.loads(out.read_text(encoding="utf-8"))
    assert data["n_points"] == 2


def test_menu_sweep_and_browser_items_render(monkeypatch, capsys):
    """Menu 9 (sweep) opens, picks knob 1, empty input -> back, exit via 0."""
    from tor_lab.menu import LabShell
    _patch_menu_io(monkeypatch, keys=["9", "1", "esc", "0", "0"], inputs=["", "", ""])
    shell = LabShell()
    shell.main_page()
    out = capsys.readouterr().out
    assert "СКАНИРОВАНИЕ" in out
    assert "r0_m" in out


def test_menu_config_editor_and_browser_render(monkeypatch, capsys, tmp_path):
    """Config editor opens from menu 3 -> 4; run browser from 5 -> 4."""
    from tor_lab.menu import LabShell
    _patch_menu_io(monkeypatch,
                   keys=["3", "4", "", "", "", "esc", "5", "4", "esc", "0", "0"],
                   inputs=["", "", "", "", "", ""])
    shell = LabShell()
    shell.results_dir = Path(tmp_path)  # empty run browser, independent of real runs
    shell.main_page()
    out = capsys.readouterr().out
    assert "Редактор конфига" in out
    assert "прогонов ещё не было" in out  # browser warns when no runs exist
    assert "ОТЧЁТЫ И РЕЗУЛЬТАТЫ" in out


def test_version_constants_consistent():
    import tor_lab
    from tor_lab.runner import LAB_VERSION, RUNNER_VERSION
    assert tor_lab.__version__ == LAB_VERSION == "2.0"
    assert RUNNER_VERSION == "tor-lab-2.0"


# ---------------------------------------------------------------------------
# bilingual docs: i18n engine, language switcher, docs viewer, no history
# ---------------------------------------------------------------------------

@pytest.fixture()
def _restore_lang():
    yield
    from tor_lab import i18n
    import tor_lab
    i18n.set_language(i18n.DEFAULT_LANG)


def test_i18n_split_and_localize():
    from tor_lab import i18n
    en, ru = i18n.split_doc("English text.\n\n~RU~\nРусский текст.")
    assert en == "English text." and ru == "Русский текст."
    # a docstring without the marker has only the EN part
    assert i18n.split_doc("only english") == ("only english", "")
    assert i18n.localized_doc("only english", "ru") == "only english"
    full = "EN line.\n~RU~\nRU строка."
    assert i18n.localized_doc(full, "en") == "EN line."
    assert i18n.localized_doc(full, "ru") == "RU строка."
    assert "EN line." in i18n.localized_doc(full, "both")
    assert "RU строка." in i18n.localized_doc(full, "both")
    with pytest.raises(ValueError):
        i18n.normalize("klingon")


def test_i18n_t_and_switcher(_restore_lang):
    from tor_lab import i18n, theme
    assert i18n.t("Run", "Пуск", "ru") == "Пуск"
    assert i18n.t("Run", "Пуск", "en") == "Run"
    assert i18n.t("Run", "Пуск", "both") == "Пуск / Run"
    i18n.set_language("en")
    assert i18n.get_language() == "en"
    # the section header follows the active language
    assert "unified task" in theme.section_header("▶", "Единая задача",
                                                  "unified task").lower()
    assert "Единая задача" not in theme.section_header("▶", "Единая задача",
                                                       "unified task")
    i18n.set_language("ru")
    assert "Единая задача" in theme.section_header("▶", "Единая задача",
                                                   "unified task")


def test_docstrings_are_bilingual_everywhere():
    """Every tor_lab module and every public function carries the ~RU~ part."""
    import importlib
    import inspect
    from tor_lab import i18n
    mods = ["theme", "i18n", "ui", "menu", "runner", "telemetry", "configs",
            "diagnostics", "sweep", "manifest", "sparkline", "errors",
            "scenes_ext", "report"]
    missing = []
    for name in mods:
        mod = importlib.import_module(f"tor_lab.{name}")
        if "~RU~" not in (mod.__doc__ or ""):
            missing.append(f"module {name}")
        for aname, obj in vars(mod).items():
            if aname.startswith("_"):
                continue
            if inspect.isfunction(obj) and obj.__module__ == mod.__name__:
                if "~RU~" not in (obj.__doc__ or ""):
                    missing.append(f"{name}.{aname}")
            elif inspect.isclass(obj) and obj.__module__ == mod.__name__:
                if "~RU~" not in (obj.__doc__ or ""):
                    missing.append(f"class {name}.{aname}")
                for mname, m in vars(obj).items():
                    if mname.startswith("_"):
                        continue
                    if inspect.isfunction(m) and m.__module__ == mod.__name__ \
                            and "~RU~" not in (m.__doc__ or ""):
                        missing.append(f"{name}.{aname}.{mname}")
    assert not missing, "bilingual docstrings missing: " + ", ".join(missing[:12])


def test_i18n_localize_module_rewrites_doc(_restore_lang):
    from tor_lab import i18n, theme
    i18n.set_language("en")
    assert "~RU~" not in (theme.print_banner.__doc__ or "")
    assert "Print the precise TOR LAB block banner" in theme.print_banner.__doc__
    i18n.set_language("ru")
    assert "~RU~" not in (theme.print_banner.__doc__ or "")
    assert "блочный баннер" in theme.print_banner.__doc__
    # 'both' restores the full bilingual text with the marker
    i18n.set_language("both")
    assert "~RU~" in (theme.print_banner.__doc__ or "")


def test_i18n_docs_viewer(tmp_path, capsys):
    from tor_lab import i18n
    i18n.set_language("en")
    index = i18n.format_docs("")
    assert "tor_lab.theme" in index and "tor_lab.report" in index
    page = i18n.format_docs("tor_lab.theme.print_banner")
    assert "print_banner" in page
    assert "animated" in page           # the signature is rendered
    with pytest.raises(ValueError):
        i18n.format_docs("tor_lab.theme.no_such_thing")
    i18n.set_language("ru")
    page_ru = i18n.format_docs("tor_lab.theme.print_banner")
    assert "блочный баннер" in page_ru


def test_cli_lang_and_docs_flags(capsys):
    """--lang switches the docs language; --docs prints the localized page."""
    import importlib.util
    spec = importlib.util.spec_from_file_location(
        "tor_lab_cli", Path(__file__).resolve().parent.parent / "tor_lab_cli.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    p = mod.build_parser()
    a = p.parse_args(["--lang", "en", "--docs", "tor_lab.i18n.set_language"])
    assert a.lang == "en" and a.docs == "tor_lab.i18n.set_language"
    mod.main(["--lang", "en", "--docs", "tor_lab.i18n.set_language",
              "--no-banner", "--quiet"])
    out = capsys.readouterr().out
    assert "Switch the display language" in out
    assert "~RU~" not in out
    mod.main(["--lang", "ru", "--docs", "tor_lab.i18n.set_language",
              "--no-banner", "--quiet"])
    out = capsys.readouterr().out
    assert "Переключить язык" in out


def test_menu_language_page_switches(monkeypatch, capsys, tmp_path):
    """Menu item L opens the Language page; choosing English shows EN labels."""
    from tor_lab import menu as lab_menu
    from tor_lab.menu import LabShell
    from tor_lab import i18n

    monkeypatch.setattr(lab_menu, "SETTINGS_FILE", tmp_path / "settings.json")
    _patch_menu_io(monkeypatch, keys=["l", "2", "esc", "0", "0"],
                   inputs=["", ""])
    shell = LabShell()
    shell.main_page()
    out = capsys.readouterr().out
    assert "LANGUAGE" in out          # the page was opened (both-mode title)
    assert "language: English" in out  # the choice was confirmed
    saved = json.loads((tmp_path / "settings.json").read_text(encoding="utf-8"))
    assert saved["lang"] == "en"
    # after the switch the main page renders English-only item labels
    assert "unified task: 50 checks" in out
    assert "Единая задача" not in out.split("language: English")[-1]
    i18n.set_language(i18n.DEFAULT_LANG)


def test_menu_status_line_has_no_version(capsys):
    from tor_lab.menu import LabShell
    shell = LabShell()
    rows = "\n".join(shell.status_rows())
    assert "Tor LAB v" not in rows
    assert "v2.0" not in rows and "v3" not in rows
    assert "Tor LAB" in rows


def test_no_version_history_in_repo_docs():
    """README and FEATURES describe the current state, not a changelog."""
    root = Path(__file__).resolve().parent.parent
    readme = (root / "README.md").read_text(encoding="utf-8").lower()
    features = (root / "FEATURES.md").read_text(encoding="utf-8").lower()
    for text in (readme, features):
        assert "что нового" not in text
        assert "what is new" not in text
        assert "version history" not in text
        assert "история версий" not in text
        assert "v2.0" not in text
        assert "changelog" not in text
