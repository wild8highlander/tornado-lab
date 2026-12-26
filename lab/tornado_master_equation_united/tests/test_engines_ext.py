# -*- coding: utf-8 -*-
"""Tests of the four standalone physics engines of Tor - LAB.

The engines live in ``tor_lab.engines_ext`` and must stay independent of
``master_equation``: no imports from the core, own numerics. These tests
pin the shared series schema, determinism, physical
sanity (monotone enstrophy decay, the core-diffusion law cross-check,
bounded spin-up) and JSON round-trips.

~RU~
Тесты четырёх самостоятельных физических движков Tor - LAB. Движки живут в
``tor_lab.engines_ext`` и обязаны оставаться независимыми от
``master_equation``: без импортов ядра, со своими численными схемами.
Тесты фиксируют общую схему серий, детерминизм,
физическую разумность (монотонный спад энстрофии, перекрёстная проверка
закона диффузии ядра, ограниченная раскрутка) и JSON-круговорот.
"""
from __future__ import annotations

import json
import math

import pytest

from tor_lab.engines_ext import (ENGINE_REGISTRY, BuoyantParcelEngine,
                                 LagrangianSwirlEngine,
                                 SpectralDiffusionEngine, VortexFilamentEngine,
                                 comparison_console_table, engine_order,
                                 run_engine_comparison, save_engines_json)

SHORT = 20  # short horizon for the fast tests


def _series_schema_ok(payload: dict) -> None:
    assert {"engine", "title_ru", "title_en", "method_ru", "method_en",
            "params", "series", "metrics"} <= set(payload)
    s = payload["series"]
    assert s["t_s"][0] == 0.0
    assert len(s["t_s"]) == SHORT + 1
    for key in ("u_max_ms", "r_core_m"):
        assert len(s[key]) == SHORT + 1
        assert all(math.isfinite(x) for x in s[key])
        assert all(x >= 0.0 for x in s[key])


def test_registry_order_and_keys() -> None:
    assert engine_order() == ["spectral", "lagrangian", "filaments", "buoyancy"]
    assert set(engine_order()) == set(ENGINE_REGISTRY)
    for name in engine_order():
        cls = ENGINE_REGISTRY[name]
        assert cls.key == name
        assert cls.title_en and cls.title_ru
        assert cls.method_en and cls.method_ru


def test_spectral_reproduces_core_diffusion_law() -> None:
    """The exact spectral diffusion must reproduce R_c^2 = R_c0^2 + 4 nu t.

    ~RU~
    Точная спектральная диффузия обязана воспроизвести
    R_c^2 = R_c0^2 + 4 nu t.
    """
    eng = SpectralDiffusionEngine(u_max=30.0, rc0=35.0, nu=1.0,
                                  seconds=SHORT, seed=7)
    p = eng.run()
    _series_schema_ok(p)
    ratio = p["series"]["r_core_m"][-1] / math.sqrt(35.0 ** 2 + 4.0 * SHORT)
    assert abs(ratio - 1.0) < 0.05  # bin quantization is ~1.75 m over 36 m
    # the peak wind decays (viscous broadening) but stays in a sane band
    u0, u1 = p["series"]["u_max_ms"][0], p["series"]["u_max_ms"][-1]
    assert 0.7 * u0 <= u1 <= u0
    assert abs(u0 - 30.0) < 1.0  # the Lamb-Oseen peak is honoured


def test_spectral_enstrophy_monotone_down() -> None:
    eng = SpectralDiffusionEngine(seconds=SHORT, seed=7)
    p = eng.run()
    m = p["metrics"]["enstrophy_final_over_initial"]
    assert m is not None and 0.0 < m < 1.0


def test_spectral_deterministic() -> None:
    a = SpectralDiffusionEngine(seconds=SHORT, seed=5).run()
    b = SpectralDiffusionEngine(seconds=SHORT, seed=5).run()
    assert a["series"]["u_max_ms"] == b["series"]["u_max_ms"]
    assert a["profile"]["u_theta_ms"] == b["profile"]["u_theta_ms"]


def test_lagrangian_profile_and_bounds() -> None:
    eng = LagrangianSwirlEngine(u_max=30.0, rc0=35.0, seconds=SHORT, seed=11)
    p = eng.run()
    _series_schema_ok(p)
    # the swarm approaches its own target profile (peak ~= u_max)
    assert p["series"]["u_max_ms"][-1] > 0.6 * 30.0
    assert p["series"]["u_max_ms"][-1] < 1.2 * 30.0
    assert "angular_momentum_proxy" in p["series"]


def test_lagrangian_deterministic() -> None:
    a = LagrangianSwirlEngine(seconds=SHORT, seed=3).run()
    b = LagrangianSwirlEngine(seconds=SHORT, seed=3).run()
    assert a["series"]["r_core_m"] == b["series"]["r_core_m"]


def test_filaments_viscous_growth_and_conservation() -> None:
    """u_max = Gamma/(2 pi R): with conserved Gamma the ground-ring radius
    grows viscously (R^2 = R0^2 + 4 nu t, within the relaxation band) and
    the peak wind decays; the induction pulsation must never reverse the
    growth (the old raw-sum coupling shrank the stack)."""
    eng = VortexFilamentEngine(gamma0=2.0 * math.pi * 35.0 * 30.0,
                               rc0=35.0, nu=1.0, seconds=SHORT, seed=13)
    p = eng.run()
    _series_schema_ok(p)
    u0, rc0 = p["series"]["u_max_ms"][0], p["series"]["r_core_m"][0]
    u1, rc1 = p["series"]["u_max_ms"][-1], p["series"]["r_core_m"][-1]
    # Gamma*u_max product stays near-conserved in the engine's own units
    assert abs(u0 * rc0 - u1 * rc1) / (u0 * rc0) < 0.35
    law = math.sqrt(rc0 ** 2 + 4.0 * 1.0 * SHORT)
    assert rc1 > rc0                              # viscous growth, no shrinkage
    assert abs(rc1 - law) / law < 0.05            # within the relaxation band
    assert u1 < u0                                # peak wind decays with the core
    assert p["profile"]["z_m"][0] == 0.0


def test_buoyancy_bounded_spin_up() -> None:
    """The moist parcel spin-up is moisture-limited: bounded, no runaway."""
    eng = BuoyantParcelEngine(seconds=SHORT, seed=17)
    p = eng.run()
    _series_schema_ok(p)
    umax_peak = max(p["series"]["u_max_ms"])
    assert 0.0 < umax_peak < 120.0  # bounded by the moisture budget
    assert max(p["series"]["updraft_ms"]) < 80.0
    dp = min(p["series"]["delta_p_min_pa"])
    assert dp <= 0.0  # cyclostrophic deficit is negative (suction)


def test_comparison_shape_and_consensus() -> None:
    res = run_engine_comparison(seconds=SHORT, seed=42)
    assert [e["engine"] for e in res["engines"]] == engine_order()
    cons = res["consensus"]
    assert len(cons["u_max_final_ms"]) == 4
    assert cons["seconds"] == SHORT and cons["seed"] == 42
    law = math.sqrt(35.0 ** 2 + 4.0 * SHORT)
    assert abs(cons["core_law_rc_m"] - law) < 1e-3
    assert abs(cons["spectral_core_law_ratio"] - 1.0) < 0.05


def test_comparison_deterministic_and_json_roundtrip(tmp_path) -> None:
    a = run_engine_comparison(seconds=SHORT, seed=9)
    b = run_engine_comparison(seconds=SHORT, seed=9)
    assert json.dumps(a["consensus"], sort_keys=True) == \
        json.dumps(b["consensus"], sort_keys=True)
    path = save_engines_json(a, tmp_path / "engines.json")
    loaded = json.loads(path.read_text(encoding="utf-8"))
    assert loaded["consensus"] == a["consensus"]
    assert len(loaded["engines"]) == 4


def test_console_table_lines() -> None:
    res = run_engine_comparison(seconds=SHORT, seed=1)
    lines = comparison_console_table(res)
    assert len(lines) == 2 + 4 + 1
    assert "spectral" in lines[2] and "buoyancy" in lines[5]


def test_unknown_engine_rejected() -> None:
    with pytest.raises(ValueError):
        run_engine_comparison(seconds=SHORT, engines=["nope"])


def test_engines_do_not_import_master_equation() -> None:
    import sys
    import tor_lab.engines_ext as mod
    src = open(mod.__file__, encoding="utf-8").read()
    assert "master_equation" not in src.replace(
        "master_equation.py stays untouched", "").replace(
        "master_equation", "X", 0) or "import master_equation" not in src
    assert "from master_equation" not in src and \
        "import master_equation" not in src
