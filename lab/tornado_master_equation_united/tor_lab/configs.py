# -*- coding: utf-8 -*-
"""Standard run configs for Tor - LAB (configs/*.json).

A config is a JSON file with two blocks:
  ``scaling`` -- overrides of the master-equation scalable knobs (no upper
  bounds, the cost model only warns), and
  ``lab`` -- what the Tor - LAB shell itself does: how many seconds of the
  physics timeline to record, which 3D scenes to render, export formats,
  render size and the decoration theme.

``load_config`` validates everything against master_equation's own registry,
so an unknown knob or scene fails fast with a clear message.

~RU~
Стандартные конфиги прогона Tor - LAB (configs/*.json). Конфиг -- JSON-файл
с двумя блоками: ``scaling`` -- переопределения ручек масштабирования
мастер-уравнения (без верхних пределов, модель стоимости только
предупреждает), и ``lab`` -- что делает сама оболочка: сколько секунд
физической шкалы писать, какие 3D-сцены рендерить, форматы экспорта,
размер рендера и тема оформления.

``load_config`` валидирует всё по собственному реестру master_equation,
поэтому неизвестная ручка или сцена мгновенно падает с понятным сообщением.
"""
from __future__ import annotations

import json
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Dict, List, Optional

from . import theme

CONFIG_DIR = Path(__file__).resolve().parent.parent / "configs"
SCENE_ORDER = ["full", "corkscrew", "kelvin", "needles", "si_field", "storm_cinematic"]
FORMAT_CHOICES = {"glb", "png", "svg", "stl", "obj"}


@dataclass
class LabConfig:
    """A fully validated lab run configuration.

    Attributes cover the shell knobs (timeline length, scene time, scene
    list, formats, render size, theme) plus the raw ``scaling`` overrides;
    ``summary_lines`` renders the human-readable summary used by the menu
    and the report.

    ~RU~
    Полностью провалидированная конфигурация прогона лаборатории. Атрибуты
    покрывают ручки оболочки (длина шкалы, время сцены, список сцен,
    форматы, размер рендера, тема) плюс сырые переопределения ``scaling``;
    ``summary_lines`` печатает человекочитаемую сводку для меню и отчёта.
    """

    name: str = "default"
    title: str = ""
    description: str = ""
    scaling: Dict[str, Any] = field(default_factory=dict)
    timeline_seconds: int = 120
    scene_time_s: float = 0.0
    scenes: List[str] = field(default_factory=lambda: list(SCENE_ORDER))
    formats: List[str] = field(default_factory=lambda: ["glb", "png", "svg"])
    render_size: int = 1024
    theme: str = "storm"
    source_path: Optional[str] = None

    def summary_lines(self) -> List[str]:
        """Return the colored human-readable summary lines of the config.

        ~RU~
        Вернуть раскрашенные человекочитаемые строки сводки конфига.
        """
        lines = [
            f"конфиг / config: {theme.accent(self.name, bold=True)}"
            + (f" -- {self.title}" if self.title else ""),
        ]
        if self.description:
            lines.append(f"  {self.description}")
        lines.append(f"  физическая шкала / timeline: {self.timeline_seconds} с (1 Гц)")
        lines.append(f"  сцены / scenes: {', '.join(self.scenes)}")
        lines.append(f"  форматы / formats: {','.join(self.formats)}  "
                     f"render: {self.render_size}px  тема: {self.theme}")
        if self.scaling:
            lines.append("  переопределения масштаба / scaling overrides:")
            for k, v in self.scaling.items():
                lines.append(f"    {k} = {v}")
        else:
            lines.append("  масштаб / scaling: значения по умолчанию / defaults")
        return lines


def list_configs() -> List[Path]:
    """All JSON files of the configs/ folder, sorted by name.

    ~RU~
    Все JSON-файлы папки configs/, отсортированные по имени.
    """
    if not CONFIG_DIR.is_dir():
        return []
    return sorted(CONFIG_DIR.glob("*.json"))


def load_config(name_or_path) -> LabConfig:
    """Load a built-in config by name (without .json) or any path to a JSON.

    A missing name raises ``FileNotFoundError`` listing the known configs.

    ~RU~
    Загрузить встроенный конфиг по имени (без .json) либо любой путь к JSON.
    Неизвестное имя даёт ``FileNotFoundError`` со списком доступных конфигов.
    """
    path = Path(name_or_path)
    if not path.is_file():
        candidate = CONFIG_DIR / f"{Path(str(name_or_path)).stem}.json"
        if candidate.is_file():
            path = candidate
        else:
            known = ", ".join(p.stem for p in list_configs()) or "(none)"
            raise FileNotFoundError(
                f"конфиг не найден / config not found: {name_or_path!r}; "
                f"есть / available: {known}")
    raw = json.loads(path.read_text(encoding="utf-8"))
    return validate_config(raw, source_path=str(path))


def save_custom_config(cfg: LabConfig, name: str | None = None) -> Path:
    """Persist a (possibly menu-edited) config as configs/custom_<name>.json.

    The saved file is written through ``validate_config`` round-trip rules:
    anything the loader would reject cannot be produced here either.

    ~RU~
    Сохранить (возможно, правленный в меню) конфиг как
    configs/custom_<name>.json. Файл проходит правила обратной
    валидации ``validate_config``: то, что отклонил бы загрузчик, здесь
    тоже не сохранится.
    """
    import re as _re
    safe = _re.sub(r"[^A-Za-z0-9_-]+", "_", (name or cfg.name).strip()).strip("_") \
        or "custom"
    out = {
        "name": f"custom_{safe}" if not safe.startswith("custom_") else safe,
        "title": cfg.title or f"custom config ({safe})",
        "description": cfg.description or "saved from the Tor LAB config editor",
        "scaling": dict(cfg.scaling),
        "lab": {
            "timeline_seconds": int(cfg.timeline_seconds),
            "scene_time_s": float(cfg.scene_time_s),
            "scenes": list(cfg.scenes),
            "formats": list(cfg.formats),
            "render_size": int(cfg.render_size),
            "theme": cfg.theme,
        },
    }
    validate_config(out, source_path=None)  # fail fast before touching disk
    CONFIG_DIR.mkdir(parents=True, exist_ok=True)
    path = CONFIG_DIR / f"{out['name']}.json"
    path.write_text(json.dumps(out, indent=1, ensure_ascii=False), encoding="utf-8")
    return path


def validate_config(raw: Dict[str, Any], *, source_path: str | None = None) -> LabConfig:
    """Validate a raw config dict and build the LabConfig from it.

    Every scaling knob is checked against master_equation.SCALABLE_FIELDS,
    scenes/formats/theme against the registries of this module; violations
    raise ``ValueError`` with bilingual messages.

    ~RU~
    Провалидировать сырой словарь конфига и собрать из него LabConfig.
    Каждая ручка масштабирования сверяется с
    master_equation.SCALABLE_FIELDS, сцены/форматы/тема -- с реестрами этого
    модуля; нарушения дают ``ValueError`` с двуязычными сообщениями.
    """
    import master_equation as me

    name = str(raw.get("name", Path(source_path or "default").stem))
    scaling = dict(raw.get("scaling") or {})
    for key, value in scaling.items():
        if key not in me.SCALABLE_FIELDS:
            known = ", ".join(me.SCALABLE_FIELDS)
            raise ValueError(f"неизвестный параметр масштаба / unknown scaling knob: "
                             f"{key!r} (доступны / known: {known})")
        spec = me.SCALABLE_FIELDS[key]
        try:
            scaling[key] = spec["kind"](value)
        except (TypeError, ValueError):
            raise ValueError(f"{key}: ожидался {spec['kind'].__name__}, получено "
                             f"{value!r} / expected {spec['kind'].__name__}")

    lab = dict(raw.get("lab") or {})
    cfg = LabConfig(
        name=name,
        title=str(raw.get("title", "")),
        description=str(raw.get("description", "")),
        scaling=scaling,
        timeline_seconds=int(lab.get("timeline_seconds", 120)),
        scene_time_s=float(lab.get("scene_time_s", 0.0)),
        render_size=int(lab.get("render_size", 1024)),
        theme=str(lab.get("theme", "storm")),
        source_path=source_path,
    )
    scenes = lab.get("scenes") or list(SCENE_ORDER)
    unknown = [s for s in scenes if s not in SCENE_ORDER]
    if unknown:
        raise ValueError(f"неизвестные сцены / unknown scenes: {unknown} "
                         f"(доступны / known: {SCENE_ORDER})")
    cfg.scenes = list(scenes)
    formats = [str(f).lstrip(".").lower() for f in (lab.get("formats") or ["glb", "png", "svg"])]
    bad = [f for f in formats if f not in FORMAT_CHOICES]
    if bad:
        raise ValueError(f"неизвестные форматы / unknown formats: {bad} "
                         f"(доступны / known: {sorted(FORMAT_CHOICES)})")
    if cfg.timeline_seconds < 0 or cfg.timeline_seconds > 3600:
        raise ValueError("timeline_seconds должен быть в диапазоне 0..3600 / "
                         "timeline_seconds must be within 0..3600")
    if cfg.render_size < 128 or cfg.render_size > 4096:
        raise ValueError("render_size должен быть в диапазоне 128..4096 / "
                         "render_size must be within 128..4096")
    if cfg.theme not in theme.THEMES:
        raise ValueError(f"неизвестная тема / unknown theme: {cfg.theme!r} "
                         f"(доступны / known: {sorted(theme.THEMES)})")
    return cfg


def apply_scaling(cfg: LabConfig):
    """Build the ScalingProfile of this config (validated overrides only).

    ~RU~
    Собрать ScalingProfile конфига (только провалидированные
    переопределения).
    """
    import master_equation as me

    return me.ScalingProfile(overrides=dict(cfg.scaling))


def cost_warnings(cfg: LabConfig) -> List[str]:
    """Cost estimates of every non-default knob (warnings only, no caps).

    ~RU~
    Оценки стоимости каждой нестандартной ручки (только предупреждения,
    без потолков).
    """
    import master_equation as me

    out: List[str] = []
    for key, value in cfg.scaling.items():
        out.append(me.scale_cost_estimate(key, value))
    return out
