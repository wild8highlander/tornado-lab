# -*- coding: utf-8 -*-
"""The self-contained HTML report of Tor - LAB.

``build_report_html`` composes ONE file (``index.html``) that works offline
from a double click: three.js r128, GLTFLoader, OrbitControls and pako-inflate
are embedded verbatim, every .glb scene is embedded as base64 and parsed in
the browser, the per-second physics timeline becomes interactive canvas
charts with a cinematic playback engine, the 50 checks / benchmark /
telemetry / full log / provenance manifest / data dictionary are rendered by
the embedded app code. No CDN, no network requests, no external fonts.

The JSON payload is gzip-compressed (zlib, level 9) and base64-packed;
the page inflates it with the embedded pako. If the pako asset is missing
the builder falls back to a plain JSON payload automatically.

~RU~
Автономный HTML-отчёт Tor - LAB. ``build_report_html`` собирает ОДИН файл
(``index.html``), работающий офлайн по двойному клику: three.js r128,
GLTFLoader, OrbitControls и pako-inflate встроены дословно, каждая сцена
.glb вложена как base64 и разбирается в браузере, покадровая физическая
шкала превращается в интерактивные canvas-графики с кинематографичным
проигрывателем, а 50 проверок / бенчмарк / телеметрия / полный лог /
манифест провенанса / словарь данных рисуются встроенным кодом приложения.
Никакого CDN, сетевых запросов и внешних шрифтов.

JSON-полезная нагрузка сжимается gzip-ом (zlib, уровень 9) и пакуется в
base64; страница распаковывает её встроенным pako. Если ассет pako
отсутствует, сборщик автоматически откатывается на чистый JSON.
"""
from __future__ import annotations

import base64
import html as _html
import json
import math
import zlib
from pathlib import Path
from typing import Any, Dict, List, Optional

from . import theme as lab_theme

_ASSETS_DIR = Path(__file__).resolve().parent / "assets"
CDN_FALLBACKS = {
    "three": "https://cdnjs.cloudflare.com/ajax/libs/three.js/r128/three.min.js",
    "gltf": "https://cdn.jsdelivr.net/npm/three@0.128.0/examples/js/loaders/GLTFLoader.js",
    "orbit": "https://cdn.jsdelivr.net/npm/three@0.128.0/examples/js/controls/OrbitControls.js",
}


def _read_asset(name: str) -> Optional[str]:
    """Read an embedded JS asset from tor_lab/assets (None when missing).

    ~RU~
    Прочитать встроенный JS-ассет из tor_lab/assets (None, если нет).
    """
    path = _ASSETS_DIR / name
    if path.is_file():
        try:
            return path.read_text(encoding="utf-8")
        except Exception:
            return None
    return None


def _load_js_assets() -> Dict[str, str]:
    """Embedded three.js stack + pako inflate, or CDN <script src> fallbacks.

    ~RU~
    Встроенный стек three.js + pako inflate либо CDN-резервы через
    <script src>.
    """
    out: Dict[str, str] = {}
    for key, fname in (("three", "three.min.js"), ("gltf", "GLTFLoader.js"),
                       ("orbit", "OrbitControls.js"),
                       ("pako", "pako_inflate.min.js")):
        src = _read_asset(fname)
        if src is not None and "</script" not in src:
            out[key] = "<script>\n" + src + "\n</script>"
        elif src is not None:
            # last-resort safety: escape the closing sequence inside strings
            out[key] = "<script>\n" + src.replace("</script", "<\\/script") + "\n</script>"
        elif key == "pako":
            out[key] = ""  # compression disabled -> plain payload fallback
        else:
            out[key] = f'<script src="{CDN_FALLBACKS[key]}"></script>'
    return out


def _b64(path: Path) -> Optional[str]:
    """Base64 of a binary file (None when the file is missing).

    ~RU~
    Base64 бинарного файла (None, если файла нет).
    """
    try:
        return base64.b64encode(Path(path).read_bytes()).decode("ascii")
    except OSError:
        return None


def _data_uri(path: Path, mime: str) -> Optional[str]:
    """A ``data:`` URI of an image file (None when missing).

    ~RU~
    ``data:``-URI изображения (None, если файла нет).
    """
    raw = _b64(path)
    return f"data:{mime};base64,{raw}" if raw else None


# ---------------------------------------------------------------------------
# 1. Data assembly
# ---------------------------------------------------------------------------

SCENE_TITLES = {
    "full": ("Полная сцена", "Full tornado"),
    "corkscrew": ("Разрез винта", "Corkscrew cutaway"),
    "kelvin": ("Кельвиновская волна", "Kelvin bending wave"),
    "needles": ("Пи-антенна", "Pi-antenna tiers"),
    "si_field": ("SI-поле", "SI solver field"),
    "storm_cinematic": ("Storm Cinematic", "Storm cinematic"),
}


def gather_report_data(*, run_label: str, run_dir: Path, config, started: float,
                       finished: float, unified: Dict[str, Any],
                       timeline_rows: List[Dict[str, Any]],
                       timeline_meta: Dict[str, Any],
                       telemetry_dict: Dict[str, Any],
                       scene_metas: List[Dict[str, Any]],
                       log_text: str, files: List[Dict[str, Any]],
                       engine_version: str,
                       seed: Optional[int] = None,
                       lab_version: str = "",
                       manifest: Optional[Dict[str, Any]] = None,
                       data_dictionary: Optional[List[Dict[str, str]]] = None,
                       sweep: Optional[Dict[str, Any]] = None,
                       engines: Optional[Dict[str, Any]] = None) -> Dict[str, Any]:
    """Assemble the JSON payload of the report (everything except base64).

    Collects the run meta, the config, all unified checks, the 1 Hz
    timeline, the telemetry, every scene (with its base64 GLB, PNG data URI,
    SVG blueprint and .sculta script), the full log, the file manifest with
    digests, the data dictionary, the optional sweep and the optional
    4-engine cross-check payload. This dict is what ``build_report_html``
    compresses into the page.

    ~RU~
    Собрать JSON-полезную нагрузку отчёта (всё, кроме base64). Включает мету
    прогона, конфиг, все проверки единой задачи, шкалу 1 Гц, телеметрию,
    каждую сцену (с base64 GLB, PNG data-URI, SVG-чертежом и .sculta-
    скриптом), полный лог, манифест файлов с дайджестами, словарь данных,
    опциональный скан и опциональный сравнение 4 движков. Именно этот
    словарь ``build_report_html`` сжимает в страницу.
    """
    import master_equation as me

    scenes: List[Dict[str, Any]] = []
    scenes_dir = Path(run_dir) / "scenes"
    for meta in scene_metas:
        name = meta.get("scene", "unknown")
        title_ru, title_en = SCENE_TITLES.get(name, (name, name))
        scenes.append({
            "name": name, "title_ru": title_ru, "title_en": title_en,
            "meta": _jsonable(meta),
            "glb_b64": _b64(scenes_dir / f"scene_{name}.glb"),
            "png_uri": _data_uri(scenes_dir / f"scene_{name}.png", "image/png"),
            "svg_text": _safe_read(scenes_dir / f"scene_{name}.svg"),
            "script_text": _safe_read(scenes_dir / f"scene_{name}.sculta"),
        })

    data: Dict[str, Any] = {
        "lab": "Tor - \U0001f9ea LAB \U0001f9eb",
        "run": {
            "label": run_label,
            "dir": str(run_dir),
            "started": time_str(started),
            "finished": time_str(finished),
            "duration_s": round(max(finished - started, 0.0), 2),
            "engine": engine_version,
            "seed": int(seed) if seed is not None else None,
            "lab_version": lab_version or "2.0",
        },
        "config": {
            "name": config.name, "title": config.title,
            "description": config.description,
            "timeline_seconds": config.timeline_seconds,
            "scene_time_s": config.scene_time_s,
            "scenes": config.scenes, "formats": config.formats,
            "render_size": config.render_size, "theme": config.theme,
            "scaling": dict(config.scaling),
            "cost_warnings": [me.scale_cost_estimate(k, v)
                              for k, v in config.scaling.items()],
        },
        "unified": unified,
        "timeline": {"meta": _jsonable(timeline_meta), "rows": timeline_rows},
        "telemetry": telemetry_dict,
        "scenes": scenes,
        "log_text": log_text,
        "files": files,
        "manifest": _jsonable(manifest) if manifest else None,
        "data_dictionary": data_dictionary or [],
        "sweep": _jsonable(sweep) if sweep else None,
        "engines": _jsonable(engines) if engines else None,
        "equations": {
            "dimensionless": me.MASTER_EQUATION_DIMENSIONLESS,
            "si": me.MASTER_EQUATION_SI,
            "corkscrew": me.MASTER_EQUATION_CORKSCREW,
        },
        "control_vector": me.ControlVector().as_dict(),
        "engine_theme": lab_theme.get_theme()["html"],
    }
    return data


def _safe_read(path: Path) -> Optional[str]:
    """Read a small text file of a run (SVG/script); None when missing.

    ~RU~
    Прочитать небольшой текстовый файл прогона (SVG/скрипт); None, если
    файла нет.
    """
    try:
        if Path(path).is_file():
            return Path(path).read_text(encoding="utf-8")
    except OSError:
        pass
    return None


def _jsonable(obj: Any) -> Any:
    """Recursively make a value JSON-safe (NaN/Inf become strings).

    ~RU~
    Рекурсивно сделать значение JSON-безопасным (NaN/Inf становятся
    строками).
    """
    if isinstance(obj, dict):
        return {str(k): _jsonable(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_jsonable(v) for v in obj]
    if isinstance(obj, float):
        if math.isnan(obj) or math.isinf(obj):
            return str(obj)
        return obj
    if isinstance(obj, (int, str, bool)) or obj is None:
        return obj
    return str(obj)


def time_str(ts: float) -> str:
    """Format a unix timestamp as a local ``YYYY-MM-DD HH:MM:SS`` string.

    ~RU~
    Отформатировать unix-метку времени как локальную строку
    ``YYYY-MM-DD HH:MM:SS``.
    """
    import time as _t
    return _t.strftime("%Y-%m-%d %H:%M:%S", _t.localtime(ts))


# ---------------------------------------------------------------------------
# 2. Palette
# ---------------------------------------------------------------------------

def _css_vars(theme_name: str) -> str:
    """``:root`` CSS variables block built from the theme's html palette.

    ~RU~
    Блок CSS-переменных ``:root``, собранный из html-палитры темы.
    """
    pal = lab_theme.THEMES.get(theme_name, lab_theme.THEMES["storm"])["html"]
    rows = "\n".join(f"  --c-{k}: {v};" for k, v in pal.items())
    return f":root {{\n{rows}\n}}"


# ---------------------------------------------------------------------------
# 3. CSS (plain string, no interpolation)
# ---------------------------------------------------------------------------
_CSS = r"""
* { box-sizing: border-box; margin: 0; padding: 0; }
html { scroll-behavior: smooth; }
body {
  background: var(--c-bg); color: var(--c-text);
  font-family: "Segoe UI", "Inter", "Noto Sans", system-ui, sans-serif;
  font-size: 15px; line-height: 1.55; overflow-x: hidden;
}
:focus-visible { outline: 2px solid var(--c-accent); outline-offset: 2px; border-radius: 6px; }
#skybg { position: fixed; inset: 0; z-index: 0; pointer-events: none;
  background:
    radial-gradient(1200px 700px at 85% -10%, rgba(167,108,245,.16), transparent 60%),
    radial-gradient(900px 600px at 10% 110%, rgba(88,96,232,.18), transparent 60%),
    linear-gradient(180deg, #0d1126 0%, #10152f 55%, #0a0e20 100%); }
#flash { position: fixed; inset: 0; z-index: 1; pointer-events: none; opacity: 0;
  background: radial-gradient(60% 40% at 70% 20%, rgba(190,225,255,.25), transparent 70%);
  transition: opacity .18s ease; }
a { color: var(--c-accent); text-decoration: none; }
.wrap { position: relative; z-index: 2; max-width: 1180px; margin: 0 auto; padding: 26px 20px 90px; }
.skip { position: absolute; left: -9999px; top: 0; background: var(--c-accent);
  color: #0d1126; padding: 8px 14px; border-radius: 0 0 10px 0; z-index: 100; }
.skip:focus { left: 0; }
.banner-pre { color: var(--c-accent); font-size: 11px; line-height: 1.15;
  white-space: pre; overflow-x: auto; text-shadow: 0 0 14px rgba(60,230,232,.35); }
.brandline { display: flex; flex-wrap: wrap; align-items: baseline; gap: 14px; margin-top: 6px; }
.brandname { font-size: 26px; font-weight: 800; letter-spacing: .5px;
  background: linear-gradient(90deg, var(--c-accent2), var(--c-accent));
  -webkit-background-clip: text; background-clip: text; color: transparent; }
.brandtag { color: var(--c-muted); font-size: 13px; }
.topbtns { position: absolute; right: 0; top: 2px; display: flex; gap: 8px; flex-wrap: wrap; }
.topbtns button { border: 1px solid rgba(148,158,196,.35); background: rgba(24,30,66,.55);
  color: var(--c-muted); border-radius: 10px; padding: 6px 12px; cursor: pointer;
  font-family: inherit; font-size: 12.5px; transition: all .15s; }
.topbtns button:hover { color: var(--c-text); border-color: var(--c-accent); transform: translateY(-1px); }
.chips { display: flex; flex-wrap: wrap; gap: 8px; margin: 14px 0 4px; }
.chip { border: 1px solid rgba(148,158,196,.35); border-radius: 999px;
  padding: 4px 12px; font-size: 12.5px; color: var(--c-muted);
  background: rgba(24,30,66,.55); backdrop-filter: blur(6px); }
.chip b { color: var(--c-text); font-weight: 600; }
.chip.ok { border-color: var(--c-ok); color: var(--c-ok); }
.chip.bad { border-color: var(--c-fail); color: var(--c-fail); }
nav { position: sticky; top: 0; z-index: 10; display: flex; flex-wrap: wrap; gap: 6px;
  padding: 10px 0 12px; margin-top: 8px; background: linear-gradient(180deg, rgba(13,17,38,.97), rgba(13,17,38,.85));
  border-bottom: 1px solid rgba(148,158,196,.18); backdrop-filter: blur(8px); }
nav button { border: 1px solid rgba(148,158,196,.3); background: rgba(24,30,66,.6);
  color: var(--c-muted); border-radius: 10px; padding: 7px 13px; cursor: pointer;
  font-size: 13.5px; font-family: inherit; transition: all .15s; }
nav button:hover { color: var(--c-text); border-color: var(--c-accent3); transform: translateY(-1px); }
nav button.active { color: #0d1126; background: linear-gradient(90deg, var(--c-accent), var(--c-accent2));
  border-color: transparent; font-weight: 700; }
section.card { display: none; margin-top: 22px; }
section.card.active { display: block; }
.grid { display: grid; gap: 14px; }
.g3 { grid-template-columns: repeat(auto-fit, minmax(165px, 1fr)); }
.g2 { grid-template-columns: repeat(auto-fit, minmax(320px, 1fr)); }
.stat { border: 1px solid rgba(148,158,196,.22); border-radius: 14px; padding: 14px 16px;
  background: linear-gradient(160deg, rgba(24,30,66,.75), rgba(20,26,56,.6));
  box-shadow: 0 8px 26px rgba(0,0,0,.25); }
.stat .v { font-size: 24px; font-weight: 800; margin-top: 2px; }
.stat .v.ok { color: var(--c-ok); } .stat .v.bad { color: var(--c-fail); }
.stat .v.acc { color: var(--c-accent); } .stat .v.acc2 { color: var(--c-accent2); }
.stat .v.small { font-size: 16px; font-weight: 700; }
.stat .k { font-size: 12px; color: var(--c-muted); text-transform: uppercase; letter-spacing: .6px; }
.panel { border: 1px solid rgba(148,158,196,.22); border-radius: 14px; padding: 16px 18px;
  background: rgba(24,30,66,.62); margin-top: 16px;
  box-shadow: 0 8px 26px rgba(0,0,0,.22); }
.panel h2 { font-size: 16.5px; margin-bottom: 4px; color: var(--c-text); }
.panel h2 .en { color: var(--c-muted); font-weight: 500; font-size: 13px; margin-left: 8px; }
.panel h3 { margin-top: 8px; }
.panel p.sub { color: var(--c-muted); font-size: 13px; margin-bottom: 10px; }
table { width: 100%; border-collapse: collapse; font-size: 13.5px; }
th { text-align: left; color: var(--c-muted); font-weight: 600; padding: 7px 9px;
  border-bottom: 1px solid rgba(148,158,196,.3); white-space: nowrap; }
td { padding: 6px 9px; border-bottom: 1px solid rgba(148,158,196,.12); vertical-align: top; }
tr:hover td { background: rgba(88,96,232,.08); }
td.num, th.num { text-align: right; font-variant-numeric: tabular-nums; }
.ok { color: var(--c-ok); font-weight: 700; }
.bad { color: var(--c-fail); font-weight: 700; }
.warn { color: var(--c-warn); }
.muted { color: var(--c-muted); }
.mono { font-family: "Cascadia Code", "JetBrains Mono", Consolas, monospace; }
.eqbox { background: rgba(13,17,38,.7); border: 1px solid rgba(88,96,232,.4);
  border-left: 3px solid var(--c-accent); border-radius: 10px; padding: 12px 16px;
  margin: 10px 0; font-family: Consolas, monospace; font-size: 14px; color: var(--c-accent);
  overflow-x: auto; white-space: pre-wrap; }
.eqbox.si { border-left-color: var(--c-accent2); color: var(--c-accent2); }
.eqbox.cork { border-left-color: var(--c-ok); color: var(--c-ok); }
.toolbar { display: flex; flex-wrap: wrap; gap: 8px; margin: 10px 0; align-items: center; }
.toolbar input[type=search], .toolbar select { background: rgba(13,17,38,.8); color: var(--c-text);
  border: 1px solid rgba(148,158,196,.3); border-radius: 8px; padding: 6px 10px;
  font-family: inherit; font-size: 13px; outline: none; }
.toolbar input:focus { border-color: var(--c-accent); }
.toolbar label.tog { color: var(--c-muted); font-size: 12.5px; display: flex; gap: 5px;
  align-items: center; cursor: pointer; border: 1px solid rgba(148,158,196,.25);
  padding: 5px 10px; border-radius: 8px; user-select: none; }
.toolbar label.tog.on { color: var(--c-text); border-color: var(--c-accent); }
.legend { display: flex; flex-wrap: wrap; gap: 6px; margin-top: 8px; }
.legend .lg { display: flex; gap: 6px; align-items: center; font-size: 12.5px;
  color: var(--c-muted); border: 1px solid rgba(148,158,196,.25); border-radius: 999px;
  padding: 3px 10px; cursor: pointer; user-select: none; }
.legend .lg.off { opacity: .35; text-decoration: line-through; }
.legend .sw { width: 10px; height: 10px; border-radius: 3px; }
.chartwrap { position: relative; }
canvas.chart { width: 100%; height: 300px; display: block; }
.charttools { display: flex; gap: 8px; justify-content: flex-end; margin-top: 2px; }
.charttools button { border: 1px solid rgba(148,158,196,.3); background: rgba(13,17,38,.6);
  color: var(--c-muted); border-radius: 8px; padding: 3px 10px; cursor: pointer; font-size: 12px;
  font-family: inherit; }
.charttools button:hover { color: var(--c-text); border-color: var(--c-accent); }
.playbar { display: flex; flex-wrap: wrap; gap: 10px; align-items: center; margin: 10px 0 4px;
  border: 1px solid rgba(148,158,196,.25); border-radius: 12px; padding: 9px 13px;
  background: rgba(13,17,38,.55); }
.playbar .pbtn { border: 1px solid var(--c-accent); color: var(--c-accent); background: transparent;
  border-radius: 999px; width: 38px; height: 38px; font-size: 16px; cursor: pointer;
  display: flex; align-items: center; justify-content: center; flex: 0 0 auto;
  transition: all .15s; }
.playbar .pbtn:hover { background: rgba(60,230,232,.15); box-shadow: 0 0 14px rgba(60,230,232,.4); }
.playbar input[type=range] { flex: 1 1 160px; accent-color: var(--c-accent); height: 4px; cursor: pointer; }
.playbar .ptime { color: var(--c-accent); font-variant-numeric: tabular-nums; font-weight: 700;
  min-width: 86px; text-align: center; }
.playbar select { background: rgba(13,17,38,.8); color: var(--c-text); border: 1px solid rgba(148,158,196,.3);
  border-radius: 8px; padding: 4px 8px; font-family: inherit; }
.playbar .pval { color: var(--c-muted); font-size: 12.5px; min-width: 210px; }
.playbar.compact { padding: 6px 10px; margin: 6px 0 0; }
#viewer-wrap { position: relative; border-radius: 14px; overflow: hidden;
  border: 1px solid rgba(148,158,196,.25); height: 540px;
  background: radial-gradient(900px 500px at 70% 10%, rgba(167,108,245,.15), transparent 55%),
              radial-gradient(700px 420px at 20% 90%, rgba(60,230,232,.12), transparent 60%),
              linear-gradient(180deg, #0d1126, #0a0e20); }
#viewer-wrap canvas { display: block; }
#viewer-hud { position: absolute; left: 12px; top: 12px; font-size: 12.5px;
  color: var(--c-muted); background: rgba(13,17,38,.72); border: 1px solid rgba(148,158,196,.25);
  border-radius: 10px; padding: 8px 12px; max-width: 320px; backdrop-filter: blur(6px); }
#viewer-hud b { color: var(--c-text); }
#viewer-fps { position: absolute; right: 12px; top: 12px; font-size: 12px; color: var(--c-muted);
  background: rgba(13,17,38,.72); border: 1px solid rgba(148,158,196,.25);
  border-radius: 10px; padding: 6px 10px; backdrop-filter: blur(6px); }
#viewer-fps b { color: var(--c-accent); }
.camtabs { display: flex; gap: 6px; margin-top: 8px; flex-wrap: wrap; }
.camtabs button { border: 1px solid rgba(148,158,196,.3); background: rgba(13,17,38,.6);
  color: var(--c-muted); border-radius: 8px; padding: 4px 11px; cursor: pointer;
  font-family: inherit; font-size: 12.5px; }
.camtabs button.active, .camtabs button:hover { color: var(--c-text); border-color: var(--c-accent); }
.scenetabs { display: flex; flex-wrap: wrap; gap: 6px; margin: 12px 0; }
.scenetabs button { border: 1px solid rgba(148,158,196,.3); background: rgba(24,30,66,.6);
  color: var(--c-muted); border-radius: 10px; padding: 7px 14px; cursor: pointer;
  font-family: inherit; font-size: 13px; transition: all .15s; }
.scenetabs button.active { color: #0d1126; font-weight: 700;
  background: linear-gradient(90deg, var(--c-accent2), var(--c-accent)); border-color: transparent; }
details { border: 1px solid rgba(148,158,196,.2); border-radius: 10px; margin-top: 10px;
  background: rgba(20,26,56,.5); }
details summary { cursor: pointer; padding: 9px 14px; color: var(--c-muted); font-size: 13.5px; }
details summary:hover { color: var(--c-text); }
details .inner { padding: 4px 14px 14px; }
pre.log { max-height: 420px; overflow: auto; font-size: 12px; line-height: 1.45;
  background: rgba(9,12,26,.85); border: 1px solid rgba(88,96,232,.3); border-radius: 10px;
  padding: 12px 14px; color: #b9c2e8; white-space: pre-wrap; word-break: break-word; }
pre.log .hit { background: rgba(255,196,87,.25); border-radius: 3px; }
pre.log .ln-ok { color: #7ddba8; } pre.log .ln-bad { color: #ff8b9f; }
pre.log .ln-warn { color: #ffd58a; } pre.log .ln-engine { color: #9db4ff; }
pre.script { max-height: 300px; overflow: auto; font-size: 12px;
  background: rgba(9,12,26,.85); border-radius: 10px; padding: 12px 14px; color: #9fb3d9; }
.gantt { margin-top: 8px; }
.grow { display: grid; grid-template-columns: 190px 1fr 86px; gap: 10px; align-items: center;
  padding: 4px 0; font-size: 13px; }
.grow .nm { color: var(--c-muted); overflow: hidden; text-overflow: ellipsis; white-space: nowrap; }
.gbar { height: 14px; border-radius: 7px; min-width: 3px;
  background: linear-gradient(90deg, var(--c-accent3), var(--c-accent));
  box-shadow: 0 0 12px rgba(60,230,232,.35); position: relative; }
.gtrack { background: rgba(88,96,232,.15); border-radius: 7px; height: 14px; position: relative; }
.grow .dur { text-align: right; color: var(--c-accent); font-variant-numeric: tabular-nums; }
.kv { display: grid; grid-template-columns: auto 1fr; gap: 3px 14px; font-size: 13.5px; }
.kv .k { color: var(--c-muted); }
.kv .v { color: var(--c-text); }
.deco { display: grid; gap: 8px; }
.deco .item { border-left: 3px solid var(--c-accent2); padding: 7px 12px;
  background: rgba(20,26,56,.55); border-radius: 0 8px 8px 0; font-size: 13px; }
.deco .item b { color: var(--c-accent2); }
img.render { max-width: 100%; border-radius: 10px; border: 1px solid rgba(148,158,196,.25); }
.svgwrap { border: 1px solid rgba(148,158,196,.25); border-radius: 10px; background: #fff;
  padding: 8px; overflow-x: auto; }
.svgwrap svg { max-width: 100%; height: auto; }
.lchip { border: 1px solid rgba(148,158,196,.3); background: rgba(13,17,38,.6); color: var(--c-muted);
  border-radius: 999px; padding: 4px 12px; font-size: 12.5px; cursor: pointer; user-select: none;
  font-family: inherit; }
.lchip.on { color: #0d1126; font-weight: 700; background: linear-gradient(90deg, var(--c-accent), var(--c-accent2));
  border-color: transparent; }
.sweepbar { height: 12px; border-radius: 6px; min-width: 2px;
  background: linear-gradient(90deg, var(--c-accent3), var(--c-accent2)); }
footer { margin-top: 40px; color: var(--c-muted); font-size: 12.5px; text-align: center; }
footer .brand { color: var(--c-accent); font-weight: 700; }
.hint { color: var(--c-muted); font-size: 12px; margin-top: 6px; }
/* ---- in-page theme variants ---- */
body[data-page-theme="paper"] #skybg { background: linear-gradient(180deg, #f4f6fc 0%, #eef1fa 60%, #e7ecf8 100%); }
body[data-page-theme="paper"] .panel, body[data-page-theme="paper"] .stat,
body[data-page-theme="paper"] .chip, body[data-page-theme="paper"] .playbar,
body[data-page-theme="paper"] .topbtns button, body[data-page-theme="paper"] .lchip {
  background: rgba(255,255,255,.92); border-color: rgba(58,70,201,.22);
  box-shadow: 0 6px 18px rgba(26,32,64,.08); }
body[data-page-theme="paper"] nav { background: rgba(244,246,252,.97);
  border-bottom-color: rgba(58,70,201,.2); }
body[data-page-theme="paper"] nav button { background: rgba(255,255,255,.85); }
body[data-page-theme="paper"] .eqbox, body[data-page-theme="paper"] .toolbar input,
body[data-page-theme="paper"] .toolbar select, body[data-page-theme="paper"] .playbar select {
  background: rgba(58,70,201,.06); color: var(--c-text); }
body[data-page-theme="paper"] pre.log, body[data-page-theme="paper"] pre.script {
  background: #f2f4fb; color: #2a3358; border-color: rgba(58,70,201,.25); }
body[data-page-theme="paper"] #viewer-wrap { background:
  radial-gradient(900px 500px at 70% 10%, rgba(107,63,191,.10), transparent 55%),
  radial-gradient(700px 420px at 20% 90%, rgba(14,124,134,.10), transparent 60%),
  linear-gradient(180deg, #eef1fa, #e7ecf8); }
body[data-page-theme="paper"] #viewer-hud, body[data-page-theme="paper"] #viewer-fps {
  background: rgba(255,255,255,.8); color: var(--c-muted); }
body[data-page-theme="paper"] details { background: rgba(255,255,255,.8); }
body[data-page-theme="midnight"] #skybg { background:
  radial-gradient(1200px 700px at 85% -10%, rgba(128,76,208,.14), transparent 60%),
  radial-gradient(900px 600px at 10% 110%, rgba(56,66,148,.16), transparent 60%),
  linear-gradient(180deg, #060812 0%, #090d1e 55%, #05070f 100%); }
body[data-page-theme="midnight"] .panel, body[data-page-theme="midnight"] .stat,
body[data-page-theme="midnight"] .chip, body[data-page-theme="midnight"] .playbar {
  background: rgba(13,17,32,.85); }
body[data-page-theme="midnight"] nav { background: rgba(6,8,18,.97); }
body[data-page-theme="midnight"] pre.log, body[data-page-theme="midnight"] pre.script,
body[data-page-theme="midnight"] .eqbox { background: rgba(4,6,14,.9); }
@media (max-width: 760px) { .grow { grid-template-columns: 120px 1fr 70px; } #viewer-wrap { height: 380px; } }
@media (prefers-reduced-motion: reduce) {
  #flash { display: none; }
  * { scroll-behavior: auto !important; }
}
@media print {
  nav, #skybg, #flash, .topbtns, .toolbar, .playbar, .charttools, .camtabs,
  #viewer-fps, footer .no-print { display: none !important; }
  body { background: #fff; color: #111; }
  .panel, .stat { box-shadow: none; border-color: #bbb; background: #fff; }
  section.card { display: block; }
}

"""


# ---------------------------------------------------------------------------
# 4. Application JavaScript (renders everything from the JSON payload)
# ---------------------------------------------------------------------------
_APP_JS = r"""
"use strict";
/* ============ payload decode (zlib+base64 via embedded pako) ============ */
function decodePayload() {
  if (window.LAB_DATA) return window.LAB_DATA;
  if (window.LAB_Z && window.pako) {
    const bin = atob(window.LAB_Z);
    const bytes = new Uint8Array(bin.length);
    for (let i = 0; i < bin.length; i++) bytes[i] = bin.charCodeAt(i);
    const out = window.pako.inflate(bytes);
    return JSON.parse(new TextDecoder('utf-8').decode(out));
  }
  throw new Error('payload is missing (LAB_Z/LAB_DATA absent)');
}

const D = decodePayload();
const $ = (sel, root) => (root || document).querySelector(sel);
const el = (tag, cls, html) => { const e = document.createElement(tag);
  if (cls) e.className = cls; if (html !== undefined) e.innerHTML = html; return e; };
const esc = s => String(s).replace(/[&<>"']/g, c => ({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c]));
const fmt = (v, d = 4) => (typeof v === 'number' && isFinite(v)) ? Number(v.toFixed(d)).toString() : esc(v);
const fmtBytes = n => n < 1024 ? n + ' B' : n < 1048576 ? (n/1024).toFixed(1) + ' KB' : (n/1048576).toFixed(2) + ' MB';
const SERIES_COLORS = ['#3ce6e8','#a76cf5','#5cf0a8','#ffc457','#ff5c76','#5860e8','#e2e6f5','#34b4be'];
const REDUCED = window.matchMedia && window.matchMedia('(prefers-reduced-motion: reduce)').matches;
const ROWS = (D.timeline && D.timeline.rows) ? D.timeline.rows : [];

/* seeded RNG (provenance: decorative randomness is reproducible) */
function mulberry32(seed) {
  let a = (seed >>> 0) || 1;
  return function () {
    a |= 0; a = (a + 0x6D2B79F5) | 0;
    let t = Math.imul(a ^ (a >>> 15), 1 | a);
    t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}
const RNG = mulberry32((D.run && D.run.seed) || 42);

/* ============================== i18n ==================================== */
const STR = {
  tag: {ru: 'мастер-уравнение · точные решатели · 3D-лаборатория Sculta',
        en: 'master equation · precise solvers · Sculta 3D laboratory'},
  run: {ru: 'прогон', en: 'run'}, config: {ru: 'конфиг', en: 'config'},
  started: {ru: 'старт', en: 'started'}, dur: {ru: 'длительность', en: 'duration'},
  engine: {ru: 'движок', en: 'engine'}, seed: {ru: 'seed', en: 'seed'},
  checks: {ru: 'проверки', en: 'checks'},
  s_unified: {ru: 'Единая задача', en: 'Unified task'},
  s_checks: {ru: 'Проверки', en: 'Checks'},
  s_cork: {ru: 'Винтовые тождества', en: 'Corkscrew identities'},
  s_letters: {ru: 'Буквы оператора', en: 'Operator letters'},
  s_precise: {ru: 'Точные решатели', en: 'Precise solvers'},
  s_bench: {ru: 'Натурные строки', en: 'Benchmark rows'},
  s_timeline: {ru: 'Шкала физики', en: 'Physics timeline'},
  s_rows: {ru: 'строк (1 Гц)', en: 'rows (1 Hz)'},
  s_scenes: {ru: '3D-сцены', en: '3D scenes'},
  tab_overview: {ru: 'Обзор', en: 'Overview'},
  tab_scenes: {ru: '3D-сцены', en: 'Scenes'},
  tab_timeline: {ru: 'Физика 1 Гц', en: 'Timeline'},
  tab_checks: {ru: 'Проверки', en: 'Checks'},
  tab_benchmark: {ru: 'Бенчмарк', en: 'Benchmark'},
  tab_telemetry: {ru: 'Телеметрия', en: 'Telemetry'},
  tab_log: {ru: 'Лог', en: 'Log'},
  tab_files: {ru: 'Данные', en: 'Files'},
  tab_sweep: {ru: 'Сканирование', en: 'Sweep'},
  play: {ru: 'Воспроизведение', en: 'Playback'},
  play_hint: {ru: 'пробел -- пуск/пауза, стрелки -- +-1 с', en: 'space -- play/pause, arrows -- +-1 s'},
  speed: {ru: 'скорость', en: 'speed'},
  eq_master: {ru: 'Мастер-уравнение', en: 'Master equation'},
  eq_master_sub: {ru: 'безразмерное НС', en: 'dimensionless NS'},
  eq_si: {ru: 'Мастер-уравнение (SI конечный объём)', en: 'Master equation (SI finite volume)'},
  eq_cork: {ru: 'Винтовое замыкание', en: 'Corkscrew unified principle'},
  cfg_title: {ru: 'Конфиг прогона', en: 'Run config'},
  cfg_scaling: {ru: 'Переопределения масштаба', en: 'Scaling overrides'},
  k_title: {ru: 'Вектор управления k', en: 'Control vector k'},
  deco_title: {ru: 'Декорация физики', en: 'Physics decoration'},
  deco_sub: {ru: 'Каждый декоративный элемент Storm Cinematic соответствует физической величине решателя.',
             en: 'Every Storm Cinematic decoration maps to a solver quantity.'},
  deco_missing: {ru: 'Сцена storm_cinematic не рендерилась в этом прогоне.',
                 en: 'storm_cinematic was not rendered in this run.'},
  prov_title: {ru: 'Провенанс прогона', en: 'Run provenance'},
  prov_sub: {ru: 'Воспроизводимость: seed, версии, отпечаток конфига и контрольные суммы файлов.',
             en: 'Reproducibility: seed, versions, config fingerprint and file checksums.'},
  v3d: {ru: '3D-лаборатория', en: 'Interactive scene viewer'},
  v3d_sub: {ru: 'Сцены собраны движком Sculta из решений мастер-уравнения. Вращайте мышью, колесо -- зум, ПКМ -- сдвиг. Клавиши 1-9 переключают вкладки.',
            en: 'Scenes built by the Sculta engine from the solver. Drag to orbit, wheel to zoom, RMB to pan. Keys 1-9 switch tabs.'},
  auto_rot: {ru: 'автовращение', en: 'auto-rotate'},
  wire: {ru: 'сетка рёбер', en: 'wireframe'},
  reset_view: {ru: 'сброс вида', en: 'reset view'},
  fullscreen: {ru: 'во весь экран', en: 'fullscreen'},
  hq: {ru: 'качество', en: 'quality'},
  cam_over: {ru: 'Обзор', en: 'Overview'}, cam_top: {ru: 'Сверху', en: 'Top'},
  cam_chaser: {ru: 'Охотник', en: 'Chaser'}, cam_inside: {ru: 'Внутри', en: 'Inside'},
  glb_missing: {ru: 'GLB отсутствует', en: 'GLB missing'},
  glb_missing_sub: {ru: 'Движок Sculta не был доступен при прогоне; сцена сохранена как .sculta-скрипт (вкладка ниже). Запустите прогон на машине с движком, чтобы получить интерактивные модели.',
                    en: 'The Sculta engine was unavailable; the scene is kept as a .sculta script (tab below). Run on a machine with the engine for interactive models.'},
  render_png: {ru: 'Рендер Sculta (PNG)', en: 'Sculta render (PNG)'},
  blueprint: {ru: 'Чертёж (SVG blueprint)', en: 'Blueprint (SVG)'},
  script_sculta: {ru: 'Скрипт сцены (.sculta)', en: 'Scene script (.sculta)'},
  tl_empty: {ru: 'Шкала пуста', en: 'Timeline is empty'},
  raw_table: {ru: 'Сырые данные', en: 'Raw data'},
  raw_sub: {ru: 'Полные CSV/JSON лежат в data/physics_timeline.csv и .json рядом с отчётом; кнопки ниже выгружают их прямо из отчёта.',
            en: 'Full CSV/JSON live next to the report; the buttons below export them straight from the report.'},
  dl_csv: {ru: 'Скачать CSV', en: 'Download CSV'},
  dl_json: {ru: 'Скачать JSON', en: 'Download JSON'},
  dl_png: {ru: 'PNG', en: 'PNG'},
  reset_zoom: {ru: 'сброс зума', en: 'reset zoom'},
  checks_title: {ru: 'Проверки единой задачи', en: 'Unified task checks'},
  checks_sub: {ru: 'Каждая строка -- тождество мастер-уравнения, замкнутое численно или аналитически.',
               en: 'Each row is a master-equation identity closed numerically or analytically.'},
  search: {ru: 'поиск / search...', en: 'search / поиск...'},
  all: {ru: 'все', en: 'all'}, only_ok: {ru: 'только OK', en: 'only OK'},
  only_fail: {ru: 'только FAIL', en: 'only FAIL'},
  shown: {ru: 'показано', en: 'shown'},
  bench_title: {ru: 'Эмпирический бенчмарк', en: 'Empirical benchmark'},
  bench_sub: {ru: 'Newcastle-Moore 2013-05-20 couplet, зондирование OUN 72357, радарная подгонка, модальные скорости vortex_core. Якоря -- только из зафиксированных протоколов data/.',
              en: 'Newcastle-Moore 2013-05-20 couplet, OUN 72357 sounding, radar fit, vortex_core modal speeds. Anchors come only from the committed data/ protocols.'},
  quantity: {ru: 'величина', en: 'quantity'}, observed: {ru: 'наблюдение', en: 'observed'},
  model: {ru: 'модель', en: 'model'}, rel_err: {ru: 'отн. ошибка', en: 'rel. error'},
  status: {ru: 'статус', en: 'status'},
  gantt_title: {ru: 'Этапы прогона', en: 'Stage gantt'},
  gantt_sub: {ru: 'Что и сколько считалось: длительности этапов из телеметрии выполнения.',
              en: 'What ran and how long: stage durations from run telemetry.'},
  samples_title: {ru: 'Сэмплы раз в секунду', en: '1 Hz wall-clock samples'},
  samples_sub: {ru: 'Каждую секунду реального времени: стадия, память RSS, CPU процесса.',
                en: 'Every wall-clock second: stage, RSS memory, process CPU.'},
  mem_cpu: {ru: 'Память и CPU процесса', en: 'Process memory and CPU'},
  counters_title: {ru: 'Счётчики и события', en: 'Counters and events'},
  counters: {ru: 'счётчиков', en: 'counters'}, events: {ru: 'событий', en: 'events'},
  samples: {ru: 'сэмплов 1 Гц', en: '1 Hz samples'},
  log_title: {ru: 'Полный лог запуска', en: 'Full run log'},
  log_sub: {ru: 'Каждая строка консоли с меткой времени; также сохранён в logs/run.log.',
            en: 'Every console line with a timestamp; also saved as logs/run.log.'},
  copy: {ru: 'копировать', en: 'copy'},
  copied: {ru: 'скопировано', en: 'copied'},
  lines: {ru: 'строк', en: 'lines'}, of: {ru: 'из', en: 'of'},
  chip_all: {ru: 'все', en: 'all'}, chip_ok: {ru: 'OK', en: 'OK'},
  chip_fail: {ru: 'FAIL', en: 'FAIL'}, chip_warn: {ru: 'предупр.', en: 'warnings'},
  chip_engine: {ru: 'движок', en: 'engine'},
  files_title: {ru: 'Файлы прогона', en: 'Output manifest'},
  files_sub: {ru: 'Всё лежит в папке прогона рядом с этим index.html; ссылки работают, когда отчёт открыт из своей папки.',
              en: 'Everything sits in the run folder next to index.html; links work when the report is opened from its folder.'},
  file: {ru: 'файл', en: 'file'}, size: {ru: 'размер', en: 'size'},
  sha: {ru: 'SHA-256', en: 'SHA-256'},
  dict_title: {ru: 'Словарь данных шкалы 1 Гц', en: '1 Hz timeline data dictionary'},
  dict_sub: {ru: 'Каждая колонка physics_timeline.csv/JSON с определением и единицей.',
             en: 'Every physics_timeline.csv/JSON column with its definition and unit.'},
  column: {ru: 'колонка', en: 'column'}, definition: {ru: 'определение', en: 'definition'},
  unit: {ru: 'единица', en: 'unit'},
  sweep_title: {ru: 'Сканирование чувствительности', en: 'Parameter sensitivity sweep'},
  sweep_sub: {ru: 'Отклик закрытых решений на параметр; это параметрический скан, не полный прогон.',
              en: 'Closed-form solution response to one knob; a parametric scan, not a full run.'},
  sweep_none: {ru: 'Скан не запускался в этом прогоне (флаг --sweep KNOB=V1,V2,... в CLI или пункт 9 в меню).',
               en: 'No sweep was run (CLI flag --sweep KNOB=V1,V2,... or menu item 9).'},
  value: {ru: 'значение', en: 'value'}, point_ms: {ru: 'мс/точка', en: 'ms/point'},
  footer: {ru: 'мастер-уравнение торнадо, точные решатели и 3D-лаборатория Sculta. Отчёт собран автоматически, работает офлайн.',
           en: 'tornado master equation, precise solvers and the Sculta 3D laboratory. Report built automatically, works offline.'},
  payload_err: {ru: 'Не удалось декодировать данные отчёта', en: 'Failed to decode the report payload'},
  /* ---- physics texts (switched by the RU/EN button) ---- */
  unit_s: {ru: ' с', en: ' s'}, unit_m: {ru: ' м', en: ' m'},
  unit_ms: {ru: ' м/с', en: ' m/s'}, unit_pa: {ru: ' Па', en: ' Pa'},
  s_dp: {ru: 'Дp', en: 'dp'}, s_dpmin: {ru: 'Дp_min', en: 'dp_min'},
  s_prec: {ru: 'прецессия Omega_p*t', en: 'precession Omega_p*t'},
  s_helix: {ru: 'фаза спирали psi(H/2,t)', en: 'helix phase psi(H/2,t)'},
  st_umax: {ru: 'u_max (финал)', en: 'u_max (final)'},
  st_ef: {ru: 'EF (финал)', en: 'EF (final)'},
  raw_first: {ru: 'первые 12 строк', en: 'first 12 rows'},
  raw_hint: {ru: 'колонки: t, R_env 50%, R_fun 50%, R_c дифф, w_mid, eta_K, Дp_min, EF',
             en: 'columns: t, R_env 50%, R_fun 50%, R_c diff, w_mid, eta_K, dp_min, EF'},
  ch_funnel_t: {ru: 'Воронка T2 и конденсация SI', en: 'T2 envelope and SI condensation'},
  ch_funnel_s: {ru: 'огибающая R_env(z) и воронка R_funnel(z), м', en: 'envelope R_env(z) and funnel R_funnel(z), m'},
  ch_core_t: {ru: 'Диффузия ядра', en: 'Core diffusion'},
  ch_core_s: {ru: 'закон R_c^2 = R_c0^2 + 4 nu t', en: 'the law R_c^2 = R_c0^2 + 4 nu t'},
  ch_prec_t: {ru: 'Прецессия W и фаза спирали H', en: 'Precession W and helix phase H'},
  ch_prec_s: {ru: 'фазы, рад (mod 2pi)', en: 'phases, rad (mod 2pi)'},
  ch_kelvin_t: {ru: 'Кельвиновская волна K', en: 'Kelvin bending wave K'},
  ch_kelvin_s: {ru: 'eta(z,t) = A_s d0(z) sin(k_s z - omega_w t)', en: 'eta(z,t) = A_s d0(z) sin(k_s z - omega_w t)'},
  ch_pump_t: {ru: 'Осевая накачка винта', en: 'Axial corkscrew pumping'},
  ch_pump_s: {ru: 'w_cs(z,t) = sigma chi(z) u_theta2(z,t)', en: 'w_cs(z,t) = sigma chi(z) u_theta2(z,t)'},
  ch_wind_t: {ru: 'Пиковый ветер и завихренность', en: 'Peak wind and vorticity'},
  ch_wind_s: {ru: 'u_max и zeta_axis (SI)', en: 'u_max and zeta_axis (SI)'},
  ch_circ_t: {ru: 'Циркуляция и закрутка', en: 'Circulation and swirl'},
  ch_circ_s: {ru: 'Gamma(R_env) = 2 pi R u_theta(R); S = Gamma/(2 pi R u_max)',
              en: 'Gamma(R_env) = 2 pi R u_theta(R); S = Gamma/(2 pi R u_max)'},
  ch_press_t: {ru: 'Давление и энергия', en: 'Pressure and energy'},
  ch_press_s: {ru: 'циклострофический дефицит и прокси кинетической энергии', en: 'cyclostrophic deficit and kinetic-energy proxy'},
  pl_title: {ru: 'Буквы мастер-оператора: тексты физики', en: 'Master-operator letters: physics texts'},
  pl_sub: {ru: 'Каждая буква -- замкнутая физическая подсистема мастер-уравнения; текст следует переключателю RU/EN.',
           en: 'Each letter is a closed physical subsystem of the master equation; the text follows the RU/EN switch.'},
  pl_t2: {ru: '<b>T2 -- огибающая.</b> R_env(z,t) = max(R1, d0(z) + R_c2(z,t)): конус бокового смещения d0 = z tan(alpha) плюс вязкое ядро R_c^2 = R_c0^2 + 4 nu t. Наклон в линейном режиме точно tan(alpha).',
          en: '<b>T2 -- envelope.</b> R_env(z,t) = max(R1, d0(z) + R_c2(z,t)): the conical lateral offset d0 = z tan(alpha) plus the viscous core R_c^2 = R_c0^2 + 4 nu t. The slope in the linear regime is exactly tan(alpha).' },
  pl_w: {ru: '<b>W -- прецессия.</b> Omega_p = kappa_w Gamma1/(2 pi R1^2) -- доля угловой скорости кромки ядра; наклонная ось обходит вертикаль с фазой Omega_p*t.',
         en: '<b>W -- precession.</b> Omega_p = kappa_w Gamma1/(2 pi R1^2) -- a fraction of the core-edge angular rate; the tilted axis circles the vertical with phase Omega_p*t.'},
  pl_h: {ru: '<b>H -- винтовое замыкание.</b> psi(z,t) = k_h z - sigma Omega_p t, k_h = 2/(H tan(alpha)); хиральность chi(z) = 2Hz/(4z^2+H^2) максимальна (1/2) на H/2; осевая накачка w_cs = sigma chi u_theta2.',
         en: '<b>H -- corkscrew closure.</b> psi(z,t) = k_h z - sigma Omega_p t, k_h = 2/(H tan(alpha)); the chirality chi(z) = 2Hz/(4z^2+H^2) peaks (1/2) at H/2; axial pumping w_cs = sigma chi u_theta2.'},
  pl_k: {ru: '<b>K -- Кельвиновская волна.</b> Изгибная волна eta(z,t) = A_s d0(z) sin(k_s z - omega_w t) с omega_w = 0.8 Omega_p; спектр изгибных мод в локально-индукционном приближении omega_k ~ ln(1/Pi_a) sin^2(pi k / 2N).',
         en: '<b>K -- Kelvin wave.</b> The bending wave eta(z,t) = A_s d0(z) sin(k_s z - omega_w t) with omega_w = 0.8 Omega_p; the local-induction modal spectrum omega_k ~ ln(1/Pi_a) sin^2(pi k / 2N).'},
  pl_q: {ru: '<b>q* -- SI-баланс.</b> Конический ствол с сохранением циркуляции Gamma(z) = 2 pi r_c(z) u_max(z): u_theta = u_max eta e^{-(eta^2-1)/2}; циклострофический дефицит Delta p = -1/2 e rho_s u_max^2 e^{-eta^2}; div u = 0 через функцию тока.',
         en: '<b>q* -- SI balance.</b> A conical trunk with circulation conservation Gamma(z) = 2 pi r_c(z) u_max(z): u_theta = u_max eta e^{-(eta^2-1)/2}; the cyclostrophic deficit Delta p = -1/2 e rho_s u_max^2 e^{-eta^2}; div u = 0 via the stream function.'},
  pl_s: {ru: '<b>S -- закрутка.</b> S = Gamma(R_env)/(2 pi R_env u_max) -- компактность циркуляции; на профиле tornado_state S = r_c/R_env: ядро несёт всю циркуляцию огибающей.',
         en: '<b>S -- swirl.</b> S = Gamma(R_env)/(2 pi R_env u_max) -- the circulation compactness; on the tornado_state profile S = r_c/R_env: the core carries the whole envelope circulation.'},
  pl_ef: {ru: '<b>EF -- класс.</b> Пиковый модельный ветер сопоставляется шкале ветров EF (прокси 3-с порыва): EF0 >= 29 м/с ... EF5 >= 89 м/с.',
          en: '<b>EF -- class.</b> The model peak wind is mapped onto the EF wind scale (3-s gust proxy): EF0 >= 29 m/s ... EF5 >= 89 m/s.'},
  tab_engines: {ru: 'Движки', en: 'Engines'},
  eng_title: {ru: 'Сравнение независимых физических движков', en: 'Independent physics engines cross-check'},
  eng_sub: {ru: 'Четыре самостоятельных движка (без заимствований из ядра) на одном якоре среды u_max / r0 / nu. Спектральный движок независимо воспроизводит закон ядра R_c^2 = R_c0^2 + 4 nu t.',
            en: 'Four standalone engines (no borrowings from the core) on one environment anchor u_max / r0 / nu. The spectral engine independently reproduces the core law R_c^2 = R_c0^2 + 4 nu t.'},
  eng_none: {ru: 'Сравнение движков не запускалось в этом прогоне.', en: 'The engine cross-check did not run in this report.'},
  eng_umax: {ru: 'Пиковый ветер по движкам', en: 'Peak wind across engines'},
  eng_rcore: {ru: 'Ядро по движкам', en: 'Core radius across engines'},
  eng_law: {ru: 'Закон ядра против спектрального движка', en: 'Core law vs the spectral engine'},
  eng_law_s: {ru: 'sqrt(R_c0^2 + 4 nu t) и пиковый радиус спектрального поля', en: 'sqrt(R_c0^2 + 4 nu t) and the spectral-field peak radius'},
  eng_consensus: {ru: 'Консенсус движков', en: 'Engine consensus'},
  eng_core_law: {ru: 'закон ядра', en: 'core law'},
  eng_ratio: {ru: 'спектр. отношение', en: 'spectral ratio'},
  eng_method: {ru: 'метод', en: 'method'},
  sw_funnel: {ru: 'воронка, м', en: 'funnel, m'},
  sw_env: {ru: 'огибающая, м', en: 'envelope, m'},
  unit_mb: {ru: 'МБ', en: 'MB'},
};
let LANG = 'ru';
try { LANG = localStorage.getItem('torLabLang') || 'ru'; } catch (e) {}
const t = key => (STR[key] ? STR[key][LANG] : key);
const bi = key => { const s = STR[key]; if (!s) return key;
  return LANG === 'ru' ? s.ru + ' <span class="en">' + s.en + '</span>'
                       : '<span class="lru">' + s.ru + '</span> ' + s.en; };

/* ============================== palette ================================= */
let _palCache = {};
function pal() {
  const cs = getComputedStyle(document.documentElement);
  const g = n => cs.getPropertyValue(n).trim() || '#949ec4';
  const key = document.body.dataset.pageTheme || 'base';
  if (_palCache.key !== key) {
    _palCache = { key, muted: g('--c-muted'), text: g('--c-text'),
      accent: g('--c-accent'), bg: g('--c-bg'), grid: g('--c-accent3') };
  }
  return _palCache;
}

/* ============================== header ================================== */
function renderHeader() {
  const r = D.run, u = D.unified;
  $('#brandname').textContent = 'Tor - \u{1F9EA} LAB \u{1F9EB}';
  $('#brandtag').innerHTML = t('tag');
  const chips = $('#chips'); chips.innerHTML = '';
  const add = (html, cls) => chips.appendChild(el('span', 'chip ' + (cls||''), html));
  add(t('run') + ' <b>' + esc(r.label) + '</b>');
  add(t('config') + ' <b>' + esc(D.config.name) + '</b>');
  add(t('started') + ' <b>' + esc(r.started) + '</b>');
  add(t('dur') + ' <b>' + r.duration_s.toFixed(2) + t('unit_s') + '</b>');
  add(t('engine') + ' <b>' + esc(r.engine) + '</b>');
  add(t('seed') + ' <b>' + esc(String(r.seed)) + '</b>');
  const total = (u.counts.corkscrew + u.counts.letters + u.counts.precise + u.counts.benchmark);
  add(t('checks') + ' <b>' + total + '</b> ' + (u.all_ok ? 'OK' : 'FAIL'), u.all_ok ? 'ok' : 'bad');
  const sum = $('#summary'); sum.innerHTML = '';
  const card = (k, v, cls) => { const s = el('div', 'stat');
    s.appendChild(el('div', 'k', k)); s.appendChild(el('div', 'v ' + (cls||''), v)); return s; };
  sum.appendChild(card(bi('s_unified'), u.all_ok ? 'ALL OK' : 'FAIL', u.all_ok ? 'ok' : 'bad'));
  sum.appendChild(card(bi('s_checks'), String(total), 'acc'));
  sum.appendChild(card(bi('s_cork'), String(u.counts.corkscrew), 'acc2'));
  sum.appendChild(card(bi('s_letters'), String(u.counts.letters), 'acc2'));
  sum.appendChild(card(bi('s_precise'), String(u.counts.precise), 'acc2'));
  sum.appendChild(card(bi('s_bench'), String(u.counts.benchmark), 'acc2'));
  sum.appendChild(card(bi('s_timeline'), ROWS.length + ' ' + t('s_rows'), 'acc'));
  sum.appendChild(card(bi('s_scenes'), String(D.scenes.length), 'acc2'));
}

/* ============================== tabs ==================================== */
const TABS = [['overview','tab_overview'],['scenes','tab_scenes'],['timeline','tab_timeline'],
  ['checks','tab_checks'],['benchmark','tab_benchmark'],['telemetry','tab_telemetry'],
  ['log','tab_log'],['files','tab_files'],['sweep','tab_sweep'],['engines','tab_engines']];
function renderTabs() {
  const nav = $('#nav'); nav.innerHTML = '';
  TABS.forEach(([id, key], i) => {
    const b = el('button', '', t(key) + ' <span class="muted">/' + STR[key].en + '</span>');
    b.dataset.tab = id;
    b.setAttribute('role', 'tab');
    b.setAttribute('aria-label', STR[key].en);
    b.onclick = () => showTab(id);
    if (id === 'sweep' && !D.sweep) b.style.display = 'none';
    nav.appendChild(b);
  });
  showTab((location.hash || '').replace('#', '') || 'overview');
}
function showTab(id) {
  if (!TABS.some(x => x[0] === id)) id = 'overview';
  document.querySelectorAll('#nav button').forEach(b => {
    const on = b.dataset.tab === id;
    b.classList.toggle('active', on);
    b.setAttribute('aria-selected', on ? 'true' : 'false');
  });
  document.querySelectorAll('section.card').forEach(s =>
    s.classList.toggle('active', s.id === 'tab-' + id));
  if (id === 'scenes') ensureViewer();
  if (history.replaceState) history.replaceState(null, '', '#' + id);
}

/* ============================== overview ================================ */
function renderOverview() {
  const p = $('#tab-overview'); p.innerHTML = '';
  const eq = (txt, cls) => { const q = el('div', 'eqbox ' + cls); q.textContent = txt; return q; };
  const pan1 = el('div', 'panel', '<h2>' + bi('eq_master') +
    ' <span class="en">' + esc(t('eq_master_sub')) + '</span></h2>');
  pan1.appendChild(eq(D.equations.dimensionless, ''));
  pan1.appendChild(el('h2', '', bi('eq_si')));
  pan1.appendChild(eq(D.equations.si, 'si'));
  pan1.appendChild(el('h2', '', bi('eq_cork')));
  pan1.appendChild(eq(D.equations.corkscrew, 'cork'));
  p.appendChild(pan1);

  /* physics letters panel: real physics texts, switched by RU/EN */
  const panL = el('div', 'panel', '<h2>' + bi('pl_title') + '</h2>' +
    '<p class="sub">' + bi('pl_sub') + '</p>');
  const letters = el('div', 'deco');
  ['pl_t2','pl_w','pl_h','pl_k','pl_q','pl_s','pl_ef'].forEach(k =>
    letters.appendChild(el('div', 'item', t(k))));
  panL.appendChild(letters);
  p.appendChild(panL);

  const pan2 = el('div', 'panel', '<h2>' + bi('cfg_title') + '</h2>' +
    '<p class="sub">' + esc(D.config.description || '') + '</p>');
  const kv = el('div', 'kv');
  const kvAdd = (k, v) => { kv.appendChild(el('div', 'k', k)); kv.appendChild(el('div', 'v', v)); };
  kvAdd(esc(t('config')) + ' / config', '<b>' + esc(D.config.name) + '</b> -- ' + esc(D.config.title || ''));
  kvAdd('timeline', D.config.timeline_seconds + ' с, 1 Hz');
  kvAdd('scene time', D.config.scene_time_s + ' с');
  kvAdd('scenes', D.config.scenes.join(', '));
  kvAdd('formats', D.config.formats.join(', ') + ' @ ' + D.config.render_size + 'px');
  kvAdd('theme', esc(D.config.theme));
  pan2.appendChild(kv);
  if (Object.keys(D.config.scaling).length) {
    pan2.appendChild(el('h3', '', '<br>' + bi('cfg_scaling')));
    const tb = el('tbody');
    Object.entries(D.config.scaling).forEach(([k, v]) =>
      tb.appendChild(el('tr', '', '<td class="mono">' + esc(k) + '</td><td class="num">' + fmt(v) + '</td>')));
    const tb2 = el('table'); tb2.appendChild(tb); pan2.appendChild(tb2);
    (D.config.cost_warnings || []).forEach(w => pan2.appendChild(el('div', 'hint warn mono', esc(w))));
  }
  p.appendChild(pan2);

  const pan3 = el('div', 'panel', '<h2>' + bi('k_title') + '</h2>');
  const t3 = el('table'); const tb3 = el('tbody');
  Object.entries(D.control_vector).forEach(([k, v]) =>
    tb3.appendChild(el('tr', '', '<td class="mono muted">' + esc(k) + '</td><td class="mono">' + esc(String(v)) + '</td>')));
  t3.appendChild(tb3); pan3.appendChild(t3); p.appendChild(pan3);

  const panP = el('div', 'panel', '<h2>' + bi('prov_title') + '</h2>' +
    '<p class="sub">' + bi('prov_sub') + '</p>');
  const kvP = el('div', 'kv');
  const kvPAdd = (k, v) => { kvP.appendChild(el('div', 'k', k)); kvP.appendChild(el('div', 'v', v)); };
  const M = D.manifest || {};
  kvPAdd('seed', '<b>' + esc(String(D.run.seed)) + '</b>');
  kvPAdd('Tor LAB', esc(D.run.lab_version));
  kvPAdd('python', esc(M.python || 'n/a'));
  kvPAdd('platform', esc(M.platform || 'n/a'));
  kvPAdd('config sha256', '<span class="mono">' + esc(String(M.config_fingerprint_sha256 || 'n/a')).slice(0, 16) + '...</span>');
  kvPAdd('files', String(M.n_files || D.files.length));
  panP.appendChild(kvP);
  p.appendChild(panP);

  const pan4 = el('div', 'panel', '<h2>' + bi('deco_title') + '</h2>' +
    '<p class="sub">' + bi('deco_sub') + '</p>');
  const dc = el('div', 'deco');
  const dec = D.scenes.find(s => s.name === 'storm_cinematic');
  if (dec && dec.meta.physics_decoration) {
    Object.entries(dec.meta.physics_decoration).forEach(([k, v]) =>
      dc.appendChild(el('div', 'item', '<b>' + esc(k) + '</b> -- ' + esc(v))));
  } else {
    dc.appendChild(el('div', 'item muted', esc(t('deco_missing'))));
  }
  pan4.appendChild(dc); p.appendChild(pan4);
}

/* ============================ playback ================================== */
function rowAt(tq) {
  if (!ROWS.length) return null;
  const T = ROWS.length - 1;
  const x = Math.min(Math.max(tq, 0), T);
  const i0 = Math.floor(x), i1 = Math.min(i0 + 1, T), f = x - i0;
  const a = ROWS[i0], b = ROWS[i1];
  const out = {t_s: x};
  Object.keys(a).forEach(k => {
    if (typeof a[k] === 'number' && typeof b[k] === 'number') out[k] = a[k] + (b[k] - a[k]) * f;
    else out[k] = (f < 0.5 ? a[k] : b[k]);
  });
  return out;
}
const Play = {
  playing: false, t: 0, speed: 1, subs: [], bars: [],
  T: ROWS.length ? ROWS.length - 1 : 0,
  subscribe(fn) { this.subs.push(fn); },
  setT(v, silent) { this.t = Math.min(Math.max(v, 0), this.T);
    if (!silent) this.emit(); },
  toggle(force) { this.playing = (force === undefined) ? !this.playing : !!force;
    this.updateBars(); },
  setSpeed(s) { this.speed = s; },
  emit() {
    const row = rowAt(this.t);
    this.subs.forEach(fn => { try { fn(row, this.t); } catch (e) {} });
    this.updateBars();
  },
  updateBars() {
    this.bars.forEach(b => {
      b.btn.textContent = this.playing ? '❚❚' : '▶';
      b.btn.setAttribute('aria-label', this.playing ? 'pause' : 'play');
      if (document.activeElement !== b.range) b.range.value = String(this.t);
      b.time.textContent = 't = ' + this.t.toFixed(1) + t('unit_s');
      b.val.textContent = this.valText();
    });
  },
  valText() {
    const r = rowAt(this.t);
    if (!r) return '';
    return 'R_env ' + fmt(r.envelope_r_50_m, 1) + t('unit_m') + ' · u_max ' + fmt(r.u_theta_max_ms, 1) +
      t('unit_ms') + ' · ' + t('s_dp') + ' ' + fmt(r.delta_p_min_pa, 0) + t('unit_pa') + ' · ' + (r.ef_label || '');
  },
  initLoop() {
    let last = performance.now();
    const step = (now) => {
      const dt = (now - last) / 1000; last = now;
      if (this.playing && !document.hidden && !REDUCED) {
        this.t += dt * this.speed;
        if (this.t > this.T) this.t = 0;
        this.emit();
      }
      requestAnimationFrame(step);
    };
    requestAnimationFrame(step);
  }
};

function renderPlaybar(host, compact) {
  const bar = el('div', 'playbar' + (compact ? ' compact' : ''));
  const btn = el('button', 'pbtn', '▶');
  btn.setAttribute('aria-label', 'play');
  const range = el('input'); range.type = 'range';
  range.min = '0'; range.max = String(Play.T); range.step = '0.05'; range.value = '0';
  range.setAttribute('aria-label', 'timeline scrubber');
  const time = el('span', 'ptime', 't = 0.0' + t('unit_s'));
  const sel = el('select');
  sel.innerHTML = '<option value="0.5">0.5x</option><option value="1" selected>1x</option>' +
                  '<option value="2">2x</option><option value="4">4x</option><option value="8">8x</option>';
  sel.setAttribute('aria-label', t('speed'));
  const val = el('span', 'pval muted', Play.valText());
  btn.onclick = () => Play.toggle();
  range.oninput = () => Play.setT(parseFloat(range.value));
  sel.onchange = () => Play.setSpeed(parseFloat(sel.value));
  bar.appendChild(btn); bar.appendChild(range); bar.appendChild(time);
  if (!compact) { bar.appendChild(sel); }
  bar.appendChild(val);
  host.appendChild(bar);
  if (compact) { const hint = el('div', 'hint', esc(t('play_hint'))); host.appendChild(hint); }
  Play.bars.push({btn, range, time, val, compact: !!compact});
}

/* ========================= 3D viewer (v2) =============================== */
let V = null;
function ensureViewer() {
  if (V) return;
  V = new Viewer($('#viewer-wrap'));
  renderSceneTabs();
  showScene(0);
}
class Viewer {
  constructor(container) {
    this.container = container; this.cache = {}; this.current = null; this.wire = false;
    this.raf = null; this.frames = 0; this.fpsT = performance.now(); this.fps = 0;
    this.roles = {}; this.boltMats = []; this.debrisMeshes = []; this.dustMeshes = [];
    this.flashLight = null; this.particles = []; this.clouds = null;
    const w = container.clientWidth || 900, h = container.clientHeight || 540;
    this.renderer = new THREE.WebGLRenderer({ antialias: true, alpha: true });
    this.renderer.setPixelRatio(Math.min(window.devicePixelRatio, 2));
    this.renderer.setSize(w, h);
    container.appendChild(this.renderer.domElement);
    this.scene = new THREE.Scene();
    this.camera = new THREE.PerspectiveCamera(45, w / h, 0.1, 20000);
    this.controls = new THREE.OrbitControls(this.camera, this.renderer.domElement);
    this.controls.autoRotate = !REDUCED; this.controls.autoRotateSpeed = 1.6;
    this.controls.enableDamping = true; this.controls.dampingFactor = 0.08;
    const hemi = new THREE.HemisphereLight(0xa78cf5, 0x1a1f42, 0.9); this.scene.add(hemi);
    const dir = new THREE.DirectionalLight(0xffffff, 0.9); dir.position.set(1, 1.6, 0.8);
    this.scene.add(dir);
    const cyan = new THREE.PointLight(0x3ce6e8, 0.5, 0, 2); cyan.position.set(-600, 400, 500);
    this.scene.add(cyan);
    this.flashLight = new THREE.PointLight(0xbfe4ff, 0.0, 0, 2);
    this.flashLight.position.set(300, 1400, 200); this.scene.add(this.flashLight);
    this.grid = new THREE.GridHelper(4000, 40, 0x5860e8, 0x232a54);
    this.grid.material.transparent = true; this.grid.material.opacity = 0.35;
    this.scene.add(this.grid);
    window.addEventListener('resize', () => this.resize());
    const loop = () => { this.raf = requestAnimationFrame(loop);
      if (!$('#tab-scenes').classList.contains('active')) return;
      this.controls.update(); this.renderer.render(this.scene, this.camera);
      this.frames++;
      const now = performance.now();
      if (now - this.fpsT > 700) {
        this.fps = Math.round(this.frames * 1000 / (now - this.fpsT));
        this.frames = 0; this.fpsT = now;
        const f = $('#viewer-fps'); if (f) f.innerHTML = '<b>' + this.fps + '</b> FPS';
      } };
    loop();
  }
  resize() {
    const w = this.container.clientWidth, h = this.container.clientHeight;
    if (!w || !h) return;
    this.camera.aspect = w / h; this.camera.updateProjectionMatrix();
    this.renderer.setSize(w, h);
  }
  fit(obj) {
    const box = new THREE.Box3().setFromObject(obj);
    const size = box.getSize(new THREE.Vector3());
    const center = box.getCenter(new THREE.Vector3());
    const radius = Math.max(size.x, size.y, size.z) || 100;
    this.fitRadius = radius; this.fitHeight = size.y || radius;
    obj.position.sub(center);
    this.camera.position.set(radius * 0.92, radius * 0.58, radius * 1.08);
    this.camera.near = Math.max(radius / 100, 0.1); this.camera.far = radius * 60;
    this.camera.updateProjectionMatrix();
    this.controls.target.set(0, radius * 0.06, 0);
    this.grid.scale.setScalar(radius / 60);
    this.grid.visible = true;
    this.buildStormDecor(radius, size.y || radius);
    this.scene.fog = new THREE.Fog(0x0d1126, radius * 6, radius * 30);
  }
  buildStormDecor(radius, height) {
    // debris particles: two shells with differential rotation (Lamb-Oseen-like)
    this.particles.forEach(p => this.scene.remove(p));
    this.particles = [];
    const mkCloud = (n, r0, r1, y0, y1, color, size) => {
      const pos = new Float32Array(n * 3);
      for (let i = 0; i < n; i++) {
        const a = RNG() * Math.PI * 2;
        const r = r0 + RNG() * (r1 - r0);
        pos[i * 3] = Math.cos(a) * r;
        pos[i * 3 + 1] = y0 + RNG() * (y1 - y0);
        pos[i * 3 + 2] = Math.sin(a) * r;
      }
      const geo = new THREE.BufferGeometry();
      geo.setAttribute('position', new THREE.BufferAttribute(pos, 3));
      const mat = new THREE.PointsMaterial({ color, size: Math.max(size, 2),
        transparent: true, opacity: 0.55,
        blending: THREE.AdditiveBlending, depthWrite: false });
      const pts = new THREE.Points(geo, mat);
      this.scene.add(pts); this.particles.push(pts);
      return pts;
    };
    const rEnv = Math.min(radius * 0.35, radius);
    mkCloud(420, rEnv * 0.25, rEnv * 0.6, height * 0.03, height * 0.85, 0xa76cf5, radius / 220);
    mkCloud(650, rEnv * 0.6, rEnv * 1.15, height * 0.02, height * 0.7, 0x3ce6e8, radius / 300);
    // procedural cloud deck around the trunk top
    if (this.clouds) this.scene.remove(this.clouds);
    this.clouds = new THREE.Group();
    const cv = document.createElement('canvas'); cv.width = cv.height = 128;
    const cx = cv.getContext('2d');
    const grd = cx.createRadialGradient(64, 64, 8, 64, 64, 62);
    grd.addColorStop(0, 'rgba(220,225,245,0.75)');
    grd.addColorStop(0.5, 'rgba(150,155,200,0.35)');
    grd.addColorStop(1, 'rgba(120,125,170,0)');
    cx.fillStyle = grd; cx.fillRect(0, 0, 128, 128);
    for (let i = 0; i < 26; i++) { // noise puffs
      cx.globalAlpha = 0.16 + RNG() * 0.2;
      const px = 20 + RNG() * 88, py = 20 + RNG() * 88, pr = 10 + RNG() * 30;
      const g2 = cx.createRadialGradient(px, py, 1, px, py, pr);
      g2.addColorStop(0, 'rgba(255,255,255,0.6)'); g2.addColorStop(1, 'rgba(255,255,255,0)');
      cx.fillStyle = g2; cx.beginPath(); cx.arc(px, py, pr, 0, 7); cx.fill();
    }
    cx.globalAlpha = 1;
    const tex = new THREE.CanvasTexture(cv);
    for (let i = 0; i < 22; i++) {
      const sp = new THREE.Sprite(new THREE.SpriteMaterial({
        map: tex, transparent: true, opacity: 0.5 + RNG() * 0.4, depthWrite: false }));
      const a = RNG() * Math.PI * 2, r = radius * (0.35 + RNG() * 0.55);
      sp.position.set(Math.cos(a) * r, height * (0.96 + RNG() * 0.1), Math.sin(a) * r);
      const s = radius * (0.22 + RNG() * 0.22);
      sp.scale.set(s, s * 0.55, 1);
      this.clouds.add(sp);
    }
    this.scene.add(this.clouds);
  }
  show(sceneIdx) {
    const sc = D.scenes[sceneIdx]; if (!sc) return;
    this.clear();
    const wrap = this.container;
    if (!sc.glb_b64) {
      wrap.appendChild(el('div', 'panel',
        '<h2>' + bi('glb_missing') + '</h2>' +
        '<p class="sub">' + esc(t('glb_missing_sub')) + '</p>'));
      this.current = null; return;
    }
    const bin = atob(sc.glb_b64);
    const bytes = new Uint8Array(bin.length);
    for (let i = 0; i < bin.length; i++) bytes[i] = bin.charCodeAt(i);
    const loader = new THREE.GLTFLoader();
    loader.parse(bytes.buffer, '', gltf => {
      if (this._want !== sceneIdx) return;
      const obj = gltf.scene;
      this.scene.add(obj);
      this.fit(obj);
      this.collectRoles(obj);
      this.setWire(this.wire);
      this.current = obj;
    }, err => {
      wrap.appendChild(el('div', 'panel bad', 'Ошибка парсинга GLB: ' + esc(String(err))));
    });
    this._want = sceneIdx;
  }
  collectRoles(obj) {
    // per-mesh material clones so playback can animate each mesh separately
    this.roles = {}; this.boltMats = []; this.debrisMeshes = []; this.dustMeshes = [];
    obj.traverse(o => {
      if (!o.isMesh || !o.material) return;
      if (!Array.isArray(o.material)) o.material = o.material.clone();
      const name = String(o.material.name || '').toLowerCase();
      const has = s => name.includes(s);
      let role = null;
      if (has('funnel')) role = 'funnel';
      else if (has('condensation')) role = 'cond';
      else if (has('corkscrew') || has('helix')) role = 'axis';
      else if (has('lightning')) { role = 'bolt'; this.boltMats.push(o.material); }
      else if (has('debris')) { role = 'debris'; this.debrisMeshes.push(o); }
      else if (has('dust')) { role = 'dust'; this.dustMeshes.push(o); }
      else if (has('rain')) role = 'rain';
      else if (has('wall_cloud')) role = 'wall';
      else if (has('cloud')) role = 'cloud';
      else if (has('ground')) role = 'ground';
      if (role) { (this.roles[role] = this.roles[role] || []).push(o); }
    });
  }
  applyTime(row, tsec) {
    if (!row || !this.current || !this.fitRadius) return;
    const r0 = ROWS.length ? ROWS[0].envelope_r_50_m : 0;
    const ratio = r0 ? Math.min(Math.max(row.envelope_r_50_m / r0, 0.55), 2.6) : 1;
    (this.roles.funnel || []).concat(this.roles.cond || []).forEach(m => {
      m.scale.x = ratio; m.scale.z = ratio;
    });
    (this.roles.axis || []).forEach(m => { m.rotation.y = -(row.helix_phase_mid_rad || 0); });
    (this.roles.debris || []).forEach((m, i) => {
      m.rotation.y = (row.precession_phase_rad || 0) * (1 + 0.07 * i);
    });
    this.dustMeshes.forEach((m, i) => { m.rotation.y = tsec * 0.7 + i * 0.55; });
    let maxPulse = 0;
    this.boltMats.forEach((mat, i) => {
      const p = this.flashEnv(tsec, i); maxPulse = Math.max(maxPulse, p);
      mat.opacity = 0.25 + 0.75 * p;
      if ('emissiveIntensity' in mat) mat.emissiveIntensity = 0.3 + 2.6 * p;
    });
    (this.roles.rain || []).forEach(m => {
      if (m.material) m.material.opacity = 0.16 + 0.08 * Math.sin(tsec * 2 * Math.PI / 9);
    });
    (this.roles.wall || []).forEach(m => { m.rotation.y = tsec * 0.02; });
    (this.roles.cloud || []).forEach(m => { m.rotation.y = tsec * 0.012; });
    if (this.particles.length >= 2) {
      this.particles[0].rotation.y = tsec * 0.55;
      this.particles[1].rotation.y = tsec * 0.28;
    }
    if (this.clouds) this.clouds.rotation.y = tsec * 0.01;
    if (this.flashLight) this.flashLight.intensity = 5.5 * maxPulse;
    const hud = $('#scene-hud');
    if (hud) hud.innerHTML =
      '<b>t = ' + tsec.toFixed(1) + t('unit_s') + '</b> · R_env <b>' + fmt(row.envelope_r_50_m, 1) +
      '</b>' + t('unit_m') + ' · u_max <b>' + fmt(row.u_theta_max_ms, 1) + '</b>' + t('unit_ms') +
      ' · ' + t('s_dp') + ' <b>' + fmt(row.delta_p_min_pa, 0) + '</b>' + t('unit_pa') +
      ' · <b>' + esc(row.ef_label || '') + '</b>';
  }
  flashEnv(tsec, idx) {
    const off = (idx * 2654435761 % 1000) / 1000;
    const s = tsec * 0.31 + idx * 0.37 + off * 0.017;
    const ph = s - Math.floor(s);
    if (ph < 0.05) return Math.sin(ph / 0.05 * Math.PI);
    if (ph >= 0.055 && ph < 0.075) return 0.5 * Math.sin((ph - 0.055) / 0.02 * Math.PI);
    return 0;
  }
  camPreset(kind) {
    if (!this.current && !this.fitRadius) return;
    const r = this.fitRadius || 100;
    if (kind === 'overview') {
      this.camera.position.set(r * 0.92, r * 0.58, r * 1.08);
      this.controls.target.set(0, r * 0.06, 0);
    } else if (kind === 'top') {
      this.camera.position.set(0.01, r * 1.5, 0.01);
      this.controls.target.set(0, 0, 0);
    } else if (kind === 'chaser') {
      this.camera.position.set(r * 1.15, r * 0.22, r * 0.85);
      this.controls.target.set(0, r * 0.14, 0);
    } else if (kind === 'inside') {
      this.camera.position.set(r * 0.16, r * 0.28, r * 0.16);
      this.controls.target.set(0, r * 0.45, 0);
    }
    this.camera.lookAt(this.controls.target);
  }
  setQuality(hq) {
    this.renderer.setPixelRatio(hq ? Math.min(window.devicePixelRatio, 2) : 1);
  }
  clear() {
    if (this.current) { this.scene.remove(this.current); this.current = null; }
    this.roles = {}; this.boltMats = []; this.debrisMeshes = []; this.dustMeshes = [];
    [...this.container.querySelectorAll('.panel')].forEach(n => n.remove());
  }
  setWire(on) { this.wire = on;
    this.scene.traverse(o => { if (o.isMesh && o.material) {
      (Array.isArray(o.material) ? o.material : [o.material]).forEach(m => m.wireframe = on); } }); }
  reset() { if (this.current) this.fit(this.current); }
}
function renderSceneTabs() {
  const host = $('#scenetabs'); host.innerHTML = '';
  D.scenes.forEach((sc, i) => {
    const b = el('button', '', esc(LANG === 'ru' ? sc.title_ru : sc.title_en));
    b.onclick = () => showScene(i);
    b.dataset.idx = i; host.appendChild(b);
  });
}
function showScene(i) {
  document.querySelectorAll('#scenetabs button').forEach(b =>
    b.classList.toggle('active', +b.dataset.idx === i));
  if (V) V.show(i);
  const sc = D.scenes[i];
  const hud = $('#viewer-hud');
  if (hud) hud.innerHTML = '<b>' + esc(LANG === 'ru' ? sc.title_ru : sc.title_en) +
    '</b><br>' + esc(sc.name) + ' · GLB ' + fmtBytes(sc.glb_b64 ? Math.round(sc.glb_b64.length * 3 / 4) : 0);
  const meta = $('#scene-meta'); meta.innerHTML = '';
  const kv = el('div', 'kv');
  const kvAdd = (k, v) => { kv.appendChild(el('div', 'k', k)); kv.appendChild(el('div', 'v', v)); };
  Object.entries(sc.meta || {}).forEach(([k, v]) => {
    if (k === 'physics_decoration' || k === 'script') return;
    kvAdd(esc(k), typeof v === 'number' ? fmt(v) : esc(String(v)));
  });
  meta.appendChild(kv);
  if (sc.meta && sc.meta.physics_decoration) {
    const dc = el('div', 'deco');
    Object.entries(sc.meta.physics_decoration).forEach(([k, v]) =>
      dc.appendChild(el('div', 'item', '<b>' + esc(k) + '</b> -- ' + esc(v))));
    meta.appendChild(dc);
  }
  const media = $('#scene-media'); media.innerHTML = '';
  if (sc.png_uri) {
    const d1 = el('details', '', '<summary>' + esc(t('render_png')) + ', ' + D.config.render_size + 'px</summary>');
    const in1 = el('div', 'inner'); in1.appendChild(el('img', 'render'));
    in1.querySelector('img').src = sc.png_uri; d1.appendChild(in1); media.appendChild(d1);
  }
  if (sc.svg_text) {
    const d2 = el('details', '', '<summary>' + esc(t('blueprint')) + '</summary>');
    const in2 = el('div', 'inner svgwrap'); in2.innerHTML = sc.svg_text;
    d2.appendChild(in2); media.appendChild(d2);
  }
  if (sc.script_text) {
    const d3 = el('details', '', '<summary>' + esc(t('script_sculta')) + '</summary>');
    const in3 = el('div', 'inner'); const pre = el('pre', 'script'); pre.textContent = sc.script_text;
    in3.appendChild(pre); d3.appendChild(in3); media.appendChild(d3);
  }
}
function sceneButtons() {
  $('#btn-autorot').onclick = e => { if (!V) return;
    V.controls.autoRotate = !V.controls.autoRotate;
    e.currentTarget.classList.toggle('on', V.controls.autoRotate);
    const cb = e.currentTarget.querySelector('input'); if (cb) cb.checked = V.controls.autoRotate; };
  $('#btn-wire').onclick = e => { if (!V) return;
    V.setWire(!V.wire);
    e.currentTarget.classList.toggle('on', V.wire);
    const cb = e.currentTarget.querySelector('input'); if (cb) cb.checked = V.wire; };
  $('#btn-reset').onclick = () => V && V.reset();
  $('#btn-full').onclick = () => {
    const w = $('#viewer-wrap');
    if (document.fullscreenElement) document.exitFullscreen();
    else w.requestFullscreen && w.requestFullscreen();
  };
  $('#btn-hq').onclick = e => { if (!V) return;
    const on = !e.currentTarget.classList.contains('on');
    e.currentTarget.classList.toggle('on', on);
    V.setQuality(on);
    const cb = e.currentTarget.querySelector('input'); if (cb) cb.checked = on; };
  document.querySelectorAll('#camtabs button').forEach(b => {
    b.onclick = () => { if (!V) return;
      document.querySelectorAll('#camtabs button').forEach(x => x.classList.remove('active'));
      b.classList.add('active');
      V.camPreset(b.dataset.cam); };
  });
}

/* ===================== line charts (v2: cursor/zoom/PNG) ================= */
const CHARTS = [];
class LineChart {
  constructor(canvas, title, unit) {
    this.cv = canvas; this.ctx = canvas.getContext('2d');
    this.title = title; this.unit = unit || '';
    this.series = []; this.hidden = new Set();
    this.hoverX = null; this.cursor = null; this.view = null;
    canvas.addEventListener('mousemove', e => {
      const r = canvas.getBoundingClientRect();
      this.hoverX = (e.clientX - r.left) / r.width;
      this.draw();
    });
    canvas.addEventListener('mouseleave', () => { this.hoverX = null; this.draw(); });
    canvas.addEventListener('wheel', e => {
      if (!this.series.length) return;
      e.preventDefault();
      const f = e.deltaY > 0 ? 1.25 : 0.8;
      const x0 = this.view ? this.view.x0 : this._x0, x1 = this.view ? this.view.x1 : this._x1;
      const cx = this.hoverX !== null ? (x0 + this.hoverX * (x1 - x0)) : (x0 + x1) / 2;
      let n0 = cx - (cx - x0) * f, n1 = cx + (x1 - cx) * f;
      if (n1 - n0 < 1) return;
      this.view = {x0: n0, x1: n1};
      this.draw();
    }, {passive: false});
    canvas.addEventListener('dblclick', () => { this.view = null; this.draw(); });
    new ResizeObserver(() => this.draw()).observe(canvas);
    CHARTS.push(this);
  }
  setSeries(series) { this.series = series; this.hidden.clear(); this.view = null; this.buildLegend(); this.draw(); }
  setCursor(v) { this.cursor = v; this.draw(); }
  buildLegend() {
    const host = this.legendHost; if (!host) return;
    host.innerHTML = '';
    this.series.forEach((s, i) => {
      const lg = el('span', 'lg' + (this.hidden.has(i) ? ' off' : ''));
      lg.appendChild(el('span', 'sw')); lg.querySelector('.sw').style.background = s.color;
      lg.appendChild(document.createTextNode(s.name + (s.unit ? ', ' + s.unit : '')));
      lg.onclick = () => { this.hidden.has(i) ? this.hidden.delete(i) : this.hidden.add(i);
        this.buildLegend(); this.draw(); };
      host.appendChild(lg);
    });
  }
  draw() {
    const cv = this.cv, ctx = this.ctx;
    const w = cv.clientWidth || 800, h = cv.clientHeight || 300;
    if (!cv.clientWidth) return;
    const P = pal();
    const dpr = Math.min(window.devicePixelRatio || 1, 2);
    cv.width = w * dpr; cv.height = h * dpr;
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    ctx.clearRect(0, 0, w, h);
    const pad = { l: 56, r: 14, t: 26, b: 30 };
    let xs = [], ys = [];
    this.series.forEach((s, i) => { if (this.hidden.has(i)) return;
      s.points.forEach(p => { xs.push(p[0]); ys.push(p[1]); }); });
    if (!xs.length) { ctx.fillStyle = P.muted; ctx.font = '13px sans-serif';
      ctx.fillText('нет данных / no data', pad.l, h / 2); return; }
    let x0 = Math.min(...xs), x1 = Math.max(...xs);
    if (this.view) { x0 = this.view.x0; x1 = this.view.x1; }
    this._x0 = x0; this._x1 = x1;
    let y0 = Math.min(...ys), y1 = Math.max(...ys);
    if (x1 === x0) { x1 = x0 + 1; } if (y1 === y0) { y1 = y0 + 1; }
    const yPad = (y1 - y0) * 0.08; y0 -= yPad; y1 += yPad;
    const X = v => pad.l + (v - x0) / (x1 - x0) * (w - pad.l - pad.r);
    const Y = v => h - pad.b - (v - y0) / (y1 - y0) * (h - pad.t - pad.b);
    ctx.strokeStyle = 'rgba(148,158,196,.15)'; ctx.lineWidth = 1;
    ctx.fillStyle = P.muted; ctx.font = '11px sans-serif';
    for (let i = 0; i <= 5; i++) {
      const yy = pad.t + i * (h - pad.t - pad.b) / 5;
      ctx.beginPath(); ctx.moveTo(pad.l, yy); ctx.lineTo(w - pad.r, yy); ctx.stroke();
      const val = y1 - i * (y1 - y0) / 5;
      ctx.fillText(this.tick(val), 6, yy + 4);
    }
    for (let i = 0; i <= 6; i++) {
      const xx = pad.l + i * (w - pad.l - pad.r) / 6;
      ctx.beginPath(); ctx.moveTo(xx, pad.t); ctx.lineTo(xx, h - pad.b); ctx.stroke();
      ctx.fillText(this.tick(x0 + i * (x1 - x0) / 6), xx - 14, h - pad.b + 16);
    }
    ctx.fillStyle = P.text; ctx.font = '600 13px sans-serif';
    ctx.fillText(this.title, pad.l, 16);
    if (this.unit) { ctx.fillStyle = P.muted; ctx.font = '11px sans-serif';
      ctx.fillText(this.unit, w - pad.r - ctx.measureText(this.unit).width, 16); }
    this.series.forEach((s, i) => { if (this.hidden.has(i)) return;
      ctx.strokeStyle = s.color; ctx.lineWidth = 2;
      ctx.shadowColor = s.color; ctx.shadowBlur = 6;
      ctx.beginPath();
      s.points.forEach((p, j) => { const px = X(p[0]), py = Y(p[1]);
        if (px < pad.l - 2 || px > w + 2) return;
        j ? ctx.lineTo(px, py) : ctx.moveTo(px, py); });
      ctx.stroke(); ctx.shadowBlur = 0; });
    if (this.cursor !== null && this.cursor >= x0 && this.cursor <= x1) {
      const cx = X(this.cursor);
      ctx.strokeStyle = P.accent; ctx.globalAlpha = 0.85; ctx.lineWidth = 1.5;
      ctx.setLineDash([6, 4]);
      ctx.beginPath(); ctx.moveTo(cx, pad.t); ctx.lineTo(cx, h - pad.b); ctx.stroke();
      ctx.setLineDash([]); ctx.globalAlpha = 1;
      ctx.fillStyle = P.accent; ctx.font = '600 11px sans-serif';
      const lab = 't=' + this.cursor.toFixed(1);
      ctx.fillText(lab, Math.min(cx + 5, w - 60), pad.t + 12);
    }
    if (this.hoverX !== null) {
      const hx = pad.l + this.hoverX * (w - pad.l - pad.r);
      const xv = x0 + (hx - pad.l) / (w - pad.l - pad.r) * (x1 - x0);
      ctx.strokeStyle = 'rgba(226,230,245,.4)'; ctx.setLineDash([4, 4]);
      ctx.beginPath(); ctx.moveTo(hx, pad.t); ctx.lineTo(hx, h - pad.b); ctx.stroke();
      ctx.setLineDash([]);
      const lines = ['t = ' + this.tick(xv)];
      this.series.forEach((s, i) => { if (this.hidden.has(i)) return;
        let best = s.points[0], bd = Infinity;
        s.points.forEach(p => { const d = Math.abs(p[0] - xv); if (d < bd) { bd = d; best = p; } });
        lines.push(s.name + ' = ' + fmt(best[1], 3) + (s.unit ? ' ' + s.unit : ''));
        ctx.fillStyle = s.color;
        ctx.beginPath(); ctx.arc(X(best[0]), Y(best[1]), 3.5, 0, 7); ctx.fill(); });
      const tw = Math.max(...lines.map(l => ctx.measureText(l).width)) + 16;
      let tx = hx + 12; if (tx + tw > w) tx = hx - tw - 12;
      ctx.fillStyle = 'rgba(13,17,38,.92)'; ctx.strokeStyle = 'rgba(148,158,196,.4)';
      ctx.beginPath();
      if (ctx.roundRect) ctx.roundRect(tx, pad.t + 8, tw, 18 * lines.length + 10, 8);
      else ctx.rect(tx, pad.t + 8, tw, 18 * lines.length + 10);
      ctx.fill(); ctx.stroke();
      ctx.fillStyle = '#e2e6f5'; ctx.font = '12px sans-serif';
      lines.forEach((l, i) => ctx.fillText(l, tx + 8, pad.t + 26 + i * 18));
    }
  }
  exportPNG() {
    const a = document.createElement('a');
    a.download = 'tor_lab_' + (this.title || 'chart').replace(/[^\w\-]+/g, '_') + '.png';
    a.href = this.cv.toDataURL('image/png');
    a.click();
  }
  tick(v) { const a = Math.abs(v);
    if (a >= 1e6) return (v / 1e6).toFixed(1) + 'M';
    if (a >= 1e3) return (v / 1e3).toFixed(1) + 'k';
    if (a >= 100) return v.toFixed(0);
    if (a >= 10) return v.toFixed(1);
    if (a >= 1) return v.toFixed(2);
    return v.toFixed(3); }
}
function chartPanel(host, title, sub, names, unit) {
  const rows = ROWS;
  const has = c => rows.length && (c in rows[0]);
  // a series label is either a STR key (bilingual) or a literal symbol
  const lab = k => (STR[k] ? STR[k][LANG] : k);
  const seriesOf = names.filter(([c]) => has(c)).map(([c, nm, ci]) => ({
    name: lab(nm), unit: '', color: SERIES_COLORS[ci % SERIES_COLORS.length],
    points: rows.map(r => [r.t_s, r[c]]) }));
  const pan = el('div', 'panel', '<h2>' + esc(title) +
    (sub ? ' <span class="en">' + esc(sub) + '</span>' : '') + '</h2>');
  const cv = el('canvas', 'chart'); const wrap = el('div', 'chartwrap');
  const lg = el('div', 'legend');
  const tools = el('div', 'charttools');
  const bpng = el('button', '', t('dl_png'));
  bpng.onclick = () => ch.exportPNG();
  tools.appendChild(bpng);
  wrap.appendChild(cv); pan.appendChild(wrap); pan.appendChild(tools); pan.appendChild(lg);
  const ch = new LineChart(cv, title, unit); ch.legendHost = lg; ch.isTimeline = true;
  ch.setSeries(seriesOf);
  host.appendChild(pan);
  return pan;
}

/* ============================ timeline tab =============================== */
function renderTimeline() {
  const host = $('#tab-timeline'); host.innerHTML = '';
  Play.bars = Play.bars.filter(b => b.compact);  // drop stale full bars
  if (!ROWS.length) { host.appendChild(el('div', 'panel muted', esc(t('tl_empty')))); return; }
  // stat cards of the derived diagnostics
  const stat = (k, v, cls) => el('div', 'stat', '<div class="k">' + k + '</div><div class="v ' + cls + '">' + v + '</div>');
  const g = el('div', 'grid g3');
  const maxEnv = Math.max(...ROWS.map(r => r.envelope_r_50_m || 0));
  const uLast = ROWS[ROWS.length - 1].u_theta_max_ms;
  const dpMin = Math.min(...ROWS.map(r => r.delta_p_min_pa || 0));
  const gMax = Math.max(...ROWS.map(r => r.circulation_gamma_m2_s || 0));
  const sMean = ROWS.reduce((a, r) => a + (r.swirl_ratio || 0), 0) / ROWS.length;
  g.appendChild(stat('R_env(50%) max', fmt(maxEnv, 1) + t('unit_m'), 'acc'));
  g.appendChild(stat(t('st_umax'), fmt(uLast, 2) + t('unit_ms'), 'acc2'));
  g.appendChild(stat(t('s_dpmin'), fmt(dpMin, 1) + t('unit_pa'), 'acc'));
  g.appendChild(stat('Gamma_max', fmt(gMax, 0) + ' m\u00b2/s', 'acc2'));
  g.appendChild(stat('S (mean)', fmt(sMean, 3), 'acc'));
  g.appendChild(stat(t('st_ef'), String(ROWS[ROWS.length - 1].ef_label || '-'), 'acc2'));
  host.appendChild(g);

  const pb = el('div'); renderPlaybar(pb, false); host.appendChild(pb);

  chartPanel(host, t('ch_funnel_t'), t('ch_funnel_s'),
    [['envelope_r_05_m','R_env 5%H',0],['envelope_r_50_m','R_env 50%H',1],
     ['envelope_r_95_m','R_env 95%H',2],['funnel_r_50_m','R_fun 50%H',3],
     ['funnel_r_95_m','R_fun 95%H',4]], t('unit_m'));
  chartPanel(host, t('ch_core_t'), t('ch_core_s'),
    [['core_radius_diffusion_m','R_c(t)',0]], t('unit_m'));
  chartPanel(host, t('ch_prec_t'), t('ch_prec_s'),
    [['precession_phase_rad','s_prec',0],
     ['helix_phase_mid_rad','s_helix',1]], 'rad');
  chartPanel(host, t('ch_kelvin_t'), t('ch_kelvin_s'),
    [['kelvin_eta_mid_m','eta(H/2,t)',0]], t('unit_m'));
  chartPanel(host, t('ch_pump_t'), t('ch_pump_s'),
    [['pumping_w_mid_ms','w(H/2,t)',0],['axis_offset_mid_m','|A2(H/2,t)|',1]], t('unit_ms') + ', ' + t('unit_m'));
  chartPanel(host, t('ch_wind_t'), t('ch_wind_s'),
    [['u_theta_max_ms','u_theta max',0],['zeta_axis_ground_1_s','zeta(0)',1]], t('unit_ms') + ', 1/s');
  chartPanel(host, t('ch_circ_t'), t('ch_circ_s'),
    [['circulation_gamma_m2_s','Gamma',0],['swirl_ratio','S x100',1]], 'm\u00b2/s, -');
  chartPanel(host, t('ch_press_t'), t('ch_press_s'),
    [['delta_p_min_pa','s_dpmin',0],['ke_proxy_j_per_m_height','KE x1000',1]], t('unit_pa') + ', J/m');

  const pan = el('div', 'panel', '<h2>' + bi('raw_table') +
    ' <span class="en">(' + t('raw_first') + ')</span></h2>' +
    '<p class="sub">' + bi('raw_sub') + '</p>');
  const tb = el('tbody');
  ROWS.slice(0, 12).forEach(r => {
    tb.appendChild(el('tr', '', '<td class="num mono">' + r.t_s + '</td>' +
      '<td class="num mono">' + fmt(r.envelope_r_50_m) + '</td>' +
      '<td class="num mono">' + fmt(r.funnel_r_50_m) + '</td>' +
      '<td class="num mono">' + fmt(r.core_radius_diffusion_m) + '</td>' +
      '<td class="num mono">' + fmt(r.pumping_w_mid_ms) + '</td>' +
      '<td class="num mono">' + fmt(r.kelvin_eta_mid_m) + '</td>' +
      '<td class="num mono">' + fmt(r.delta_p_min_pa, 1) + '</td>' +
      '<td class="mono">' + esc(r.ef_label || '') + '</td>')); });
  const tblRaw = el('table'); tblRaw.appendChild(tb); pan.appendChild(tblRaw);
  pan.appendChild(el('div', 'hint', t('raw_hint')));
  const tools = el('div', 'toolbar');
  const b1 = el('button', 'lchip', t('dl_csv')); const b2 = el('button', 'lchip', t('dl_json'));
  b1.onclick = () => downloadRows('csv');
  b2.onclick = () => downloadRows('json');
  tools.appendChild(b1); tools.appendChild(b2);
  pan.appendChild(tools);
  host.appendChild(pan);
}
function downloadRows(kind) {
  let blob;
  if (kind === 'csv') {
    const cols = Object.keys(ROWS[0] || {});
    const csv = [cols.join(',')].concat(
      ROWS.map(r => cols.map(c => {
        const v = r[c]; return (typeof v === 'number') ? v : '"' + String(v).replace(/"/g, '""') + '"';
      }).join(','))).join('\n');
    blob = new Blob([csv], {type: 'text/csv'});
  } else {
    blob = new Blob([JSON.stringify({rows: ROWS, meta: D.timeline.meta}, null, 1)],
      {type: 'application/json'});
  }
  const a = document.createElement('a');
  a.href = URL.createObjectURL(blob);
  a.download = 'physics_timeline.' + kind;
  a.click();
  setTimeout(() => URL.revokeObjectURL(a.href), 4000);
}

/* ============================== checks =================================== */
function renderChecks() {
  const host = $('#tab-checks'); host.innerHTML = '';
  const pan = el('div', 'panel', '<h2>' + bi('checks_title') + '</h2>' +
    '<p class="sub">' + bi('checks_sub') + '</p>');
  const bar = el('div', 'toolbar');
  const inp = el('input'); inp.type = 'search'; inp.placeholder = t('search');
  const sel = el('select');
  sel.innerHTML = '<option value="all">' + esc(t('all')) + '</option>' +
    '<option value="ok">' + esc(t('only_ok')) + '</option>' +
    '<option value="fail">' + esc(t('only_fail')) + '</option>';
  const cnt = el('span', 'muted');
  bar.appendChild(inp); bar.appendChild(sel); bar.appendChild(cnt); pan.appendChild(bar);
  const tbl = el('table'); const tb = el('tbody'); tbl.appendChild(tb); pan.appendChild(tbl);
  const groups = D.unified.groups || [];
  const draw = () => {
    const q = inp.value.trim().toLowerCase(); const mode = sel.value;
    let shown = 0; tb.innerHTML = '';
    groups.forEach(g => {
      let headDone = false;
      g.checks.forEach(c => {
        const okStr = c.ok ? 'OK' : 'FAIL';
        if (mode !== 'all' && (mode === 'ok') !== !!c.ok) return;
        const hay = (g.name + ' ' + (c.letter||'') + ' ' + c.identity + ' ' + (c.solver||'')).toLowerCase();
        if (q && !hay.includes(q)) return;
        shown++;
        if (!headDone) { tb.appendChild(el('tr', '',
          '<td colspan="5" class="muted" style="padding-top:12px"><b>' + esc(g.name) + '</b> -- ' + esc(g.en) + '</td>'));
          headDone = true; }
        tb.appendChild(el('tr', '',
          '<td class="mono">' + esc(c.letter || '') + '</td>' +
          '<td>' + esc(c.identity) + '</td>' +
          '<td class="mono muted">' + esc(c.solver || '') + '</td>' +
          '<td class="num mono">' + (c.abs_error !== null && c.abs_error !== undefined ? Number(c.abs_error).toExponential(2) : 'n/a') + '</td>' +
          '<td class="' + (c.ok ? 'ok' : 'bad') + '">' + okStr + '</td>'));
      });
    });
    cnt.textContent = t('shown') + ': ' + shown;
  };
  inp.oninput = draw; sel.onchange = draw; draw();
  host.appendChild(pan);
}

/* ============================== benchmark ================================ */
function renderBenchmark() {
  const host = $('#tab-benchmark'); host.innerHTML = '';
  const bench = D.unified.benchmark;
  const pan = el('div', 'panel', '<h2>' + bi('bench_title') + '</h2>' +
    '<p class="sub">' + bi('bench_sub') + '</p>');
  const tbl = el('table');
  tbl.innerHTML = '<thead><tr><th>' + esc(t('quantity')) + '</th>' +
    '<th class="num">' + esc(t('observed')) + '</th>' +
    '<th class="num">' + esc(t('model')) + '</th>' +
    '<th class="num">' + esc(t('rel_err')) + '</th><th>' + esc(t('status')) + '</th></tr></thead>';
  const tb = el('tbody');
  bench.rows.forEach(r => {
    const num = v => (typeof v === 'number') ? v.toPrecision(8) : esc(String(v));
    tb.appendChild(el('tr', '', '<td>' + esc(r.quantity) + '</td>' +
      '<td class="num mono">' + num(r.observed) + '</td>' +
      '<td class="num mono">' + num(r.model) + '</td>' +
      '<td class="num mono">' + (r.rel_error === null ? 'n/a' : Number(r.rel_error).toExponential(2)) + '</td>' +
      '<td class="' + (r.ok ? 'ok' : 'bad') + '">' + (r.ok ? 'OK' : 'FAIL') + '</td>')); });
  tbl.appendChild(tb); pan.appendChild(tbl);
  pan.appendChild(el('div', 'hint', (bench.all_ok ? 'ALL OK (' : 'MISMATCHES (') + bench.rows.length + ')'));
  host.appendChild(pan);
}

/* ============================== telemetry ================================ */
function renderTelemetry() {
  const host = $('#tab-telemetry'); host.innerHTML = '';
  const T = D.telemetry || {};
  const stages = T.stages || [];
  const pan = el('div', 'panel', '<h2>' + bi('gantt_title') + '</h2>' +
    '<p class="sub">' + bi('gantt_sub') + '</p>');
  const g = el('div', 'gantt');
  if (!stages.length) return;
  const total = Math.max(...stages.map(s => s.t_start + s.dur), 0.001);
  stages.forEach(s => {
    const row = el('div', 'grow');
    row.appendChild(el('div', 'nm', esc(s.name)));
    const track = el('div', 'gtrack');
    const bar = el('div', 'gbar');
    bar.style.marginLeft = (s.t_start / total * 100).toFixed(2) + '%';
    bar.style.width = Math.max(s.dur / total * 100, 0.6).toFixed(2) + '%';
    bar.title = s.name + ': ' + s.dur.toFixed(2) + ' с';
    track.appendChild(bar); row.appendChild(track);
    row.appendChild(el('div', 'dur', s.dur.toFixed(2) + ' с'));
    g.appendChild(row);
  });
  pan.appendChild(g);
  pan.appendChild(el('div', 'hint', 'total: ' + T.total_wall_s.toFixed(2) + ' с'));
  host.appendChild(pan);

  const pan2 = el('div', 'panel', '<h2>' + bi('samples_title') + '</h2>' +
    '<p class="sub">' + bi('samples_sub') + '</p>');
  const cv = el('canvas', 'chart'); const wrap = el('div', 'chartwrap');
  const lg = el('div', 'legend');
  const tools = el('div', 'charttools');
  const bpng = el('button', '', t('dl_png'));
  const ch = new LineChart(cv, t('mem_cpu'), ''); ch.legendHost = lg; ch.isTimeline = false;
  bpng.onclick = () => ch.exportPNG();
  tools.appendChild(bpng);
  wrap.appendChild(cv); pan2.appendChild(wrap); pan2.appendChild(tools); pan2.appendChild(lg);
  ch.setSeries([
    { name: 'RSS', unit: t('unit_mb'), color: SERIES_COLORS[0],
      points: T.samples_1hz.map(s => [s.t_wall_s, s.rss_mb || 0]) },
    { name: 'CPU', unit: '', color: SERIES_COLORS[1],
      points: T.samples_1hz.map(s => [s.t_wall_s, s.cpu_frac || 0]) }]);
  host.appendChild(pan2);

  const pan3 = el('div', 'panel', '<h2>' + bi('counters_title') + '</h2>');
  const kv = el('div', 'kv');
  Object.entries(T.counters || {}).forEach(([k, v]) => {
    kv.appendChild(el('div', 'k', esc(k)));
    kv.appendChild(el('div', 'v', String(v)));
  });
  kv.appendChild(el('div', 'k', esc(t('samples'))));
  kv.appendChild(el('div', 'v', String(T.samples_1hz.length)));
  kv.appendChild(el('div', 'k', esc(t('events'))));
  kv.appendChild(el('div', 'v', String(T.events.length)));
  pan3.appendChild(kv);
  host.appendChild(pan3);
}

/* ============================== log ====================================== */
function renderLog() {
  const host = $('#tab-log'); host.innerHTML = '';
  const pan = el('div', 'panel', '<h2>' + bi('log_title') + '</h2>' +
    '<p class="sub">' + bi('log_sub') + '</p>');
  const bar = el('div', 'toolbar');
  const inp = el('input'); inp.type = 'search'; inp.placeholder = t('search');
  const cnt = el('span', 'muted');
  const copy = el('button', 'lchip', t('copy'));
  copy.onclick = () => {
    try { navigator.clipboard.writeText(D.log_text); copy.textContent = t('copied');
      setTimeout(() => { copy.textContent = t('copy'); }, 1500);
    } catch (e) {}
  };
  bar.appendChild(inp); bar.appendChild(copy); bar.appendChild(cnt); pan.appendChild(bar);
  const chips = el('div', 'toolbar');
  const FILTERS = [['all', t('chip_all'), null], ['ok', t('chip_ok'), 'ln-ok'],
    ['fail', t('chip_fail'), 'ln-bad'], ['warn', t('chip_warn'), 'ln-warn'],
    ['engine', t('chip_engine'), 'ln-engine']];
  let activeF = 'all';
  FILTERS.forEach(([id, label]) => {
    const c = el('button', 'lchip' + (id === 'all' ? ' on' : ''), label);
    c.onclick = () => { activeF = id;
      chips.querySelectorAll('.lchip').forEach(x => x.classList.remove('on'));
      c.classList.add('on'); draw(); };
    chips.appendChild(c);
  });
  pan.appendChild(chips);
  const pre = el('pre', 'log'); const lines = D.log_text.split('\n');
  const matchF = l => {
    if (activeF === 'all') return true;
    const low = l.toLowerCase();
    if (activeF === 'ok') return /\bok\b|all ok/.test(low);
    if (activeF === 'fail') return /fail|error|ошибка|traceback/.test(low);
    if (activeF === 'warn') return /warn|!|внимание|warning/.test(low);
    if (activeF === 'engine') return /engine|sculta|движок|glb|export/.test(low);
    return true;
  };
  const draw = () => {
    const q = inp.value.trim().toLowerCase();
    pre.innerHTML = '';
    let shown = 0;
    lines.forEach(l => {
      if (!matchF(l)) return;
      if (q && !l.toLowerCase().includes(q)) return;
      shown++;
      const span = document.createElement('span');
      if (q) { span.innerHTML = esc(l).split(new RegExp('(' + q.replace(/[.*+?^${}()|[\]\\]/g, '\\$&') + ')', 'ig'))
        .map(s => s.toLowerCase() === q ? '<span class="hit">' + s + '</span>' : s).join(''); }
      else { span.textContent = l; }
      if (activeF !== 'all') { const f = FILTERS.find(x => x[0] === activeF);
        if (f && f[2]) span.classList.add(f[2]); }
      pre.appendChild(span); pre.appendChild(document.createTextNode('\n'));
    });
    cnt.textContent = t('lines') + ': ' + shown + ' ' + t('of') + ' ' + lines.length;
    pre.scrollTop = 0;
  };
  inp.oninput = draw; draw(); pan.appendChild(pre);
  host.appendChild(pan);
}

/* ============================== files ==================================== */
function renderFiles() {
  const host = $('#tab-files'); host.innerHTML = '';
  const pan = el('div', 'panel', '<h2>' + bi('files_title') + '</h2>' +
    '<p class="sub">' + bi('files_sub') + '</p>');
  const tbl = el('table');
  tbl.innerHTML = '<thead><tr><th>' + esc(t('file')) + '</th>' +
    '<th class="num">' + esc(t('size')) + '</th>' +
    '<th>' + esc(t('sha')) + '</th><th></th></tr></thead>';
  const tb = el('tbody');
  const M = D.manifest || {};
  const shaOf = {};
  (M.files || []).forEach(f => { shaOf[f.path] = f.sha256; });
  D.files.forEach(f => {
    const sh = shaOf[f.path] || '';
    tb.appendChild(el('tr', '', '<td class="mono"><a href="' + esc(f.path) + '" download>' + esc(f.path) + '</a></td>' +
      '<td class="num muted">' + fmtBytes(f.size) + '</td>' +
      '<td class="mono muted" title="' + esc(sh) + '">' + esc(sh.slice(0, 12) || '-') + '</td>' +
      '<td class="muted">' + esc(f.note || '') + '</td>')); });
  tbl.appendChild(tb); pan.appendChild(tbl);
  host.appendChild(pan);

  if (D.data_dictionary && D.data_dictionary.length) {
    const pan2 = el('div', 'panel', '<h2>' + bi('dict_title') + '</h2>' +
      '<p class="sub">' + bi('dict_sub') + '</p>');
    const t2 = el('table');
    t2.innerHTML = '<thead><tr><th>' + esc(t('column')) + '</th>' +
      '<th>' + esc(LANG === 'ru' ? 'описание' : 'description (ru)') + '</th>' +
      '<th>' + esc(LANG === 'en' ? 'definition' : 'определение (en)') + '</th>' +
      '<th>' + esc(t('unit')) + '</th></tr></thead>';
    const tb2 = el('tbody');
    D.data_dictionary.forEach(d => {
      tb2.appendChild(el('tr', '', '<td class="mono">' + esc(d.column) + '</td>' +
        '<td>' + esc(d.ru) + '</td><td>' + esc(d.en) + '</td>' +
        '<td class="mono muted">' + esc(d.unit) + '</td>')); });
    t2.appendChild(tb2); pan2.appendChild(t2);
    host.appendChild(pan2);
  }
}

/* ============================== sweep ==================================== */
function renderSweep() {
  const host = $('#tab-sweep'); host.innerHTML = '';
  if (!D.sweep) {
    host.appendChild(el('div', 'panel muted', esc(t('sweep_none'))));
    return;
  }
  const sw = D.sweep;
  const pan = el('div', 'panel', '<h2>' + bi('sweep_title') + '</h2>' +
    '<p class="sub">' + bi('sweep_sub') + ' -- <b>' + esc(sw.knob) + '</b></p>');
  const tbl = el('table');
  tbl.innerHTML = '<thead><tr><th>' + esc(t('value')) + '</th><th class="num">r_c(0), m</th>' +
    '<th class="num">u_max, m/s</th><th class="num">zeta, 1/s</th>' +
    '<th class="num">' + esc(t('sw_funnel')) + '</th><th class="num">' + esc(t('sw_env')) + '</th>' +
    '<th class="num">' + esc(t('point_ms')) + '</th></tr></thead>';
  const tb = el('tbody');
  sw.points.forEach(p => {
    const m = p.metrics;
    tb.appendChild(el('tr', '', '<td class="mono"><b>' + esc(String(p.value)) + '</b></td>' +
      '<td class="num mono">' + fmt(m.rc_ground_m, 3) + '</td>' +
      '<td class="num mono">' + fmt(m.u_max_ms, 3) + '</td>' +
      '<td class="num mono">' + fmt(m.zeta_axis_1_s, 3) + '</td>' +
      '<td class="num mono">' + fmt(m.funnel_max_m, 2) + '</td>' +
      '<td class="num mono">' + fmt(m.envelope_top_m, 2) + '</td>' +
      '<td class="num muted">' + fmt(m.eval_ms, 1) + '</td>')); });
  tbl.appendChild(tb); pan.appendChild(tbl);
  // u_max vs value bar chart (canvas)
  const cv = el('canvas', 'chart'); cv.style.height = '240px';
  pan.appendChild(el('h3', '', 'u_max(' + esc(sw.knob) + ')'));
  pan.appendChild(cv);
  pan.appendChild(el('div', 'hint', esc(sw.note)));
  host.appendChild(pan);
  const vals = sw.points.map(p => p.metrics.u_max_ms);
  requestAnimationFrame(() => drawBars(cv, sw.points.map(p => String(p.value)), vals));
}
function drawBars(canvas, labels, values) {
  const ctx = canvas.getContext('2d');
  const w = canvas.clientWidth || 800, h = canvas.clientHeight || 240;
  const dpr = Math.min(window.devicePixelRatio || 1, 2);
  canvas.width = w * dpr; canvas.height = h * dpr;
  ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
  ctx.clearRect(0, 0, w, h);
  const P = pal();
  if (!values.length) return;
  const pad = {l: 46, r: 14, t: 20, b: 34};
  const y0 = Math.min(...values), y1 = Math.max(...values);
  const span = (y1 - y0) || 1;
  const bw = (w - pad.l - pad.r) / values.length;
  values.forEach((v, i) => {
    const bh = (v - y0) / span * (h - pad.t - pad.b) * 0.92 + 4;
    const x = pad.l + i * bw + bw * 0.15;
    const bwid = bw * 0.7;
    const grd = ctx.createLinearGradient(0, h - pad.b - bh, 0, h - pad.b);
    grd.addColorStop(0, SERIES_COLORS[1]); grd.addColorStop(1, SERIES_COLORS[0]);
    ctx.fillStyle = grd;
    ctx.beginPath();
    if (ctx.roundRect) ctx.roundRect(x, h - pad.b - bh, bwid, bh, 5); else ctx.rect(x, h - pad.b - bh, bwid, bh);
    ctx.fill();
    ctx.fillStyle = P.text; ctx.font = '11px sans-serif';
    ctx.fillText(labels[i], x + bwid / 2 - ctx.measureText(labels[i]).width / 2, h - pad.b + 16);
    ctx.fillText(fmt(v, 2), x + bwid / 2 - ctx.measureText(fmt(v, 2)).width / 2, h - pad.b - bh - 4);
  });
  ctx.strokeStyle = 'rgba(148,158,196,.25)';
  ctx.beginPath(); ctx.moveTo(pad.l, h - pad.b); ctx.lineTo(w - pad.r, h - pad.b); ctx.stroke();
  ctx.fillStyle = P.muted; ctx.font = '600 12px sans-serif';
  ctx.fillText('u_max' + t('unit_ms'), 6, pad.t + 2);
}

/* ============================== engines ================================== */
function renderEngines() {
  const host = $('#tab-engines'); if (!host) return; host.innerHTML = '';
  const E = D.engines;
  if (!E || !E.engines || !E.engines.length) {
    host.appendChild(el('div', 'panel muted', esc(t('eng_none'))));
    return;
  }
  const pan = el('div', 'panel', '<h2>' + bi('eng_title') + '</h2>' +
    '<p class="sub">' + bi('eng_sub') + '</p>');
  // method list (bilingual: current language is primary)
  const dl = el('div', 'deco');
  E.engines.forEach(p => dl.appendChild(el('div', 'item',
    '<b>' + esc(p.engine) + '</b> -- ' + esc(LANG === 'ru' ? p.method_ru : p.method_en))));
  pan.appendChild(dl);
  host.appendChild(pan);

  // u_max(t) and r_core(t) across engines
  const mkChart = (title, key, unit) => {
    const pp = el('div', 'panel', '<h2>' + esc(title) + '</h2>');
    const cv = el('canvas', 'chart'); const wrap = el('div', 'chartwrap');
    const lg = el('div', 'legend');
    const tools = el('div', 'charttools');
    const bpng = el('button', '', t('dl_png'));
    wrap.appendChild(cv); pp.appendChild(wrap); pp.appendChild(tools); pp.appendChild(lg);
    const ch = new LineChart(cv, title, unit); ch.legendHost = lg; ch.isTimeline = true;
    ch.setSeries(E.engines.map((p, i) => ({
      name: p.engine, unit: '', color: SERIES_COLORS[i % SERIES_COLORS.length],
      points: p.series.t_s.map((tt, j) => [tt, p.series[key][j]]) })));
    bpng.onclick = () => ch.exportPNG();
    tools.appendChild(bpng);
    host.appendChild(pp);
  };
  mkChart(t('eng_umax'), 'u_max_ms', t('unit_ms'));
  mkChart(t('eng_rcore'), 'r_core_m', t('unit_m'));

  // core law vs spectral peak radius
  const spec = E.engines.find(p => p.engine === 'spectral');
  const meta = E.meta || {};
  const rc0 = meta.rc0_m || 35.0, nu = meta.nu_m2_s || 1.0;
  if (spec) {
    const pp = el('div', 'panel', '<h2>' + bi('eng_law') + '</h2>' +
      '<p class="sub">' + bi('eng_law_s') + '</p>');
    const cv = el('canvas', 'chart'); const wrap = el('div', 'chartwrap');
    const lg = el('div', 'legend');
    wrap.appendChild(cv); pp.appendChild(wrap); pp.appendChild(lg);
    const ch = new LineChart(cv, t('eng_law'), t('unit_m')); ch.legendHost = lg; ch.isTimeline = true;
    const lawPts = spec.series.t_s.map(tt => [tt, Math.sqrt(rc0 * rc0 + 4.0 * nu * tt)]);
    ch.setSeries([
      { name: 'R_c law', unit: '', color: SERIES_COLORS[0], points: lawPts },
      { name: 'spectral', unit: '', color: SERIES_COLORS[1],
        points: spec.series.t_s.map((tt, j) => [tt, spec.series.r_core_m[j]]) }]);
    host.appendChild(pp);
  }

  // consensus table
  const panC = el('div', 'panel', '<h2>' + bi('eng_consensus') + '</h2>');
  const tbl = el('table');
  tbl.innerHTML = '<thead><tr><th>' + t('eng_method').toUpperCase() + ' / engine</th>' +
    '<th class="num">u_max final' + esc(t('unit_ms')) + '</th>' +
    '<th class="num">r_core final' + esc(t('unit_m')) + '</th></tr></thead>';
  const tb = el('tbody');
  const C = E.consensus || {};
  (C.u_max_final_ms || []).forEach((um, i) => {
    const p = E.engines[i];
    tb.appendChild(el('tr', '', '<td class="mono"><b>' + esc(p.engine) + '</b> <span class="muted">-- ' +
      esc(LANG === 'ru' ? p.method_ru : p.method_en) + '</span></td>' +
      '<td class="num mono">' + fmt(um, 3) + '</td>' +
      '<td class="num mono">' + fmt((C.r_core_final_m || [])[i], 3) + '</td>')); });
  tbl.appendChild(tb); panC.appendChild(tbl);
  if (C.core_law_rc_m) panC.appendChild(el('div', 'hint',
    t('eng_core_law') + ': R_c(t) = ' + fmt(C.core_law_rc_m, 3) + t('unit_m') +
    ' · ' + t('eng_ratio') + ' = ' + fmt(C.spectral_core_law_ratio, 4)));
  host.appendChild(panC);
}

/* ============================ page theme ================================= */
const PAGE_THEMES = window.TOR_THEMES || {};
const THEME_ORDER = ['storm', 'midnight', 'paper'];
function applyPageTheme(name) {
  const palJ = PAGE_THEMES[name];
  if (!palJ) return;
  Object.entries(palJ).forEach(([k, v]) =>
    document.documentElement.style.setProperty('--c-' + k, v));
  document.body.dataset.pageTheme = name;
  try { localStorage.setItem('torLabTheme', name); } catch (e) {}
  _palCache = {};
  CHARTS.forEach(c => c.draw());
}
function currentPageTheme() {
  let th = null;
  try { th = localStorage.getItem('torLabTheme'); } catch (e) {}
  return THEME_ORDER.includes(th) ? th : (D.config.theme in PAGE_THEMES ? D.config.theme : 'storm');
}

/* ============================== ambience ================================= */
function ambience() {
  if (REDUCED) return;
  const flash = $('#flash');
  (function bolt() {
    setTimeout(() => {
      flash.style.opacity = 0.45 + RNG() * 0.5;
      setTimeout(() => { flash.style.opacity = 0; }, 120 + RNG() * 160);
      setTimeout(() => { flash.style.opacity = 0.3 + RNG() * 0.3;
        setTimeout(() => { flash.style.opacity = 0; }, 90); }, 180 + RNG() * 120);
      bolt();
    }, 5000 + RNG() * 9000);
  })();
}

/* ============================== top buttons ============================== */
function topButtons() {
  const tb = $('#topbtns');
  tb.innerHTML = '';
  const bTheme = el('button', '', '✦ theme / тема');
  bTheme.setAttribute('aria-label', 'switch page theme');
  let cur = currentPageTheme();
  const labelTheme = () => { bTheme.textContent = '✦ ' + cur; };
  bTheme.onclick = () => {
    cur = THEME_ORDER[(THEME_ORDER.indexOf(cur) + 1) % THEME_ORDER.length];
    applyPageTheme(cur); labelTheme();
  };
  const bLang = el('button', '', LANG === 'ru' ? 'RU → EN' : 'EN → RU');
  bLang.setAttribute('aria-label', 'switch language');
  bLang.onclick = () => {
    LANG = LANG === 'ru' ? 'en' : 'ru';
    try { localStorage.setItem('torLabLang', LANG); } catch (e) {}
    bLang.textContent = LANG === 'ru' ? 'RU → EN' : 'EN → RU';
    renderAll();
  };
  const bPrint = el('button', '', '⎙');
  bPrint.setAttribute('aria-label', 'print report');
  bPrint.onclick = () => window.print();
  tb.appendChild(bTheme); tb.appendChild(bLang); tb.appendChild(bPrint);
  bTheme.textContent = '✦ ' + cur;
}

/* ============================== boot ===================================== */
function fillStatic() {
  const vT = $('#v3d-title'); if (vT) vT.innerHTML = bi('v3d');
  const vS = $('#v3d-sub'); if (vS) vS.innerHTML = bi('v3d_sub');
  const ft = $('#footertext'); if (ft) ft.textContent = t('footer');
  const pbHost = $('#playbar-scenes');
  if (pbHost && !pbHost.dataset.built) {
    renderPlaybar(pbHost, true);
    pbHost.dataset.built = '1';
  }
}
function renderAll() {
  CHARTS.length = 0;  // charts are rebuilt on every (re)render
  renderHeader(); renderTabs(); renderOverview(); renderTimeline();
  renderChecks(); renderBenchmark(); renderTelemetry(); renderLog();
  renderFiles(); renderSweep(); renderEngines();
  sceneButtons(); topButtons();
  fillStatic();
  if (V) renderSceneTabs();
  document.documentElement.lang = LANG;
}
document.addEventListener('DOMContentLoaded', () => {
  try {
    applyPageTheme(currentPageTheme());
    renderAll();
    Play.subscribe((row, tt) => {
      CHARTS.forEach(c => { if (c.isTimeline) c.setCursor(tt); });
      if (V) V.applyTime(row, tt);
    });
    Play.initLoop();
    Play.emit();
    ambience();
    document.addEventListener('keydown', e => {
      if (e.target.tagName === 'INPUT' || e.target.tagName === 'SELECT' ||
          e.target.tagName === 'TEXTAREA') return;
      if (e.code === 'Space') { e.preventDefault(); Play.toggle(); }
      else if (e.key === 'ArrowRight') Play.setT(Play.t + 1);
      else if (e.key === 'ArrowLeft') Play.setT(Play.t - 1);
    });
  } catch (err) {
    const host = $('#summary');
    if (host) host.innerHTML = '<div class="panel bad"><h2>' + esc(t('payload_err')) +
      '</h2><p class="mono">' + esc(String(err && err.message || err)) + '</p></div>';
    if (window.console) console.error(err);
  }
});

"""


# ---------------------------------------------------------------------------
# 5. HTML skeleton
# ---------------------------------------------------------------------------

_SKELETON = r"""
<!DOCTYPE html>
<html lang="ru">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Tor - LAB - отчёт прогона</title>
<style>
__CSS_VARS__
__CSS__
</style>
</head>
<body>
<div id="skybg"></div><div id="flash"></div>
<a class="skip" href="#nav">к содержанию / skip to nav</a>
<div class="wrap">
  <div style="position:relative">
    <pre class="banner-pre" id="bannerpre"></pre>
    <div class="topbtns" id="topbtns"></div>
  </div>
  <div class="brandline">
    <div class="brandname" id="brandname"></div>
    <div class="brandtag" id="brandtag"></div>
  </div>
  <div class="chips" id="chips"></div>
  <div class="grid g3" id="summary" style="margin-top:14px"></div>
  <nav id="nav" role="tablist" aria-label="report sections"></nav>
  <section class="card" id="tab-overview"></section>
  <section class="card" id="tab-scenes">
    <div class="panel">
      <h2 id="v3d-title"></h2>
      <p class="sub" id="v3d-sub"></p>
      <div class="scenetabs" id="scenetabs"></div>
      <div id="playbar-scenes"></div>
      <div id="viewer-wrap">
        <div id="viewer-hud" id2="hud"></div>
        <div id="viewer-fps"><b>0</b> FPS</div>
      </div>
      <div class="toolbar" style="margin-top:10px">
        <label class="tog on" id="btn-autorot"><input type="checkbox" checked style="accent-color:var(--c-accent)"> автовращение / auto-rotate</label>
        <label class="tog" id="btn-wire"><input type="checkbox" style="accent-color:var(--c-accent)"> сетка рёбер / wireframe</label>
        <label class="tog" id="btn-hq"><input type="checkbox" checked style="accent-color:var(--c-accent)"> HQ</label>
        <label class="tog" id="btn-reset">сброс вида / reset</label>
        <label class="tog" id="btn-full">во весь экран / fullscreen</label>
      </div>
      <div class="camtabs" id="camtabs">
        <button data-cam="overview">Обзор / Overview</button>
        <button data-cam="top">Сверху / Top</button>
        <button data-cam="chaser">Охотник / Chaser</button>
        <button data-cam="inside">Внутри / Inside</button>
      </div>
      <div id="scene-hud" style="margin-top:10px"></div>
      <div id="scene-meta" style="margin-top:14px"></div>
      <div id="scene-media"></div>
    </div>
  </section>
  <section class="card" id="tab-timeline"></section>
  <section class="card" id="tab-checks"></section>
  <section class="card" id="tab-benchmark"></section>
  <section class="card" id="tab-telemetry"></section>
  <section class="card" id="tab-log"></section>
  <section class="card" id="tab-files"></section>
  <section class="card" id="tab-sweep"></section>
  <section class="card" id="tab-engines"></section>
  <footer>
    <span class="brand">Tor - \U0001F9EA LAB \U0001F9EB</span> -- <span id="footertext"></span>
    <div class="hint no-print">payload: zlib+base64 <span id="compressed-mark">__COMPRESSED__</span> · three.js r128 · pako inflate · 3D · playback · i18n · seed</div>
  </footer>
</div>
__PAYLOAD__
<script>window.TOR_THEMES = __THEMES_JSON__;</script>
__THREE__
__GLTF__
__ORBIT__
__PAKO__
<script>
__APP__
</script>
</body>
</html>

"""

_BANNER_HTML = r"""████████╗ ██████╗ ██████╗     ██╗      █████╗ ██████╗
╚══██╔══╝██╔═══██╗██╔══██╗    ██║     ██╔══██╗██╔══██╗
   ██║   ██║   ██║██████╔╝    ██║     ███████║██████╔╝
   ██║   ██║   ██║██╔══██╗    ██║     ██╔══██║██╔══██╗
   ██║   ╚██████╔╝██║  ██║    ███████╗██║  ██║██████╔╝
   ╚═╝    ╚═════╝ ╚═╝  ╚═╝    ╚══════╝╚═╝  ╚═╝╚═════╝ """


def _encode_payload(data: Dict[str, Any]) -> tuple:
    """Return (payload_block, compressed) for embedding into the skeleton.

    With the pako asset present the JSON is zlib-compressed and packed as
    ``window.LAB_Z`` base64; otherwise a plain ``window.LAB_DATA`` object
    is embedded (the ``</`` sequences are always escaped).

    ~RU~
    Вернуть (блок_полезной_нагрузки, сжат_ли) для встраивания в скелет.
    При наличии ассета pako JSON сжимается zlib-ом и пакуется как
    ``window.LAB_Z`` в base64; иначе встраивается чистый объект
    ``window.LAB_DATA`` (последовательности ``</`` экранируются всегда).
    """
    js = _load_js_assets()
    payload = json.dumps(_jsonable(data), ensure_ascii=True, default=str)
    payload = payload.replace("</", "<\\/")  # safe embedding in <script>
    if js.get("pako"):
        raw = zlib.compress(payload.encode("utf-8"), 9)
        b64 = base64.b64encode(raw).decode("ascii")
        return f'<script>window.LAB_Z="{b64}";</script>', True
    return f"<script>window.LAB_DATA={payload};</script>", False


def build_report_html(data: Dict[str, Any]) -> str:
    """Compose the final self-contained index.html string.

    Glues together the CSS variables of the run theme, the stylesheet, the
    HTML skeleton with the block-letter banner, the compressed payload and
    the embedded three.js stack + app code.

    ~RU~
    Собрать финальную строку автономного index.html: склеивает CSS-переменные
    темы прогона, стили, HTML-скелет с блочным баннером, сжатую полезную
    нагрузку и встроенный стек three.js + код приложения.
    """
    js = _load_js_assets()
    payload_block, compressed = _encode_payload(data)
    themes_json = json.dumps({name: t["html"] for name, t in lab_theme.THEMES.items()
                              if name in ("storm", "midnight", "paper")})
    out = _SKELETON
    out = out.replace("__CSS_VARS__", _css_vars(str(data.get("config", {}).get("theme", "storm"))))
    out = out.replace("__CSS__", _CSS)
    out = out.replace("__PAYLOAD__", payload_block)
    out = out.replace("__THREE__", js["three"])
    out = out.replace("__GLTF__", js["gltf"])
    out = out.replace("__ORBIT__", js["orbit"])
    out = out.replace("__PAKO__", js.get("pako", ""))
    out = out.replace("__THEMES_JSON__", themes_json)
    out = out.replace("__APP__", _APP_JS)
    out = out.replace("\\U0001F9EA", "\U0001f9ea").replace("\\U0001F9EB", "\U0001f9eb")
    # banner into the pre block (id-based injection keeps the skeleton tidy)
    out = out.replace('<pre class="banner-pre" id="bannerpre"></pre>',
                      '<pre class="banner-pre" id="bannerpre">' +
                      _html.escape(_BANNER_HTML) + "</pre>")
    out = out.replace("__COMPRESSED__", "yes" if compressed else "no")
    return out
