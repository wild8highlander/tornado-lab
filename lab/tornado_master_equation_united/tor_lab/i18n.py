# -*- coding: utf-8 -*-
"""Bilingual (EN/RU) documentation engine of Tor - LAB.

Every docstring of the shell is written in TWO languages inside one string:
the English text comes first, then a line that contains only ``~RU~``,
then the Russian mirror::

    def example():
        \"\"\"Compute the envelope radius of the funnel.

        The radius follows the letter T2 of the master operator.

        ~RU~
        Вычислить радиус огибающей воронки.

        Радиус следует букве T2 мастер-оператора.
        \"\"\"

The language switcher rewrites ``__doc__`` attributes at runtime, so the
standard ``help()``, ``pydoc`` and the ``--docs`` CLI command all show ONE
language of choice (or both). Three display languages are supported:

* ``ru``   -- Russian text (fallback: English when ``~RU~`` part is absent);
* ``en``   -- English text (fallback: Russian);
* ``both`` -- the full bilingual docstring (the default).

Switch the language in any of four ways:

* environment variable ``TOR_LANG=ru|en|both`` (checked at first use);
* CLI flag ``python tor_lab_cli.py --lang ru``;
* interactive menu page "Язык / Language" (persisted in the session settings);
* programmatically ``import tor_lab; tor_lab.set_language("en")``.

Zero dependencies, no global state beyond the current language string.
"""
from __future__ import annotations

import inspect
import os
import re
import weakref
from typing import Any, Dict, List, Optional, Tuple

__all__ = ["LANGS", "RU_MARKER", "DEFAULT_LANG", "set_language", "get_language",
           "split_doc", "localized_doc", "doc", "t", "localize_module",
           "localize_all", "signature", "help_obj", "format_docs"]

#: Languages the switcher understands.
LANGS: Tuple[str, ...] = ("ru", "en", "both")
#: Marker line that separates the English part of a docstring from Russian.
RU_MARKER: str = "~RU~"
#: Language used when TOR_LANG is not set and nothing was chosen yet.
DEFAULT_LANG = "both"

_LANG: Optional[str] = None

# original bilingual docstrings, kept so re-localization never loses text
_ORIGINALS: "weakref.WeakKeyDictionary[Any, str]" = weakref.WeakKeyDictionary()

_RU_SPLIT = re.compile(r"^\s*" + re.escape(RU_MARKER) + r"\s*$", re.M)


def normalize(lang: Any) -> str:
    """Normalize any user-supplied language choice to one of LANGS.

    Accepts ``ru``/``ru_RU``/``russian`` -> ``ru``, ``en``/``en_US`` ->
    ``en``, ``both``/``all``/``bi`` -> ``both``; anything else raises
    ``ValueError`` with the list of allowed values.

    ~RU~
    Нормализовать выбор языка к одному из значений LANGS: ``ru``, ``en`` или
    ``both``; неизвестное значение даёт ``ValueError`` со списком вариантов.
    """
    s = str(lang).strip().lower()
    if s.startswith("ru"):
        return "ru"
    if s.startswith("en"):
        return "en"
    if s in ("both", "all", "bi", "bilingual", "два"):
        return "both"
    raise ValueError(f"язык / language: ожидался один из {LANGS}, получено {lang!r}")


def set_language(lang: Any) -> str:
    """Switch the display language and re-localize every loaded module.

    Returns the normalized language. All ``__doc__`` attributes of the
    already-imported ``tor_lab`` modules are rewritten in place, so plain
    ``help(tor_lab.theme.print_banner)`` immediately shows the chosen
    language.

    ~RU~
    Переключить язык отображения и пере-локализовать все загруженные модули
    ``tor_lab``: ``__doc__`` переписываются на месте, поэтому обычный
    ``help(...)`` сразу показывает выбранный язык.
    """
    global _LANG
    _LANG = normalize(lang)
    localize_all()
    return _LANG


def get_language() -> str:
    """Return the current display language (``ru``, ``en`` or ``both``).

    On the first call the value comes from the ``TOR_LANG`` environment
    variable; invalid values silently fall back to ``both``.

    ~RU~
    Вернуть текущий язык отображения; при первом вызове значение берётся из
    переменной окружения ``TOR_LANG``, неверное значение -> ``both``.
    """
    global _LANG
    if _LANG is None:
        raw = os.environ.get("TOR_LANG", DEFAULT_LANG)
        try:
            _LANG = normalize(raw)
        except ValueError:
            _LANG = DEFAULT_LANG
    return _LANG


def split_doc(text: Optional[str]) -> Tuple[str, str]:
    """Split a bilingual docstring into ``(english, russian)`` parts.

    The split point is the line containing only ``~RU~``. A docstring
    without the marker is returned as ``(text, "")`` -- the Russian part
    falls back to the English one downstream.

    ~RU~
    Разделить двуязычный докстринг на ``(english, russian)``: границей
    служит строка с одним только ``~RU~``; без маркера русская часть
    считается пустой.
    """
    if not text:
        return "", ""
    if RU_MARKER not in text:
        return text.strip(), ""
    en, ru = _RU_SPLIT.split(text, maxsplit=1)
    return en.strip(), ru.strip()


def localized_doc(text: Optional[str], lang: Optional[str] = None) -> str:
    """Render one bilingual docstring in the requested language.

    ``both`` returns the full bilingual text with the ``~RU~`` marker kept,
    ``ru``/``en`` return the corresponding part with a fallback to the
    other language when the marker is missing.

    ~RU~
    Показать докстринг на выбранном языке: ``both`` возвращает полный
    двуязычный текст, ``ru``/``en`` -- соответствующую часть (при
    отсутствии маркера берётся другая часть).
    """
    lang = lang or get_language()
    en, ru = split_doc(text)
    if lang == "ru":
        return ru or en
    if lang == "en":
        return en or ru
    if not ru:
        return en
    return f"{en}\n{RU_MARKER}\n{ru}"


def _original_doc(obj: Any) -> str:
    """The untouched bilingual docstring of ``obj`` (cached by reference)."""
    cached = _ORIGINALS.get(obj)
    if cached is not None:
        return cached
    current = getattr(obj, "__doc__", None) or ""
    if RU_MARKER in current:
        _ORIGINALS[obj] = current
        return current
    return current


def doc(obj: Any, lang: Optional[str] = None) -> str:
    """Localized docstring of any module, class or function.

    ~RU~
    Локализованный докстринг любого модуля, класса или функции.
    """
    return localized_doc(_original_doc(obj), lang)


def t(en: str, ru: str, lang: Optional[str] = None) -> str:
    """Pick one of two inline UI strings by the current language.

    ``both`` renders ``"{ru} / {en}"`` (the historical Tor - LAB look),
    ``ru`` returns the Russian string, ``en`` the English one.

    ~RU~
    Выбрать одну из двух строк интерфейса по текущему языку: ``both``
    даёт ``"{ru} / {en}"``, ``ru`` -- русскую, ``en`` -- английскую.
    """
    lang = lang or get_language()
    if lang == "ru":
        return ru
    if lang == "en":
        return en
    return f"{ru} / {en}" if ru != en else ru


# ---------------------------------------------------------------------------
# module localization
# ---------------------------------------------------------------------------

def _member_objects(module: Any) -> List[Any]:
    """Objects defined in ``module`` that carry their own docstrings."""
    out: List[Any] = []
    mod_name = getattr(module, "__name__", "")
    for name, obj in list(vars(module).items()):
        if name.startswith("__") and name not in ("__init__",):
            continue
        kind = type(obj).__name__
        if kind in ("function", "builtin_function_or_method", "method"):
            if getattr(obj, "__module__", mod_name) == mod_name:
                out.append(obj)
        elif isinstance(obj, type):
            if getattr(obj, "__module__", mod_name) == mod_name:
                out.append(obj)
                for mname, mobj in list(vars(obj).items()):
                    if mname.startswith("__"):
                        continue
                    mkind = type(mobj).__name__
                    if mkind in ("function", "builtin_function_or_method",
                                 "method", "staticmethod", "classmethod"):
                        out.append(mobj)
                    elif isinstance(mobj, type):
                        out.append(mobj)
    return out


def localize_module(module: Any) -> int:
    """Rewrite ``__doc__`` of a module and its members in the active language.

    Only objects *defined* in the module are touched (``__module__`` check),
    so imported helpers keep their original docstrings. Returns the number
    of docstrings rewritten.

    ~RU~
    Переписать ``__doc__`` модуля и его членов на активный язык. Затрагиваются
    только объекты, определённые в самом модуле (проверка ``__module__``);
    возвращается число переписанных докстрингов.
    """
    n = 0
    module_doc = getattr(module, "__doc__", None)
    if module_doc:
        setattr(module, "__doc__", localized_doc(_original_doc(module)))
        n += 1
    for obj in _member_objects(module):
        original = _original_doc(obj)
        if not original:
            continue
        try:
            setattr(obj, "__doc__", localized_doc(original))
        except (AttributeError, TypeError):
            continue
        n += 1
    return n


def localize_all() -> int:
    """Localize every already-imported ``tor_lab`` submodule.

    Modules that are not imported yet are skipped -- they localize
    themselves through the next ``set_language`` call (or show the source
    bilingual text verbatim, which is still correct).

    ~RU~
    Локализовать все уже импортированные подмодули ``tor_lab``; ещё не
    импортированные пропускаются до следующего вызова ``set_language``.
    """
    import sys
    import tor_lab
    n = localize_module(tor_lab)
    for name in ("theme", "i18n", "ui", "menu", "runner", "telemetry",
                 "configs", "diagnostics", "sweep", "manifest", "sparkline",
                 "errors", "scenes_ext", "engines_ext", "report"):
        mod = sys.modules.get(f"tor_lab.{name}")
        if mod is not None:
            n += localize_module(mod)
    cli = sys.modules.get("tor_lab_cli")
    if cli is not None:
        n += localize_module(cli)
    return n


# ---------------------------------------------------------------------------
# help rendering (used by --docs and the menu docs page)
# ---------------------------------------------------------------------------

def signature(obj: Any) -> str:
    """Compact one-line signature of a callable (without ``self``).

    ~RU~
    Компактная однострочная сигнатура вызываемого объекта (без ``self``).
    """
    try:
        sig = inspect.signature(obj)
        params = list(sig.parameters.values())
        if params and params[0].name in ("self", "cls"):
            params = params[1:]
        parts = []
        for p in params:
            if p.default is inspect.Parameter.empty:
                parts.append(p.name)
            elif p.kind in (inspect.Parameter.VAR_POSITIONAL,):
                parts.append("*" + p.name)
            elif p.kind in (inspect.Parameter.VAR_KEYWORD,):
                parts.append("**" + p.name)
            else:
                parts.append(f"{p.name}={p.default!r}")
        return f"({', '.join(parts)})"
    except (TypeError, ValueError):
        return ""


def help_obj(obj: Any, lang: Optional[str] = None) -> str:
    """A compact help page for one object in the chosen language.

    For classes the first-line docstrings of public methods are appended,
    so a class help page doubles as a mini reference.

    ~RU~
    Компактная справка по объекту на выбранном языке; для классов
    добавляются первые строки докстрингов публичных методов.
    """
    lang = lang or get_language()
    name = getattr(obj, "__name__", None) or getattr(obj, "__qualname__", "") \
        or type(obj).__name__
    qual = getattr(obj, "__module__", "")
    full = f"{qual}.{name}" if qual and qual != "builtins" else name
    lines = [full + signature(obj)]
    text = doc(obj, lang)
    if text:
        lines.append("")
        lines.append(text)
    if isinstance(obj, type):
        methods = []
        for mname, mobj in vars(obj).items():
            if mname.startswith("_"):
                continue
            if type(mobj).__name__ in ("function", "staticmethod", "classmethod"):
                first = doc(mobj, lang).splitlines()[0] if doc(mobj, lang) else ""
                methods.append((mname, first, mobj))
        if methods:
            lines.append("")
            header = t("Methods:", "Methods / Методы:") if lang == "both" \
                else ("Методы:" if lang == "ru" else "Methods:")
            lines.append(header)
            for mname, first, mobj in methods:
                lines.append(f"  {mname}{signature(mobj)} -- {first}")
    return "\n".join(lines)


def format_docs(target: str = "", lang: Optional[str] = None) -> str:
    """Render the ``--docs`` view: a module index or one object's help.

    ``target`` accepts ``""`` / ``modules`` for the index, a module path
    like ``tor_lab.theme`` or a dotted member path like
    ``tor_lab.theme.print_banner``. Unknown paths raise ``ValueError``.

    ~RU~
    Сформировать вид ``--docs``: индекс модулей (пустая цель или
    ``modules``), путь модуля ``tor_lab.theme`` или точечный путь члена
    ``tor_lab.theme.print_banner``; неизвестный путь даёт ``ValueError``.
    """
    import importlib
    lang = lang or get_language()
    target = (target or "").strip()
    if not target or target.lower() in ("modules", "list", "index"):
        lines = []
        import tor_lab
        for name in ("theme", "i18n", "ui", "menu", "runner", "telemetry",
                     "configs", "diagnostics", "sweep", "manifest",
                     "sparkline", "errors", "scenes_ext", "engines_ext",
                     "report"):
            mod = importlib.import_module(f"tor_lab.{name}")
            first = doc(mod, lang).splitlines()[0] if doc(mod, lang) else name
            lines.append(f"  tor_lab.{name:12s} {first}")
        header = t("tor_lab modules: use --docs tor_lab.<module> "
                   "or --docs tor_lab.<module>.<function>",
                   "модули tor_lab: --docs tor_lab.<модуль> "
                   "или --docs tor_lab.<модуль>.<функция>", lang)
        return header + "\n" + "\n".join(lines)
    if not target.startswith("tor_lab"):
        target = "tor_lab." + target
    parts = target.split(".")
    try:
        mod = importlib.import_module(parts[0] + "." + parts[1])
    except (ImportError, IndexError):
        raise ValueError(f"неизвестный модуль / unknown module: {target!r}")
    obj: Any = mod
    for attr in parts[2:]:
        obj = getattr(obj, attr, None)
        if obj is None:
            raise ValueError(f"не найдено / not found: {target!r}")
    return help_obj(obj, lang)
