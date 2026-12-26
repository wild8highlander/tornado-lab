# -*- coding: utf-8 -*-
"""Tor - LAB shell: banner, themes, interactive menu, one-command runs and
the self-contained HTML report over the tornado master equation lab.

The physics core ``master_equation.py`` stays byte-identical; everything in
this package decorates and drives it: the Storm/Midnight/Paper/Mono themes,
the bilingual (RU/EN) docstring engine with a runtime language switcher,
the interactive menu with sub-menus, the standard configs, the 1 Hz physics
timeline with derived diagnostics, the sensitivity sweep, the provenance
manifest with SHA-256 and the gzip-compressed cinematic HTML report.

Public API::

    run_menu()          -- the interactive menu
    run_full(config)    -- the full pipeline into results/run_<stamp>/
    load_config(name)   -- configs/*.json loader
    set_language(lang)  -- "ru" | "en" | "both" doc/UI language switcher
    run_sweep(...)      -- closed-form parameter sensitivity sweep
    theme               -- Storm / Midnight / Paper themes and ANSI decorations

~RU~
Оболочка Tor - LAB: баннер, темы, интерактивное меню, прогоны одной
командой и автономный HTML-отчёт над лабораторией мастер-уравнения
торнадо. Физическое ядро ``master_equation.py`` остаётся байт-в-байт
неизменным; всё в этом пакете его украшает и управляет им: темы
Storm/Midnight/Paper/Mono, двуязычный (RU/EN) движок докстрингов с
переключателем языков, интерактивное меню с подменю, стандартные конфиги,
физическая шкала 1 Гц с производными диагностиками, сканирование
чувствительности, манифест провенанса с SHA-256 и сжатый gzip-ом
кинематографичный HTML-отчёт.

Публичный API::

    run_menu()          -- интерактивное меню
    run_full(config)    -- полный конвейер в results/run_<stamp>/
    load_config(name)   -- загрузчик configs/*.json
    set_language(lang)  -- переключатель языка "ru" | "en" | "both"
    run_sweep(...)      -- параметрическое сканирование закрытых решений
    theme               -- темы Storm / Midnight / Paper и ANSI-декорации
"""
from . import i18n
from . import theme
from .configs import LabConfig, load_config, list_configs, apply_scaling, save_custom_config
from .runner import run_full
from .sweep import run_sweep

__all__ = ["theme", "i18n", "LabConfig", "load_config", "list_configs",
           "apply_scaling", "save_custom_config", "run_full", "run_sweep",
           "set_language", "get_language"]
__version__ = "2.0"


def set_language(lang: str) -> str:
    """Switch the display language of docs and UI (``ru``/``en``/``both``).

    Thin re-export of :func:`tor_lab.i18n.set_language` so one import line
    is enough: ``import tor_lab; tor_lab.set_language("en")``.

    ~RU~
    Переключить язык отображения документации и интерфейса
    (``ru``/``en``/``both``). Тонкая переадресация
    :func:`tor_lab.i18n.set_language`, чтобы хватило одной строки:
    ``import tor_lab; tor_lab.set_language("en")``.
    """
    return i18n.set_language(lang)


def get_language() -> str:
    """Return the current display language (``ru``/``en``/``both``).

    ~RU~
    Вернуть текущий язык отображения (``ru``/``en``/``both``).
    """
    return i18n.get_language()
