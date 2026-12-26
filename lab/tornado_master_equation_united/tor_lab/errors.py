# -*- coding: utf-8 -*-
"""Exception hierarchy of Tor - LAB.

Every shell error carries a bilingual, user-presentable message and can be
formatted for the console without a traceback. The hierarchy inherits from
the standard exceptions the callers already expect (``ConfigError`` is also
a ``ValueError``, so ``pytest.raises(ValueError)`` keeps working).

~RU~
Иерархия исключений Tor - LAB. Каждая ошибка оболочки несёт двуязычное
удобочитаемое сообщение и печатается в консоль без трейсбека. Иерархия
наследуется от стандартных исключений, которые уже ожидают вызывающие
(``ConfigError`` одновременно ``ValueError``, поэтому
``pytest.raises(ValueError)`` продолжает работать).
"""
from __future__ import annotations


class TorLabError(Exception):
    """Base class of every Tor - LAB shell error.

    ~RU~
    Базовый класс всех ошибок оболочки Tor - LAB.
    """


class ConfigError(TorLabError, ValueError):
    """A run config is invalid or unknown (configs/*.json).

    ~RU~
    Конфиг прогона неверен или неизвестен (configs/*.json).
    """


class SceneError(TorLabError, RuntimeError):
    """A 3D scene builder or the Sculta engine failed.

    ~RU~
    Сбой построителя 3D-сцены или движка Sculta.
    """


class ReportError(TorLabError, RuntimeError):
    """The self-contained HTML report could not be assembled.

    ~RU~
    Не удалось собрать автономный HTML-отчёт.
    """


class DataError(TorLabError, OSError):
    """Raw data files (anchors, data/*.json) are missing or corrupt.

    ~RU~
    Файлы сырых данных (якоря, data/*.json) отсутствуют или повреждены.
    """


def format_error(exc: BaseException) -> str:
    """One bilingual console line for an exception, without a traceback.

    ~RU~
    Одна строка для консоли по исключению, без трейсбека.
    """
    name = type(exc).__name__
    msg = str(exc).strip().splitlines()[0] if str(exc).strip() else ""
    return f"{name}: {msg}" if msg else name


def print_error(exc: BaseException) -> None:
    """Print the formatted error with the theme's failure color.

    ~RU~
    Напечатать отформатированную ошибку цветом ошибки темы.
    """
    from . import theme
    print(theme.failc("  ! " + format_error(exc)))
