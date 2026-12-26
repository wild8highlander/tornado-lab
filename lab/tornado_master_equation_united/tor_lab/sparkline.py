# -*- coding: utf-8 -*-
"""Unicode sparklines and mini bar charts for the terminal (zero deps).

Used by the runner to print a compact visual summary of the run: how the
envelope radius grew, how the wind held, where the pressure deficit landed.
Everything degrades to plain ASCII when the terminal cannot show blocks.

~RU~
Юникодные спарклайны и мини-бары для терминала (без зависимостей).
Используются раннером для компактной визуальной сводки прогона: как рос
радиус огибающей, как держался ветер, куда вышел дефицит давления. Всё
деградирует до чистого ASCII, когда терминал не умеет блоки.
"""
from __future__ import annotations

from typing import List, Optional, Sequence

BLOCKS = " \u2581\u2582\u2583\u2584\u2585\u2586\u2587\u2588"
ASCII_BLOCKS = " .:-=+*#@"


def _blocks() -> str:
    """Pick the unicode or ASCII block alphabet by terminal capability.

    ~RU~
    Выбрать юникодный или ASCII алфавит блоков по возможностям терминала.
    """
    from . import theme
    return BLOCKS if theme.supports_emoji() or theme.color_on() else ASCII_BLOCKS


def sparkline(values: Sequence[float], *, width: Optional[int] = None) -> str:
    """Render a sequence of numbers as one line of 1/8-block bars.

    Long series are downsampled by bucket averaging, preserving the shape.

    ~RU~
    Нарисовать последовательность чисел одной строкой из блоков в 1/8
    высоты. Длинные серии прореживаются усреднением по корзинам с
    сохранением формы.
    """
    vals = [v for v in values if isinstance(v, (int, float))]
    if not vals:
        return ""
    if width and len(vals) > width:
        # downsample by averaging buckets, keeps the shape of long series
        bucket = len(vals) / float(width)
        vals = [sum(vals[int(i * bucket):int((i + 1) * bucket)]) /
                max(int((i + 1) * bucket) - int(i * bucket), 1)
                for i in range(width)]
    lo, hi = min(vals), max(vals)
    span = (hi - lo) or 1.0
    chars = _blocks()
    n = len(chars) - 2  # top block index reachable through 1 + ratio*n
    return "".join(chars[1 + int(round((v - lo) / span * n))] if (hi - lo)
                   else chars[-1] for v in vals)


def bar(value: float, lo: float, hi: float, *, width: int = 10) -> str:
    """A tiny horizontal bar '█████░░░░░' for one value in [lo, hi].

    ~RU~
    Крошечный горизонтальный бар '█████░░░░░' для значения из [lo, hi].
    """
    if hi <= lo:
        frac = 1.0
    else:
        frac = min(max((value - lo) / (hi - lo), 0.0), 1.0)
    filled = int(round(frac * width))
    fill = "\u2588" if (_blocks() == BLOCKS) else "#"
    empty = "\u2591" if (_blocks() == BLOCKS) else "-"
    return fill * filled + empty * (width - filled)


def series_summary(title: str, values: Sequence[float], unit: str = "",
                   *, fmt: str = "{:.2f}", spark_width: int = 24) -> str:
    """One console line: title + sparkline + min..max + last value.

    ~RU~
    Одна строка консоли: заголовок + спарклайн + мин..макс + последнее
    значение.
    """
    vals: List[float] = [float(v) for v in values if isinstance(v, (int, float))]
    if not vals:
        return f"  {title}: нет данных / no data"
    sp = sparkline(vals, width=spark_width)
    last, lo, hi = vals[-1], min(vals), max(vals)
    u = f" {unit}" if unit else ""
    return (f"  {title:<26s} {sp}  {fmt.format(lo)}..{fmt.format(hi)}{u}, "
            f"последнее/last {fmt.format(last)}{u}")


def sweep_table_line(label: str, value: float, lo: float, hi: float,
                     *, width: int = 14) -> str:
    """One bar line for the sweep console table.

    ~RU~
    Одна бар-строка для консольной таблицы сканирования.
    """
    return f"  {label:<22s} {bar(value, lo, hi, width=width)}"
