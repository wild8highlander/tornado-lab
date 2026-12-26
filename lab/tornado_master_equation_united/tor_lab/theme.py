# -*- coding: utf-8 -*-
"""Storm theme and console decorations of Tor - LAB (zero dependencies).

The Storm theme: deep indigo background accents, electric-cyan highlights
and violet funnels -- a storm-front palette for the terminal and for the
HTML report. Midnight and Paper provide a near-black and a light printable
variant, Mono degrades to plain ASCII. Every decoration degrades gracefully:
without a TTY or on legacy Windows consoles the colors and the block art
switch to safe ASCII. The section headers and the banner tagline honor the
language chosen through ``tor_lab.i18n``.

~RU~
Тема Storm для Tor - LAB: глубокий индиго-фон, электрик-циан и фиолетовые
воронки -- палитра грозового фронта для терминала и HTML-отчёта. Midnight
и Paper дают почти чёрный и светлый печатный варианты, Mono выключает
цвета. Любое оформление деградирует мягко: без TTY или на старых консолях
Windows блок-арт и цвета заменяются на безопасный ASCII. Заголовки секций
и подпись баннера учитывают язык из ``tor_lab.i18n``.
"""
from __future__ import annotations

import os
import sys
import time
from typing import List, Optional, Sequence

from . import i18n

# ---------------------------------------------------------------------------
# 0. Terminal capability detection
# ---------------------------------------------------------------------------


def _enable_windows_vt() -> None:
    """Enable ANSI escape sequences on Windows 10+ consoles (no colorama).

    ~RU~
    Включить ANSI-последовательности на консолях Windows 10+ (без colorama).
    """
    if sys.platform != "win32":
        return
    try:
        import ctypes
        kernel32 = ctypes.windll.kernel32  # type: ignore[attr-defined]
        handle = kernel32.GetStdHandle(-11)  # STD_OUTPUT_HANDLE
        mode = ctypes.c_uint32()
        if kernel32.GetConsoleMode(handle, ctypes.byref(mode)):
            kernel32.SetConsoleMode(handle, mode.value | 0x0004)
    except Exception:
        pass


def supports_color(stream=None) -> bool:
    """True when the stream can render ANSI colors.

    ~RU~
    True, если поток умеет показывать ANSI-цвета.
    """
    stream = stream or sys.stdout
    if os.environ.get("TOR_LAB_NO_COLOR"):
        return False
    if os.environ.get("FORCE_COLOR"):
        return True
    if not hasattr(stream, "isatty"):
        return False
    if not stream.isatty():
        return False
    if sys.platform == "win32" and os.environ.get("WT_SESSION") is None:
        # Legacy conhost still renders ANSI once VT is enabled; the call is safe.
        _enable_windows_vt()
    return True


def supports_emoji() -> bool:
    """True when the console is likely able to print the lab emojis.

    ~RU~
    True, если консоль, вероятно, способна показать эмодзи лаборатории.
    """
    if os.environ.get("TOR_LAB_NO_EMOJI"):
        return False
    try:
        "\U0001f9ea\U0001f9eb".encode(getattr(sys.stdout, "encoding", None) or "ascii")
    except (UnicodeEncodeError, LookupError):
        return False
    return True


# ---------------------------------------------------------------------------
# 1. The Storm palette (also mirrored into the HTML report)
# ---------------------------------------------------------------------------
STORM_PALETTE = {
    "bg_deep":    (13, 17, 38),      # #0d1126 night storm sky
    "bg_panel":   (24, 30, 66),      # #181e42 panel
    "indigo":     (88, 96, 232),     # #5860e8 master indigo
    "violet":     (167, 108, 245),   # #a76cf5 funnel violet
    "cyan":       (60, 230, 232),    # #3ce6e8 electric cyan
    "teal":       (52, 180, 190),    # #34b4be
    "text":       (226, 230, 245),   # #e2e6f5
    "muted":      (148, 158, 196),   # #949ec4
    "ok":         (92, 240, 168),    # #5cf0a8 pass green
    "warn":       (255, 196, 87),    # #ffc457 warning amber
    "fail":       (255, 92, 118),    # #ff5c76 fail red
}

MIDNIGHT_PALETTE = {
    "bg_deep":    (6, 8, 18),        # #060812 near-black
    "bg_panel":   (13, 17, 32),      # #0d1120
    "indigo":     (56, 66, 148),     # #384294
    "violet":     (128, 76, 208),    # #804cd0
    "cyan":       (34, 208, 210),    # #22d0d2
    "text":       (196, 206, 232),   # #c4cee8
    "muted":      (106, 116, 158),   # #6a749e
    "ok":         (70, 214, 148),
    "warn":       (232, 176, 74),
    "fail":       (236, 84, 108),
}

PAPER_PALETTE = {
    "bg_deep":    (244, 246, 252),   # #f4f6fc
    "bg_panel":   (255, 255, 255),
    "indigo":     (58, 70, 201),     # #3a46c9
    "violet":     (107, 63, 191),    # #6b3fbf
    "cyan":       (14, 124, 134),    # #0e7c86
    "text":       (26, 32, 64),      # #1a2040
    "muted":      (90, 99, 140),     # #5a638c
    "ok":         (14, 143, 91),
    "warn":       (185, 122, 13),
    "fail":       (198, 55, 79),
}

THEMES = {
    "storm": {
        "title": "Storm (indigo + electric cyan)",
        "accent": STORM_PALETTE["cyan"],
        "accent2": STORM_PALETTE["violet"],
        "accent3": STORM_PALETTE["indigo"],
        "text": STORM_PALETTE["text"],
        "muted": STORM_PALETTE["muted"],
        "ok": STORM_PALETTE["ok"],
        "warn": STORM_PALETTE["warn"],
        "fail": STORM_PALETTE["fail"],
        "frame": STORM_PALETTE["indigo"],
        # scene colors for the Sculta decorations (r, g, b in 0..1)
        "scene": {
            "funnel": (0.42, 0.30, 0.72),
            "condensation": (0.74, 0.78, 0.90),
            "helix": (0.16, 0.82, 0.85),
            "debris": (0.14, 0.13, 0.18),
            "ground": (0.15, 0.17, 0.24),
            "cloud": (0.30, 0.30, 0.42),
            "lightning": (0.85, 0.95, 1.0),
            "dust": (0.55, 0.48, 0.38),
        },
        "html": {
            "bg": "#0d1126", "bg2": "#141a38", "panel": "#181e42",
            "accent": "#3ce6e8", "accent2": "#a76cf5", "accent3": "#5860e8",
            "text": "#e2e6f5", "muted": "#949ec4",
            "ok": "#5cf0a8", "warn": "#ffc457", "fail": "#ff5c76",
        },
    },
    "midnight": {
        "title": "Midnight (deep night storm)",
        "accent": MIDNIGHT_PALETTE["cyan"],
        "accent2": MIDNIGHT_PALETTE["violet"],
        "accent3": MIDNIGHT_PALETTE["indigo"],
        "text": MIDNIGHT_PALETTE["text"],
        "muted": MIDNIGHT_PALETTE["muted"],
        "ok": MIDNIGHT_PALETTE["ok"],
        "warn": MIDNIGHT_PALETTE["warn"],
        "fail": MIDNIGHT_PALETTE["fail"],
        "frame": MIDNIGHT_PALETTE["indigo"],
        "scene": {
            "funnel": (0.35, 0.24, 0.62),
            "condensation": (0.66, 0.70, 0.84),
            "helix": (0.13, 0.72, 0.74),
            "debris": (0.10, 0.10, 0.14),
            "ground": (0.10, 0.12, 0.18),
            "cloud": (0.22, 0.22, 0.32),
            "lightning": (0.80, 0.92, 1.0),
            "dust": (0.46, 0.40, 0.32),
        },
        "html": {
            "bg": "#060812", "bg2": "#0b0f22", "panel": "#0d1120",
            "accent": "#22d0d2", "accent2": "#804cd0", "accent3": "#384294",
            "text": "#c4cee8", "muted": "#6a749e",
            "ok": "#46d694", "warn": "#e8b04a", "fail": "#ec546c",
        },
    },
    "paper": {
        "title": "Paper (light, printable)",
        "accent": PAPER_PALETTE["cyan"],
        "accent2": PAPER_PALETTE["violet"],
        "accent3": PAPER_PALETTE["indigo"],
        "text": PAPER_PALETTE["text"],
        "muted": PAPER_PALETTE["muted"],
        "ok": PAPER_PALETTE["ok"],
        "warn": PAPER_PALETTE["warn"],
        "fail": PAPER_PALETTE["fail"],
        "frame": PAPER_PALETTE["indigo"],
        "scene": {
            "funnel": (0.48, 0.38, 0.72),
            "condensation": (0.80, 0.84, 0.92),
            "helix": (0.10, 0.60, 0.66),
            "debris": (0.24, 0.22, 0.26),
            "ground": (0.30, 0.34, 0.42),
            "cloud": (0.55, 0.56, 0.64),
            "lightning": (0.92, 0.96, 1.0),
            "dust": (0.62, 0.55, 0.44),
        },
        "html": {
            "bg": "#f4f6fc", "bg2": "#eef1fa", "panel": "#ffffff",
            "accent": "#0e7c86", "accent2": "#6b3fbf", "accent3": "#3a46c9",
            "text": "#1a2040", "muted": "#5a638c",
            "ok": "#0e8f5b", "warn": "#b97a0d", "fail": "#c6374f",
        },
    },
    "mono": {
        "title": "Mono (safe mode, no color)",
        "accent": None, "accent2": None, "accent3": None,
        "text": None, "muted": None, "ok": None, "warn": None, "fail": None,
        "frame": None,
        "scene": {
            "funnel": (0.56, 0.52, 0.46),
            "condensation": (0.72, 0.74, 0.78),
            "helix": (0.30, 0.36, 0.52),
            "debris": (0.18, 0.17, 0.16),
            "ground": (0.23, 0.27, 0.20),
            "cloud": (0.42, 0.40, 0.38),
            "lightning": (0.90, 0.90, 0.90),
            "dust": (0.55, 0.48, 0.38),
        },
        "html": {
            "bg": "#0d1126", "bg2": "#141a38", "panel": "#181e42",
            "accent": "#3ce6e8", "accent2": "#a76cf5", "accent3": "#5860e8",
            "text": "#e2e6f5", "muted": "#949ec4",
            "ok": "#5cf0a8", "warn": "#ffc457", "fail": "#ff5c76",
        },
    },
}

_ACTIVE_THEME = "storm"


def set_theme(name: str) -> None:
    """Activate one of ``THEMES`` by name (unknown names keep Storm).

    ~RU~
    Активировать одну из тем ``THEMES`` по имени; неизвестное имя оставляет
    Storm.
    """
    global _ACTIVE_THEME
    _ACTIVE_THEME = name if name in THEMES else "storm"


def get_theme_name() -> str:
    """Return the name of the active theme.

    ~RU~
    Вернуть имя активной темы.
    """
    return _ACTIVE_THEME


def get_theme() -> dict:
    """Return the palette dict of the active theme.

    ~RU~
    Вернуть словарь палитры активной темы.
    """
    return THEMES[_ACTIVE_THEME]


# ---------------------------------------------------------------------------
# 2. ANSI kit
# ---------------------------------------------------------------------------
_ESC = "\x1b"
RESET = _ESC + "[0m"
BOLD = _ESC + "[1m"
DIM = _ESC + "[2m"
ITALIC = _ESC + "[3m"
UNDERLINE = _ESC + "[4m"
INVERSE = _ESC + "[7m"


def _true_fg(rgb) -> str:
    """Truecolor foreground escape sequence for an ``(r, g, b)`` triple.

    ~RU~
    Truecolor-последовательность цвета текста для тройки ``(r, g, b)``.
    """
    r, g, b = rgb
    return f"{_ESC}[38;2;{int(r)};{int(g)};{int(b)}m"


def _true_bg(rgb) -> str:
    """Truecolor background escape sequence for an ``(r, g, b)`` triple.

    ~RU~
    Truecolor-последовательность цвета фона для тройки ``(r, g, b)``.
    """
    r, g, b = rgb
    return f"{_ESC}[48;2;{int(r)};{int(g)};{int(b)}m"


_COLOR_ON = None


def color_on() -> bool:
    """Cached ``supports_color`` used by every decoration helper.

    ~RU~
    Кешированный ``supports_color``, общий для всех декораций.
    """
    global _COLOR_ON
    if _COLOR_ON is None:
        _COLOR_ON = supports_color()
    return _COLOR_ON


def paint(text: str, rgb: Optional[Sequence[int]], *, bold: bool = False,
          dim: bool = False) -> str:
    """Wrap text in a truecolor foreground sequence (or leave it plain).

    ~RU~
    Обернуть текст в truecolor-последовательность (или оставить как есть).
    """
    if not rgb or not color_on():
        return text
    out = _true_fg(rgb) + (BOLD if bold else "") + (DIM if dim else "") \
        + text + RESET
    return out


def accent(text: str, *, bold: bool = False) -> str:
    """Paint the text with the theme accent color (electric cyan in Storm).

    ~RU~
    Окрасить текст акцентным цветом темы (электрик-циан в Storm).
    """
    return paint(text, get_theme()["accent"], bold=bold)


def accent2(text: str, *, bold: bool = False) -> str:
    """Paint the text with the second accent (funnel violet in Storm).

    ~RU~
    Окрасить текст вторым акцентом (фиолетовый воронки в Storm).
    """
    return paint(text, get_theme()["accent2"], bold=bold)


def muted(text: str) -> str:
    """Paint the text with the dimmed secondary color.

    ~RU~
    Окрасить текст приглушённым цветом.
    """
    return paint(text, get_theme()["muted"], dim=True)


def okc(text: str, *, bold: bool = False) -> str:
    """Paint the text with the pass color (green).

    ~RU~
    Окрасить текст цветом успеха (зелёный).
    """
    return paint(text, get_theme()["ok"], bold=bold)


def warnc(text: str, *, bold: bool = False) -> str:
    """Paint the text with the warning color (amber).

    ~RU~
    Окрасить текст цветом предупреждения (янтарный).
    """
    return paint(text, get_theme()["warn"], bold=bold)


def failc(text: str, *, bold: bool = False) -> str:
    """Paint the text with the failure color (red).

    ~RU~
    Окрасить текст цветом ошибки (красный).
    """
    return paint(text, get_theme()["fail"], bold=bold)


def gradient(text: str, rgb_a, rgb_b, *, bold: bool = False) -> str:
    """Paint each character along a linear RGB gradient (storm front look).

    ~RU~
    Окрасить каждый символ вдоль линейного RGB-градиента (вид грозового
    фронта).
    """
    if not color_on():
        return text
    chars = list(text)
    n = max(len(chars) - 1, 1)
    out = []
    for i, ch in enumerate(chars):
        t = i / n
        rgb = tuple(int(a + (b - a) * t) for a, b in zip(rgb_a, rgb_b))
        out.append(_true_fg(rgb) + (BOLD if bold else "") + ch)
    out.append(RESET)
    return "".join(out)


# ---------------------------------------------------------------------------
# 3. Box drawing frames
# ---------------------------------------------------------------------------
_WIDE = {"tl": "\u256d", "tr": "\u256e", "bl": "\u2570", "br": "\u256f",
         "hz": "\u2500", "vz": "\u2502"}


def strip_ansi(t: str) -> str:
    """Remove ANSI escape sequences (to measure visible text width).

    ~RU~
    Убрать ANSI-последовательности (для измерения видимой ширины текста).
    """
    out, i = [], 0
    while i < len(t):
        if t[i] == _ESC:
            j = t.find("m", i)
            i = (j + 1) if j >= 0 else i + 1
        else:
            out.append(t[i])
            i += 1
    return "".join(out)


def frame(lines: List[str], *, width: int = 64, color=None, title: str = "") -> str:
    """Wrap lines into a rounded box frame with an optional title.

    ~RU~
    Обернуть строки в скруглённую рамку с необязательным заголовком.
    """
    col = color or get_theme()["frame"]
    on = color_on()
    e, s, sw, se, hz, vz = (_WIDE[k] for k in ("tl", "tr", "bl", "br", "hz", "vz"))
    if not on:
        e, s, sw, se, hz, vz = "+", "+", "+", "+", "-", "|"
    inner = width - 2

    def pad(t: str) -> str:
        visible = len(strip_ansi(t))
        return t + " " * max(inner - visible, 0)

    top = e + hz * inner + s
    if title:
        tvis = " " + strip_ansi(title) + " "
        fill = max(inner - len(tvis), 1)
        top = e + hz * (fill // 2) + tvis + hz * (inner - fill // 2 - len(tvis)) + s
    rows = [paint(top, col)]
    for line in lines:
        rows.append(paint(vz, col) + pad(line) + paint(vz, col))
    rows.append(paint(sw + hz * inner + se, col))
    return "\n".join(rows)


def hr(width: int = 64, *, color=None, ch: str = "\u2500") -> str:
    """A horizontal rule line in the frame color.

    ~RU~
    Горизонтальная линия-разделитель цвета рамки.
    """
    col = color or get_theme()["frame"]
    if not color_on():
        return ch * width
    return paint(ch * width, col)


def section_header(emoji_icon: str, title_ru: str, title_en: str = "") -> str:
    """A bold colored header line that honors the chosen language.

    ``ru`` shows the Russian title, ``en`` the English one, ``both`` shows
    both separated by a slash (the classic Tor - LAB look).

    ~RU~
    Жирный цветной заголовок, учитывающий выбранный язык: ``ru`` --
    русский заголовок, ``en`` -- английский, ``both`` -- оба через слеш.
    """
    lang = i18n.get_language()
    if lang == "en" and title_en:
        title = title_en
    elif lang == "ru" or not title_en:
        title = title_ru
    else:
        title = f"{title_ru}  /  {title_en}"
    icon = emoji_icon if supports_emoji() else ""
    line = f" {icon} {title}" if icon else f" {title}"
    return " " + accent2(line, bold=True)


# ---------------------------------------------------------------------------
# 4. The launch banner: precise block letters TOR LAB
# ---------------------------------------------------------------------------
_BANNER_ART = [
    "████████╗ ██████╗ ██████╗     ██╗      █████╗ ██████╗ ",
    "╚══██╔══╝██╔═══██╗██╔══██╗    ██║     ██╔══██╗██╔══██╗",
    "   ██║   ██║   ██║██████╔╝    ██║     ███████║██████╔╝",
    "   ██║   ██║   ██║██╔══██╗    ██║     ██╔══██║██╔══██╗",
    "   ██║   ╚██████╔╝██║  ██║    ███████╗██║  ██║██████╔╝",
    "   ╚═╝    ╚═════╝ ╚═╝  ╚═╝    ╚══════╝╚═╝  ╚═╝╚═════╝ ",
]
# the art is a perfect rectangle: every line has the same visible width
_BANNER_WIDTH = 54
_BANNER_TAG = {
    "en": "master equation  -  precise solvers  -  Sculta 3D laboratory",
    "ru": "мастер-уравнение  -  точные решатели  -  3D-лаборатория Sculta",
}
_BANNER_NAME = "Tor - {flask} LAB {petri}"


def banner_text() -> str:
    """Plain-text banner art (no ANSI colors, every line equally wide).

    ~RU~
    Чистый текст баннера (без ANSI-цветов, все строки одной ширины).
    """
    return "\n".join(_BANNER_ART)


def print_banner(*, animated: Optional[bool] = None) -> None:
    """Print the precise TOR LAB block banner with the Storm gradient.

    ``animated=True`` reveals the art line by line (~0.3 s) on a TTY only;
    ``animated=False`` prints instantly; ``None`` auto-detects the TTY.
    Below the art a gradient rule, the emoji name line and a language-aware
    tagline are printed. Without colors the plain art is used.

    ~RU~
    Напечатать точный блочный баннер TOR LAB с градиентом Storm:
    ``animated=True`` раскрывает арт построчно (~0.3 с) только на TTY,
    ``False`` печатает мгновенно, ``None`` определяет TTY автоматически.
    Под артом выводятся градиентная линия, строка-имя с эмодзи и подпись
    на выбранном языке; без цветов используется чистый арт.
    """
    name = _BANNER_NAME.format(
        flask="\U0001f9ea" if supports_emoji() else "[*]",
        petri="\U0001f9eb" if supports_emoji() else "[*]")
    if animated is None:
        animated = sys.stdout.isatty() and os.environ.get("TOR_LAB_FAST") != "1"
    if not color_on():
        print(banner_text())
        print(f"  {name}  -  {_BANNER_TAG['en']}")
        return
    art_a, art_b = STORM_PALETTE["indigo"], STORM_PALETTE["cyan"]
    lines = _BANNER_ART
    if animated:
        for line in lines:
            print(gradient(line, art_a, art_b, bold=True))
            time.sleep(0.05)
    else:
        for line in lines:
            print(gradient(line, art_a, art_b, bold=True))
    tag = i18n.t(_BANNER_TAG["en"], _BANNER_TAG["ru"])
    print("  " + gradient("\u2500" * _BANNER_WIDTH,
                          STORM_PALETTE["violet"], STORM_PALETTE["indigo"]))
    print("  " + gradient(name, STORM_PALETTE["violet"], STORM_PALETTE["cyan"],
                          bold=True) + muted(f"   {tag}"))


def banner_inline(width: int = 62) -> str:
    """One-line banner for page headers: TOR LAB + the theme name.

    ~RU~
    Однострочный баннер для шапок страниц: TOR LAB + имя темы.
    """
    name = "TOR - " + ("\U0001f9ea LAB \U0001f9eb" if supports_emoji() else "[LAB]")
    theme = get_theme()["title"]
    left = name
    right = f"{theme}"
    fill = max(width - len(left) - len(right) - 4, 2)
    return " " + accent2(left, bold=True) + muted(" " + "~" * fill + " ") + accent(right)
