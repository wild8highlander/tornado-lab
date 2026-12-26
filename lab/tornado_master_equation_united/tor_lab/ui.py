# -*- coding: utf-8 -*-
"""Zero-dependency interactive TUI kit for Tor - LAB.

Menu pages behave like interactive buttons: navigate with the arrow keys
(Windows msvcrt / POSIX termios, raw mode, restored on exit), activate with
Enter, jump with the number keys, leave a sub-menu with Esc / Backspace /
0. When no TTY is available everything falls back to plain ``input()``.
Every page renders in the language chosen through ``tor_lab.i18n``:
``ru`` shows Russian labels, ``en`` English ones, ``both`` shows the
classic bilingual ``RU / EN`` rows.

~RU~
Набор интерактивного TUI для Tor - LAB без зависимостей. Страницы меню
ведут себя как интерактивные кнопки: стрелки -- навигация (Windows msvcrt /
POSIX termios, raw-режим, восстановление при выходе), Enter -- открыть,
цифры -- быстрый переход, Esc / Backspace / 0 -- назад. Без TTY всё
откатывается к обычному ``input()``. Каждая страница печатается на языке,
выбранном через ``tor_lab.i18n``: ``ru`` -- русские подписи, ``en`` --
английские, ``both`` -- классические двуязычные строки ``RU / EN``.
"""
from __future__ import annotations

import os
import shutil
import sys
import time
from typing import Callable, List, Optional, Sequence, Tuple

from . import i18n
from . import theme

# ---------------------------------------------------------------------------
# 1. Key reading (raw mode) with a line-input fallback
# ---------------------------------------------------------------------------


class KeyReader:
    """Read single keys on Windows and POSIX; degrade to line input.

    ``kind`` is ``win`` (msvcrt), ``posix`` (termios + cbreak) or ``line``
    (``input()`` fallback for pipes and exotic terminals).

    ~RU~
    Чтение одиночных клавиш на Windows и POSIX; откат к строчному вводу.
    ``kind`` равен ``win`` (msvcrt), ``posix`` (termios + cbreak) или
    ``line`` (резерв через ``input()`` для пайпов и экзотических терминалов).
    """

    def __init__(self) -> None:
        self.kind = "line"
        self._old_termios = None
        if sys.stdin.isatty():
            try:
                if sys.platform == "win32":
                    import msvcrt  # noqa: F401 availability probe
                    self.kind = "win"
                else:
                    import termios  # noqa: F401 availability probe
                    import tty  # noqa: F401 availability probe
                    self.kind = "posix"
            except Exception:
                self.kind = "line"

    # -- raw mode -----------------------------------------------------------
    def _raw_on(self) -> None:
        """Switch the POSIX terminal to cbreak mode (remembering the old state).

        ~RU~
        Перевести POSIX-терминал в режим cbreak (запоминая старое состояние).
        """
        if self.kind != "posix":
            return
        import termios
        import tty
        self._old_termios = termios.tcgetattr(sys.stdin.fileno())
        tty.setcbreak(sys.stdin.fileno())

    def _raw_off(self) -> None:
        """Restore the saved terminal mode.

        ~RU~
        Восстановить сохранённый режим терминала.
        """
        if self.kind == "posix" and self._old_termios is not None:
            import termios
            termios.tcsetattr(sys.stdin.fileno(), termios.TCSADRAIN,
                              self._old_termios)
            self._old_termios = None

    # -- key names ----------------------------------------------------------
    def read_key(self) -> str:
        """Return one of: up, down, left, right, enter, esc, backspace, quit,
        or the literal character pressed.

        ~RU~
        Вернуть одно из: up, down, left, right, enter, esc, backspace, quit
        -- либо буквально нажатый символ.
        """
        if self.kind == "win":
            import msvcrt
            ch = msvcrt.getwch()
            if ch in ("\x00", "\xe0"):
                ext = msvcrt.getwch()
                return {"H": "up", "P": "down", "K": "left", "M": "right"}.get(ext, ch)
            if ch == "\r":
                return "enter"
            if ch in ("\x1b",):
                return "esc"
            if ch in ("\x08",):
                return "backspace"
            if ch in ("\x03",):
                raise KeyboardInterrupt
            return ch
        if self.kind == "posix":
            self._raw_on()
            try:
                ch = sys.stdin.read(1)
                if ch == "\x1b":
                    follow = ""
                    try:
                        follow = sys.stdin.read(2)
                    except Exception:
                        follow = ""
                    seq = {"[A": "up", "[B": "down", "[C": "right", "[D": "left"}
                    if follow in seq:
                        return seq[follow]
                    return "esc"
                if ch in ("\r", "\n"):
                    return "enter"
                if ch in ("\x7f", "\x08"):
                    return "backspace"
                if ch == "\x03":
                    raise KeyboardInterrupt
                if ch == "\x04":
                    return "quit"
                return ch
            finally:
                self._raw_off()
        # line fallback
        try:
            line = input().strip().lower()
        except EOFError:
            return "quit"
        if not line:
            return "enter"
        if line in ("w",):
            return "up"
        if line in ("s",):
            return "down"
        if line in ("a",):
            return "left"
        if line in ("d",):
            return "right"
        if line in ("q", "exit", "quit"):
            return "quit"
        return line[:1]


def clear_screen() -> None:
    """Clear the terminal and move the cursor home (TTY only).

    ~RU~
    Очистить терминал и вернуть курсор в начало (только на TTY).
    """
    if sys.stdout.isatty():
        sys.stdout.write("\x1b[2J\x1b[H")
        sys.stdout.flush()


def terminal_size() -> Tuple[int, int]:
    """Return ``(columns, rows)`` of the terminal with a safe fallback.

    ~RU~
    Вернуть ``(колонки, строки)`` терминала с безопасным резервом.
    """
    try:
        cols, rows = shutil.get_terminal_size((80, 24))
        return cols, rows
    except Exception:
        return 80, 24


# ---------------------------------------------------------------------------
# 2. Menu items and pages
# ---------------------------------------------------------------------------
class MenuItem:
    """One interactive button of a menu page.

    ``key`` is the shortcut (a digit or a letter), ``title_ru``/``title_en``
    are the bilingual labels, ``icon`` is a decorative glyph, ``action`` the
    callback to run when the item is activated and ``hint`` the secondary
    text shown for the selected row.

    ~RU~
    Одна интерактивная кнопка страницы меню: ``key`` -- горячая клавиша
    (цифра или буква), ``title_ru``/``title_en`` -- двуязычные подписи,
    ``icon`` -- декоративный значок, ``action`` -- callback при активации,
    ``hint`` -- вторичный текст выбранной строки.
    """

    def __init__(self, key: str, title_ru: str, title_en: str = "",
                 icon: str = "", action: Optional[Callable[[], None]] = None,
                 hint: str = "") -> None:
        self.key = key            # shortcut key: "1".."9", "a".."z", "0"
        self.title_ru = title_ru
        self.title_en = title_en or title_ru
        self.icon = icon
        self.action = action
        self.hint = hint


class MenuPage:
    """A full-screen menu page rendered as framed interactive buttons.

    Rendering is language-aware: in ``both`` mode every row shows
    ``title_ru  /  title_en`` (or the hint), in ``ru``/``en`` modes only the
    chosen label is displayed. The page loop returns the activated
    :class:`MenuItem` or ``None`` when the user leaves with Esc / Backspace /
    quit.

    ~RU~
    Полноэкранная страница меню из рамки с интерактивными кнопками.
    Отрисовка учитывает язык: в режиме ``both`` каждая строка показывает
    ``title_ru  /  title_en`` (или подсказку), в ``ru``/``en`` -- только
    выбранную подпись. Цикл возвращает активированный :class:`MenuItem`
    либо ``None``, если пользователь ушёл по Esc / Backspace / quit.
    """

    def __init__(self, title_ru: str, title_en: str = "",
                 items: Optional[Sequence[MenuItem]] = None,
                 footer_hint: str = "",
                 header_fn: Optional[Callable[[], None]] = None) -> None:
        self.title_ru = title_ru
        self.title_en = title_en or title_ru
        self.items: List[MenuItem] = list(items or [])
        self.header_fn = header_fn
        self.selected = 0
        self.footer_hint = footer_hint

    # -- language-aware strings ---------------------------------------------
    def _page_title(self) -> str:
        """Page title in the active language (frame caption).

        ~RU~
        Заголовок страницы на активном языке (подпись рамки).
        """
        lang = i18n.get_language()
        if lang == "en":
            return self.title_en
        if lang == "ru":
            return self.title_ru
        return f"{self.title_ru} / {self.title_en}" \
            if self.title_en != self.title_ru else self.title_ru

    def _item_label(self, item: MenuItem) -> Tuple[str, str]:
        """Return ``(main_label, secondary)`` of one item in the active language.

        ``both`` keeps the classic Tor - LAB look: the Russian label as the
        main text with the English one (or the hint) to the right;
        ``ru``/``en`` show only the chosen label with the hint.

        ~RU~
        Вернуть ``(подпись, вторичный текст)`` пункта на активном языке.
        ``both`` сохраняет классический вид Tor - LAB: русская подпись как
        главная, английская (или подсказка) справа; ``ru``/``en`` --
        только выбранная подпись и подсказка.
        """
        lang = i18n.get_language()
        same = item.title_en == item.title_ru
        if lang == "en":
            main, secondary = item.title_en, item.hint
        elif lang == "ru":
            main, secondary = item.title_ru, item.hint
        else:
            main = item.title_ru
            secondary = item.hint or (item.title_en if not same else "")
        return main, secondary

    def _footer(self) -> str:
        """Footer hint line in the active language.

        ~RU~
        Строка-подсказка в подвале страницы на активном языке.
        """
        if self.footer_hint:
            return self.footer_hint
        return i18n.t(
            "arrows/number to select, Enter to open, Esc to go back",
            "стрелки/цифра -- выбрать, Enter -- открыть, Esc -- назад")

    def run(self) -> Optional[MenuItem]:
        """Interactive loop; returns the activated item or None (go back).

        ~RU~
        Интерактивный цикл; возвращает активированный пункт или None (назад).
        """
        reader = KeyReader()
        if reader.kind == "line" or not sys.stdout.isatty():
            return self._run_line(reader)
        while True:
            self._render()
            try:
                key = reader.read_key()
            except KeyboardInterrupt:
                return None
            if key in ("up", "k"):
                self.selected = (self.selected - 1) % len(self.items)
            elif key in ("down", "j"):
                self.selected = (self.selected + 1) % len(self.items)
            elif key == "enter":
                return self.items[self.selected]
            elif key in ("esc", "backspace", "quit"):
                return None
            elif key.isdigit() or key.isalpha():
                for item in self.items:
                    if item.key.lower() == key.lower():
                        return item

    # -- interactive renderer -----------------------------------------------
    def _render(self) -> None:
        """Redraw the whole page (clear screen + header + framed buttons).

        ~RU~
        Перерисовать страницу целиком (очистка + шапка + рамка с кнопками).
        """
        clear_screen()
        if self.header_fn:
            try:
                self.header_fn()
            except Exception:
                pass
        cols, _ = terminal_size()
        width = min(max(cols - 2, 46), 78)
        lines: List[str] = []
        lines.append(theme.banner_inline(width - 4))
        lines.append("")
        lines.append(" " + theme.accent2(f"  {self._page_title()}", bold=True))
        lines.append("")
        for i, item in enumerate(self.items):
            icon = (item.icon + " ") if item.icon else ""
            main, secondary = self._item_label(item)
            label = f"[{item.key:>2}] {icon}{main}"
            vis = len(theme.strip_ansi(label)) if hasattr(theme, "strip_ansi") else len(label)
            gap = max(width - 8 - vis - len(secondary or ""), 1)
            if i == self.selected:
                row = " " + theme.paint("\u25b6", theme.get_theme()["accent"], bold=True) \
                    + " " + theme.paint(label, theme.get_theme()["accent"], bold=True) \
                    + " " * gap + theme.paint(secondary or "", theme.get_theme()["accent2"])
            else:
                row = "   " + theme.muted(label) + " " * gap + theme.muted(secondary or "")
            lines.append(row.rstrip())
        lines.append("")
        lines.append(" " + theme.muted(self._footer()))
        print(theme.frame(lines, width=width, title=self._page_title()))

    # -- fallback renderer ----------------------------------------------------
    def _run_line(self, reader: KeyReader) -> Optional[MenuItem]:
        """Numbered line-input fallback for terminals without a TTY.

        ~RU~
        Резервный режим с нумерованным строчным вводом для терминалов без
        TTY.
        """
        while True:
            print()
            print(theme.accent2(f"  {self._page_title()}", bold=True))
            for item in self.items:
                main, _ = self._item_label(item)
                print(f"   [{item.key:>2}] {main}")
            prompt = i18n.t("choice [Esc=empty]: ", "выбор [Esc=пусто]: ")
            raw = input(f"  {prompt}").strip().lower()
            if not raw:
                return None
            if raw in ("q", "quit", "exit"):
                return None
            for item in self.items:
                if item.key.lower() == raw:
                    return item
            print(theme.warnc(i18n.t("  ! unknown option",
                                     "  ! нет такого пункта")))


# ---------------------------------------------------------------------------
# 3. Progress bar and spinner
# ---------------------------------------------------------------------------
class ProgressBar:
    """Storm-colored progress bar with elapsed time and ETA.

    The bar paints every filled cell along the indigo-to-cyan gradient,
    prints the percent, the elapsed seconds and the estimated remaining
    time derived from the observed rate. Calls are throttled to ~20 Hz so
    long loops stay fast.

    ~RU~
    Прогресс-бар в цветах Storm с прошедшим временем и ETA. Каждая заполненная
    ячейка окрашивается по градиенту индиго-циан; печатаются проценты,
    прошедшие секунды и оценка остатка по наблюдаемой скорости. Вызовы
    ограничены ~20 Гц, чтобы длинные циклы не тормозили.
    """

    def __init__(self, total: int, *, width: int = 26,
                 label: str = "") -> None:
        self.total = max(int(total), 1)
        self.width = width
        self.label = label
        self.value = 0
        self.t0 = time.time()
        self._last_print = 0.0

    def update(self, value: int, *, label: str = "") -> None:
        """Advance the bar to ``value`` (throttled repaint).

        ~RU~
        Сдвинуть бар к значению ``value`` (перерисовка с троттлингом).
        """
        self.value = min(int(value), self.total)
        now = time.time()
        if now - self._last_print < 0.05 and self.value < self.total:
            return
        self._last_print = now
        self._draw(label or self.label)

    def finish(self, *, label: str = "") -> None:
        """Force the bar to 100% and close the line.

        ~RU~
        Довести бар до 100% и закрыть строку.
        """
        self.value = self.total
        self._draw(label or self.label)
        print()

    def _draw(self, label: str) -> None:
        """Repaint the bar line in place (carriage-return rewrite).

        ~RU~
        Перерисовать строку бара на месте (перезапись через \\r).
        """
        frac = self.value / self.total
        filled = int(round(frac * self.width))
        if theme.color_on():
            bar_a = theme.STORM_PALETTE["indigo"]
            bar_b = theme.STORM_PALETTE["cyan"]
            cells = []
            for i in range(self.width):
                t = i / max(self.width - 1, 1)
                rgb = tuple(int(a + (b - a) * t) for a, b in zip(bar_a, bar_b))
                cells.append(theme.paint("\u2588", rgb) if i < filled
                             else theme.muted("\u2591"))
            bar = "".join(cells)
        else:
            bar = "#" * filled + "-" * (self.width - filled)
        pct = int(frac * 100)
        elapsed = time.time() - self.t0
        # ETA from the observed rate (valid once some work is done)
        eta = elapsed * (1.0 - frac) / max(frac, 1e-6)
        eta_s = f"~{eta:5.1f}s" if (frac > 0.01 and eta < 3600) else "  --  "
        sys.stdout.write(f"\r  {label[:34]:34s} {bar} {pct:3d}%  "
                         f"{elapsed:6.1f}s / {eta_s}   ")
        sys.stdout.flush()


class Spinner:
    """Small animated spinner for stages without internal progress.

    On a TTY a braille spinner animates in a background thread; without a
    TTY a single static line is printed. Use it as a context manager.

    ~RU~
    Небольшой анимированный спиннер для этапов без внутреннего прогресса.
    На TTY брайлевский спиннер крутится в фоновом потоке; без TTY печатается
    одна статичная строка. Используется как контекстный менеджер.
    """

    FRAMES = "\u280b\u2819\u2839\u2838\u283c\u2834\u2826\u2827\u2807\u280f"

    def __init__(self, label: str = "") -> None:
        self.label = label
        self._stop = False
        self._thread = None

    def __enter__(self) -> "Spinner":
        """Start the animation and return ``self`` for ``with`` blocks.

        ~RU~
        Запустить анимацию и вернуть ``self`` для блока ``with``.
        """
        if not sys.stdout.isatty():
            print(f"  ... {self.label}")
            return self
        import threading
        self._stop = False
        self.t0 = time.time()

        def spin() -> None:
            i = 0
            while not self._stop:
                fr = self.FRAMES[i % len(self.FRAMES)]
                col = theme.paint(fr, theme.get_theme()["accent"], bold=True)
                sys.stdout.write(f"\r  {col} {self.label}  {time.time() - self.t0:5.1f}s ")
                sys.stdout.flush()
                i += 1
                time.sleep(0.08)

        self._thread = threading.Thread(target=spin, daemon=True)
        self._thread.start()
        return self

    def __exit__(self, *exc) -> None:
        """Stop the animation and erase the spinner line.

        ~RU~
        Остановить анимацию и стереть строку спиннера.
        """
        self._stop = True
        if self._thread is not None:
            self._thread.join(timeout=1.0)
        if sys.stdout.isatty():
            sys.stdout.write("\r" + " " * 60 + "\r")
        sys.stdout.flush()


def ask(prompt: str, default: str = "") -> str:
    """Ask the user for a line; empty input returns ``default``.

    EOF and Ctrl+C degrade to ``default`` so the menu never crashes.

    ~RU~
    Запросить у пользователя строку; пустой ввод возвращает ``default``.
    EOF и Ctrl+C мягко возвращают ``default``, чтобы меню не падало.
    """
    try:
        raw = input(f"  {prompt}").strip()
        return raw if raw else default
    except (EOFError, KeyboardInterrupt):
        return ""


def ask_float(prompt: str, default: float) -> float:
    """Ask for a float (comma or dot accepted); invalid input keeps the default.

    ~RU~
    Запросить дробное число (запятая или точка); неверный ввод сохраняет
    значение по умолчанию.
    """
    raw = ask(prompt, "")
    if not raw:
        return default
    try:
        return float(raw.replace(",", "."))
    except ValueError:
        print(theme.warnc(i18n.t(f"  ! not a number, keeping {default}",
                                 f"  ! не число, оставляю {default}")))
        return default


def ask_int(prompt: str, default: int) -> int:
    """Ask for an integer; invalid input keeps the default.

    ~RU~
    Запросить целое число; неверный ввод сохраняет значение по умолчанию.
    """
    raw = ask(prompt, "")
    if not raw:
        return default
    try:
        return int(float(raw))
    except ValueError:
        print(theme.warnc(i18n.t(f"  ! not an integer, keeping {default}",
                                 f"  ! не целое число, оставляю {default}")))
        return default


def open_folder(path: str) -> None:
    """Open the results folder in the OS file manager (best effort).

    ~RU~
    Открыть папку результатов в файловом менеджере ОС (по возможности).
    """
    try:
        if sys.platform == "win32":
            os.startfile(path)  # type: ignore[attr-defined]
        elif sys.platform == "darwin":
            os.system(f'open "{path}"')
        else:
            opener = shutil.which("xdg-open")
            if opener:
                os.system(f'"{opener}" "{path}" > /dev/null 2>&1 &')
            else:
                print(theme.muted(i18n.t(
                    f"  (no file manager; the folder: {path})",
                    f"  (нет файлового менеджера; папка: {path})")))
    except Exception as exc:
        print(theme.warnc(i18n.t(f"  cannot open: {exc}",
                                 f"  не удалось открыть папку: {exc}")))
