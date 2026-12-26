# =====================================================================
# TorLab.lang -- bilingual (EN/RU) language switcher of the Julia clone.
#
# Convention (mirrors tor_lab.i18n of the Python shell): every docstring
# is written in TWO languages inside one comment block -- the English text
# first, then a line containing only `~RU~`, then the Russian mirror.
# The runtime switcher does not rewrite comments (impossible in Julia);
# instead, every USER-VISIBLE string goes through `tr(en, ru)` which picks
# the right half by the current language.
#
# Switch the language in any of three ways:
#   * environment variable `TOR_LANG=ru|en|both` (checked on first use);
#   * CLI flag `julia --project=. run.jl --lang ru`;
#   * programmatically `TorLab.set_language("ru")`.
#
# ~RU~
# TorLab.lang -- двуязычный (EN/RU) переключатель языка Julia-клона.
#
# Конвенция (зеркалит tor_lab.i18n Python-оболочки): каждый докстринг
# пишется на двух языках в одном комментарий-блоке -- сначала английский
# текст, затем строка только с `~RU~`, затем русский зеркальный текст.
# Переключатель во время исполнения не переписывает комментарии (в Julia
# это невозможно); вместо этого каждая ПОЛЬЗОВАТЕЛЬСКАЯ строка идёт через
# `tr(en, ru)`, выбирающую нужную половину по текущему языку.
#
# Переключить язык можно тремя способами:
#   * переменная окружения `TOR_LANG=ru|en|both` (читается при первом
#     использовании);
#   * флаг CLI `julia --project=. run.jl --lang ru`;
#   * программно `TorLab.set_language("ru")`.
# =====================================================================

"""
    TorLab.lang -- bilingual language switcher (ru / en / both)

English + Russian descriptions live side by side; see the header comment
of `src/lang.jl` for the full convention.

~RU~
TorLab.lang -- двуязычный переключатель языка (ru / en / both).
Английские и русские описания живут рядом; полная конвенция -- в
заголовочном комментарии `src/lang.jl`.
"""
module lang

export LANGS, RU_MARKER, DEFAULT_LANG, set_language, get_language,
       normalize_lang, tr

const LANGS = ("ru", "en", "both")
const RU_MARKER = "~RU~"
const DEFAULT_LANG = "both"

const LANG = Ref{String}("")

"""
    normalize_lang(x) -> String

Normalize any user-supplied language choice to one of LANGS: "ru", "en"
or "both"; unknown values raise ArgumentError.

~RU~
Нормализовать выбор языка к одному из LANGS: "ru", "en" или "both";
неизвестное значение даёт ArgumentError.
"""
function normalize_lang(x)::String
    s = lowercase(strip(string(x)))
    startswith(s, "ru") && return "ru"
    startswith(s, "en") && return "en"
    (s in ("both", "all", "bi", "bilingual")) && return "both"
    error("язык / language: ожидался один из $LANGS, получено «$x»")
end

"""
    set_language(x) -> String

Switch the display language (`ru`, `en` or `both`) and return the
normalized value. Every subsequent `tr(...)` uses it immediately.

~RU~
Переключить язык отображения (`ru`, `en` или `both`) и вернуть
нормализованное значение. Каждый последующий `tr(...)` применяет его
сразу.
"""
function set_language(x)::String
    LANG[] = normalize_lang(x)
    return LANG[]
end

"""
    get_language() -> String

Current display language; on first use the value comes from the
`TOR_LANG` environment variable, invalid values fall back to `both`.

~RU~
Текущий язык отображения; при первом использовании значение берётся из
переменной окружения `TOR_LANG`, неверное значение даёт `both`.
"""
function get_language()::String
    if isempty(LANG[])
        raw = get(ENV, "TOR_LANG", DEFAULT_LANG)
        LANG[] = try
            normalize_lang(raw)
        catch
            DEFAULT_LANG
        end
    end
    return LANG[]
end

"""
    tr(en, ru[, lng]) -> String

Pick one of the two inline strings by the current language: `both`
renders `"ru / en"` (the classic Tor - LAB look).

~RU~
Выбрать одну из двух строк по текущему языку: `both` даёт `"ru / en"`
(классический вид Tor - LAB).
"""
function tr(en::AbstractString, ru::AbstractString,
            lng::AbstractString=get_language())::String
    l = normalize_lang(lng)
    l == "ru" && return String(ru)
    l == "en" && return String(en)
    ru == en && return String(ru)
    return string(ru, " / ", en)
end

end # module lang
