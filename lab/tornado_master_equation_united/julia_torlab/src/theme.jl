# =====================================================================
# TorLab.theme -- Storm palette, ANSI decorations and the block banner.
# English: the same Storm / Midnight / Paper / Mono idea as the Python
# shell; truecolor ANSI, gradient painting, precise ANSI-Shadow block
# letters "TOR LAB", graceful degradation without a TTY.
# ~RU~
# TorLab.theme -- палитра Storm, ANSI-декорации и блочный баннер. Та же
# идея Storm / Midnight / Paper / Mono, что у Python-оболочки: truecolor
# ANSI, градиентная покраска, точные блочные буквы "TOR LAB" (ANSI Shadow),
# мягкая деградация без TTY.
# =====================================================================

module theme

using ..lang: tr, get_language

export STORM_PALETTE, paint, gradient, accent, accent2, muted, okc, warnc,
       failc, hr, section_header, banner_text, print_banner, color_on

const RESET = "\e[0m"
const BOLD = "\e[1m"
const DIM = "\e[2m"

STORM_PALETTE = Dict{Symbol,NTuple{3,Int}}(
    :bg_deep => (13, 17, 38), :indigo => (88, 96, 232),
    :violet => (167, 108, 245), :cyan => (60, 230, 232),
    :text => (226, 230, 245), :muted => (148, 158, 196),
    :ok => (92, 240, 168), :warn => (255, 196, 87), :fail => (255, 92, 118))

"""
    color_on() -> Bool

True when stdout can render ANSI colors (TTY and no TOR_LAB_NO_COLOR).

~RU~
True, если stdout умеет показывать ANSI-цвета (TTY и без
TOR_LAB_NO_COLOR).
"""
function color_on()::Bool
    get(ENV, "TOR_LAB_NO_COLOR", "") != "" && return false
    isa(stdout, Base.TTY) && return true
    return get(ENV, "FORCE_COLOR", "") != ""
end

fg(rgb::NTuple{3,Int}) = "\e[38;2;$(rgb[1]);$(rgb[2]);$(rgb[3])m"

"""
    paint(text, rgb; bold=false, dim=false) -> String

Wrap text in a truecolor foreground sequence (or leave it plain).

~RU~
Обернуть текст в truecolor-последовательность (или оставить как есть).
"""
function paint(text::AbstractString, rgb::Union{Nothing,NTuple{3,Int}};
               bold::Bool=false, dim::Bool=false)::String
    (rgb === nothing || !color_on()) && return String(text)
    pre = fg(rgb) * (bold ? BOLD : "") * (dim ? DIM : "")
    return string(pre, text, RESET)
end

"""
    gradient(text, rgb_a, rgb_b; bold=false) -> String

Paint each character along a linear RGB gradient (storm front look).

~RU~
Окрасить каждый символ вдоль линейного RGB-градиента (вид грозового
фронта).
"""
function gradient(text::AbstractString, a::NTuple{3,Int}, b::NTuple{3,Int};
                  bold::Bool=false)::String
    color_on() || return String(text)
    chars = collect(text)
    n = max(length(chars) - 1, 1)
    out = IOBuffer()
    for (i, ch) in enumerate(chars)
        t = (i - 1) / n
        rgb = (round(Int, a[1] + (b[1] - a[1]) * t),
               round(Int, a[2] + (b[2] - a[2]) * t),
               round(Int, a[3] + (b[3] - a[3]) * t))
        print(out, fg(rgb), bold ? BOLD : "", ch)
    end
    print(out, RESET)
    return String(take!(out))
end

accent(t; kw...) = paint(t, STORM_PALETTE[:cyan]; kw...)
accent2(t; kw...) = paint(t, STORM_PALETTE[:violet]; kw...)
muted(t) = paint(t, STORM_PALETTE[:muted]; dim=true)
okc(t; kw...) = paint(t, STORM_PALETTE[:ok]; kw...)
warnc(t; kw...) = paint(t, STORM_PALETTE[:warn]; kw...)
failc(t; kw...) = paint(t, STORM_PALETTE[:fail]; kw...)

hr(width::Int=64) = paint("─"^width, STORM_PALETTE[:indigo])

"""
    section_header(icon, title_ru, title_en="") -> String

A bold colored header line that honors the chosen language.

~RU~
Жирный цветной заголовок, учитывающий выбранный язык.
"""
function section_header(icon::AbstractString, title_ru::AbstractString,
                        title_en::AbstractString="")::String
    l = get_language()
    title = l == "en" && !isempty(title_en) ? title_en :
            (l == "ru" || isempty(title_en)) ? title_ru :
            "$title_ru  /  $title_en"
    return " " * accent2(" $icon $title"; bold=true)
end

# precise ANSI-Shadow block letters "TOR LAB" (a perfect rectangle, every
# line has the same visible width -- mirrored from tor_lab.theme)
_BANNER_ART = [
    "████████╗ ██████╗ ██████╗     ██╗      █████╗ ██████╗ ",
    "╚══██╔══╝██╔═══██╗██╔══██╗    ██║     ██╔══██╗██╔══██╗",
    "   ██║   ██║   ██║██████╔╝    ██║     ███████║██████╔╝",
    "   ██║   ██║   ██║██╔══██╗    ██║     ██╔══██║██╔══██╗",
    "   ██║   ╚██████╔╝██║  ██║    ███████╗██║  ██║██████╔╝",
    "   ╚═╝    ╚═════╝ ╚═╝  ╚═╝    ╚══════╝╚═╝  ╚═╝╚═════╝ ",
]
_BANNER_WIDTH = 54

"""
    banner_text() -> String

Plain-text banner art (no ANSI colors, every line equally wide).

~RU~
Чистый текст баннера (без ANSI-цветов, все строки одной ширины).
"""
banner_text() = join(_BANNER_ART, "\n")

"""
    print_banner(; animated=false) -> Nothing

Print the precise TOR LAB block banner with the Storm gradient, the
gradient rule, the emoji name line and a language-aware tagline.

~RU~
Напечатать точный блочный баннер TOR LAB с градиентом Storm, градиентной
линейкой, строкой-именем с эмодзи и подписью на выбранном языке.
"""
function print_banner(; animated::Bool=false)::Nothing
    name = "Tor - 🧪 LAB 🧫"
    tag = tr("master equation  -  precise solvers  -  Sculta 3D laboratory",
             "мастер-уравнение  -  точные решатели  -  3D-лаборатория Sculta")
    for line in _BANNER_ART
        println(gradient(line, STORM_PALETTE[:indigo], STORM_PALETTE[:cyan];
                         bold=true))
        animated && sleep(0.05)
    end
    println("  " * gradient("─"^_BANNER_WIDTH, STORM_PALETTE[:violet],
                            STORM_PALETTE[:indigo]))
    println("  " * gradient(name, STORM_PALETTE[:violet],
                            STORM_PALETTE[:cyan]; bold=true) *
            muted("   $tag"))
    return nothing
end

end # module theme
