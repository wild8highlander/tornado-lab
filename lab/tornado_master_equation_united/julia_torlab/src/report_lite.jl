# =====================================================================
# TorLab.report_lite -- bilingual summary HTML report of the Julia clone.
#
# English: a self-contained index.html (no external files, no network)
# with inline SVG charts of the 1 Hz timeline and the engine comparison,
# the verification table, and a working RU/EN language switcher (every
# physics text is stored in both languages and follows the button, exactly
# like the full Python report).
# ~RU~
# TorLab.report_lite -- двуязычный сводный HTML-отчёт Julia-клона.
# Автономный index.html (без внешних файлов и сети) с инлайновыми
# SVG-графиками шкалы 1 Гц и сравнения движков, таблицей проверок и
# работающим переключателем RU/EN (каждый текст физики хранится на двух
# языках и следует кнопке -- как и в полном Python-отчёте).
# =====================================================================

module report_lite

using Printf: @sprintf
using ..lang: tr
using ..jsonx: jsonwrite

export build_summary_html

"HTML-escape for texts embedded into attributes/cells. ~RU~ HTML-экранирование
для текстов в атрибутах/ячейках."
esc(s::AbstractString) = replace(s, "&" => "&amp;", "<" => "&lt;",
                                 ">" => "&gt;", "\"" => "&quot;")

# ---------------------------------------------------------------------
# SVG chart of one or more series
# ---------------------------------------------------------------------

function _svg_line(series::Vector{Tuple{String,Vector{Float64},Vector{Float64},String}},
                   w::Int=720, h::Int=240)
    colors = ["#3ce6e8", "#a76cf5", "#5cf0a8", "#ffc457", "#ff5c76"]
    all_x = reduce(vcat, [s[2] for s in series])
    all_y = reduce(vcat, [s[3] for s in series])
    isempty(all_x) && return "<svg width='$w' height='40'/>"
    x0, x1 = minimum(all_x), maximum(all_x)
    y0, y1 = minimum(all_y), maximum(all_y)
    (x1 - x0) < 1e-12 && (x1 = x0 + 1.0)
    (y1 - y0) < 1e-12 && (y1 = y0 + 1.0)
    pad = 42
    sx(x) = pad + (x - x0) / (x1 - x0) * (w - pad - 12)
    sy(y) = h - 26 - (y - y0) / (y1 - y0) * (h - pad - 30)
    io = IOBuffer()
    print(io, "<svg viewBox='0 0 $w $h' style='width:100%;max-width:$(w)px'>")
    for g in 0:4
        yy = h - 26 - g * (h - pad - 30) / 4
        print(io, "<line x1='", pad, "' y1='", yy, "' x2='", w - 12,
              "' y2='", yy, "' stroke='rgba(148,158,196,.15)'/>")
    end
    for (i, (name, xs, ys, unit)) in enumerate(series)
        c = colors[mod1(i, length(colors))]
        pts = join(["$(round(sx(x); digits=2)),$(round(sy(y); digits=2))"
                    for (x, y) in zip(xs, ys)], " ")
        print(io, "<polyline points='", pts, "' fill='none' stroke='", c,
              "' stroke-width='2'/>")
        print(io, "<text x='", pad + 6 + (i - 1) * 170, "' y='14' fill='", c,
              "' font-size='12'>", name, "</text>")
    end
    print(io, "<text x='6' y='", pad - 8, "' fill='#949ec4' font-size='11'>",
          round(y1; digits=2), "</text>")
    print(io, "<text x='6' y='", h - 12, "' fill='#949ec4' font-size='11'>",
          round(y0; digits=2), "</text>")
    print(io, "</svg>")
    return String(take!(io))
end

# ---------------------------------------------------------------------
# the bilingual page
# ---------------------------------------------------------------------

"""
Build the bilingual summary index.html string.

~RU~
Собрать двуязычный сводный index.html строкой.
"""
function build_summary_html(res::Dict{String,Any},
                            rows::Vector{Dict{String,Any}},
                            tmeta::Dict{String,Any},
                            eng::Dict{String,Any},
                            cfg, summary::Dict{String,Any}, seed::Int)
    # series for the SVG charts
    t = [Float64(r["t_s"]) for r in rows]
    env50 = [Float64(r["envelope_r_50_m"]) for r in rows]
    core = [Float64(r["core_radius_diffusion_m"]) for r in rows]
    umax = [Float64(r["u_theta_max_ms"]) for r in rows]
    dp = [Float64(r["delta_p_min_pa"]) for r in rows]
    svg_env = _svg_line([("R_env 50%", t, env50, "m"),
                         ("R_fun 50%", t,
                          [Float64(r["funnel_r_50_m"]) for r in rows], "m")])
    svg_core = _svg_line([("R_c(t)", t, core, "m")])
    svg_wind = _svg_line([("u_max", t, umax, "m/s"),
                          ("dp_min", t, dp, "Pa")])
    eng_umax = _svg_line([(p["engine"],
                           Float64.(p["series"]["t_s"]),
                           Float64.(p["series"]["u_max_ms"]), "m/s")
                          for p in eng["engines"]])
    spec = [p for p in eng["engines"] if p["engine"] == "spectral"]
    law_t = spec[1]["series"]["t_s"]
    rc0 = eng["meta"]["rc0_m"]; nu = eng["meta"]["nu_m2_s"]
    svg_law = _svg_line([
        ("R_c law", Float64.(law_t),
         [sqrt(rc0^2 + 4nu * tt) for tt in law_t], "m"),
        ("spectral", Float64.(law_t),
         Float64.(spec[1]["series"]["r_core_m"]), "m")])

    checks_rows = join(["<tr class='$(c["ok"] ? "ok" : "bad")'><td>$(c["letter"])</td>" *
                        "<td class='it'>$(esc(c["identity"]))</td>" *
                        "<td class='ru-t' data-lang='ru'>$(esc(c["identity_ru"]))</td>" *
                        "<td>$(@sprintf("%.3e", c["abs_error"]))</td>" *
                        "<td>$(c["ok"] ? "OK" : "FAIL")</td></tr>"
                        for c in res["checks"]], "\n")

    eng_rows = join(["<tr><td><b>$(p["engine"])</b></td><td class='it ru-t' data-lang='ru'>$(esc(p["method_ru"]))</td>" *
                     "<td class='it en-t' data-lang='en'>$(esc(p["method_en"]))</td>" *
                     "<td>$(round(p["series"]["u_max_ms"][end]; digits=3))</td>" *
                     "<td>$(round(p["series"]["r_core_m"][end]; digits=3))</td></tr>"
                     for p in eng["engines"]], "\n")

    html = """
<!DOCTYPE html>
<html lang="ru">
<head>
<meta charset="utf-8">
<title>Tor - LAB (Julia) -- отчёт / report</title>
<style>
body { background:#0d1126; color:#e2e6f5; font-family:system-ui,sans-serif;
       margin:0; padding:24px; line-height:1.55; }
.wrap { max-width: 980px; margin: 0 auto; }
h1 { font-size: 26px; color: #3ce6e8; } h2 { font-size: 18px; color:#a76cf5; }
.card { background: rgba(24,30,66,.6); border:1px solid rgba(148,158,196,.22);
        border-radius: 14px; padding: 16px 18px; margin-top: 16px; }
table { width: 100%; border-collapse: collapse; font-size: 13.5px; }
th, td { padding: 6px 9px; border-bottom: 1px solid rgba(148,158,196,.12); text-align: left; }
th { color: #949ec4; } tr.ok td:last-child { color: #5cf0a8; font-weight: 700; }
tr.bad td:last-child { color: #ff5c76; font-weight: 700; }
.muted { color: #949ec4; } .mono { font-family: Consolas, monospace; }
.topbtns { float: right; }
.topbtns button { background: rgba(24,30,66,.6); color:#949ec4; border:1px solid rgba(148,158,196,.35);
  border-radius: 10px; padding: 6px 12px; cursor: pointer; }
.topbtns button:hover { color:#e2e6f5; border-color:#3ce6e8; }
.en-t { color:#949ec4; font-size: 12.5px; }
body[data-lang="en"] .ru-t { display: none; }
body[data-lang="ru"] .en-t { display: none; }
.banner-pre { color:#3ce6e8; font-size: 10px; white-space: pre; overflow-x: auto; }
</style>
</head>
<body data-lang="ru">
<div class="wrap">
<pre class="banner-pre">████████╗ ██████╗ ██████╗     ██╗      █████╗ ██████╗
╚══██╔══╝██╔═══██╗██╔══██╗    ██║     ██╔══██╗██╔══██╗
   ██║   ██║   ██║██████╔╝    ██║     ███████║██████╔╝
   ██║   ██║   ██║██╔══██╗    ██║     ██╔══██║██╔══██╗
   ██║   ╚██████╔╝██║  ██║    ███████╗██║  ██║██████╔╝
   ╚═╝    ╚═════╝ ╚═╝  ╚═╝    ╚══════╝╚═╝  ╚═╝╚═════╝ </pre>
<div class="topbtns"><button id="langbtn">RU → EN</button></div>
<h1>Tor - 🧪 LAB 🧫 <span style="font-size:14px;color:#949ec4">(Julia clone)</span></h1>
<p class="muted" id="tag">мастер-уравнение · точные решатели · 4 независимых движка · Julia</p>
<div class="card">
<h2 data-ru="Единая проверка (компакт)" data-en="Compact unified verification">Единая проверка (компакт)</h2>
<p class="muted" data-ru="Результат: $(res["all_ok"] ? "ALL OK" : "FAILURES") из $(res["n_checks"]) замкнутых тождеств; seed = $(seed)" data-en="Result: $(res["all_ok"] ? "ALL OK" : "FAILURES") of $(res["n_checks"]) closed identities; seed = $(seed)">Результат: $(res["all_ok"] ? "ALL OK" : "FAILURES") из $(res["n_checks"]) тождеств; seed = $(seed)</p>
<table><tr><th>letter</th><th data-ru="тождество (en)" data-en="identity (ru)">identity</th><th data-ru="тождество (ru)" data-en="тождество (en)">тождество (ru)</th><th>err</th><th data-ru="статус" data-en="status">статус</th></tr>
$(checks_rows)
</table>
</div>
<div class="card">
<h2 data-ru="Физическая шкала 1 Гц" data-en="Per-second physics timeline">Физическая шкала 1 Гц</h2>
<p class="muted">$(length(rows)) $(tr("rows", "строк")); колонок: $(length(keys(rows[1])))</p>
<h3 data-ru="Огибающая и воронка (м)" data-en="Envelope and funnel (m)">Огибающая и воронка (м)</h3>
$(svg_env)
<h3 data-ru="Диффузия ядра (м)" data-en="Core diffusion (m)">Диффузия ядра (м)</h3>
$(svg_core)
<h3 data-ru="Пиковый ветер и давление" data-en="Peak wind and pressure">Пиковый ветер и давление</h3>
$(svg_wind)
</div>
<div class="card">
<h2 data-ru="Четыре независимых движка" data-en="Four independent engines">Четыре независимых движка</h2>
<p class="muted" data-ru="Спектральный движок независимо воспроизводит закон ядра R_c^2 = R_c0^2 + 4 nu t." data-en="The spectral engine independently reproduces the core law R_c^2 = R_c0^2 + 4 nu t.">Спектральный движок независимо воспроизводит закон ядра.</p>
<h3 data-ru="Пиковый ветер по движкам (м/с)" data-en="Peak wind across engines (m/s)">Пиковый ветер по движкам</h3>
$(eng_umax)
<h3 data-ru="Закон ядра против спектрального движка (м)" data-en="Core law vs spectral engine (m)">Закон ядра против спектрального движка</h3>
$(svg_law)
<table><tr><th>engine</th><th data-ru="метод (ru)" data-en="method (ru)">метод (ru)</th><th data-ru="метод (en)" data-en="method (en)">method (en)</th><th>u_max final</th><th>r_core final</th></tr>
$(eng_rows)
</table>
</div>
<div class="card">
<h2 data-ru="Провенанс" data-en="Provenance">Провенанс</h2>
<p class="muted mono">shell=julia_torlab · config=$(cfg.name) · seed=$(seed) · rows=$(length(rows)) · engines=$(join(summary["engines"], ","))</p>
<p class="muted" data-ru="Отчёт собран автоматически Julia-клоном Tor LAB, работает офлайн." data-en="Report built automatically by the Tor LAB Julia clone, works offline.">Отчёт собран автоматически Julia-клоном Tor LAB, работает офлайн.</p>
</div>
</div>
<script>
let LANG = 'ru';
try { LANG = localStorage.getItem('torLabJuliaLang') || 'ru'; } catch (e) {}
function apply() {
  document.body.dataset.lang = LANG;
  document.querySelectorAll('[data-ru]').forEach(n => {
    n.textContent = LANG === 'ru' ? n.dataset.ru : n.dataset.en; });
  document.getElementById('langbtn').textContent = LANG === 'ru' ? 'RU → EN' : 'EN → RU';
  try { localStorage.setItem('torLabJuliaLang', LANG); } catch (e) {}
}
document.getElementById('langbtn').onclick = () => {
  LANG = LANG === 'ru' ? 'en' : 'ru'; apply(); };
apply();
</script>
</body>
</html>
"""
    return html
end

end # module report_lite
