# =====================================================================
# TorLab.configs -- the five standard run configs, JSON-loaded and
# strictly validated (mirror of tor_lab.configs).
# English: a config is a JSON file with `scaling` overrides and the `lab`
# block; unknown knobs or scenes fail fast with a bilingual message.
# ~RU~
# TorLab.configs -- пять стандартных конфигов прогона, загрузка из JSON и
# строгая валидация (зеркало tor_lab.configs). Конфиг -- JSON-файл с
# переопределениями `scaling` и блоком `lab`; неизвестная ручка или сцена
# мгновенно падает с двуязычным сообщением.
# =====================================================================

module configs

using ..lang: tr
using ..jsonx: jsonparse
using ..physics: SCALABLE_FIELDS, ScalingProfile, validate_profile!, si_config

export SCENE_ORDER, FORMAT_CHOICES, LabConfig, CONFIG_DIR,
       list_configs, load_config, validate_config, apply_scaling,
       cost_warnings, summary_lines

const SCENE_ORDER = ["full", "corkscrew", "kelvin", "needles",
                     "si_field", "storm_cinematic"]
const FORMAT_CHOICES = ["glb", "png", "svg", "stl", "obj"]

"Directory of the shipped configs (julia_torlab/configs). ~RU~ Папка
штатных конфигов (julia_torlab/configs)."
const CONFIG_DIR = joinpath(@__DIR__, "..", "configs")

"""
A fully validated lab run configuration (mirror of tor_lab LabConfig).

~RU~
Полностью провалидированная конфигурация прогона лаборатории (зеркало
LabConfig из tor_lab).
"""
Base.@kwdef mutable struct LabConfig
    name::String = "default"
    title::String = ""
    description::String = ""
    scaling::Dict{String,Any} = Dict{String,Any}()
    timeline_seconds::Int = 120
    scene_time_s::Float64 = 0.0
    scenes::Vector{String} = copy(SCENE_ORDER)
    formats::Vector{String} = ["glb", "png", "svg"]
    render_size::Int = 1024
    theme::String = "storm"
    source_path::String = ""
end

"""
Validate a raw config Dict and build the LabConfig from it (fail fast).

~RU~
Провалидировать сырой словарь конфига и собрать LabConfig (с быстрым
падением).
"""
function validate_config(raw::Dict{String,Any};
                         source_path::String="")::LabConfig
    name = get(raw, "name", isempty(source_path) ? "default" :
               split(basename(source_path), ".")[1])
    raw_scaling = get(raw, "scaling", Dict{String,Any}())
    scaling = Dict{String,Any}()
    for (key, value) in raw_scaling
        haskey(SCALABLE_FIELDS, key) || error(tr(
            "unknown scaling knob: $key",
            "неизвестный параметр масштаба: $key"))
        spec = SCALABLE_FIELDS[key]
        scaling[key] = try
            spec["kind"](value)
        catch
            error(tr("$key: expected $(spec["kind"])",
                     "$key: ожидался $(spec["kind"])"))
        end
    end
    lab = get(raw, "lab", Dict{String,Any}())
    cfg = LabConfig(name=String(name),
                    title=String(get(raw, "title", "")),
                    description=String(get(raw, "description", "")),
                    scaling=scaling,
                    timeline_seconds=Int(get(lab, "timeline_seconds", 120)),
                    scene_time_s=Float64(get(lab, "scene_time_s", 0.0)),
                    render_size=Int(get(lab, "render_size", 1024)),
                    theme=String(get(lab, "theme", "storm")),
                    source_path=source_path)
    scenes = get(lab, "scenes", nothing)
    cfg.scenes = scenes === nothing ? copy(SCENE_ORDER) : String.(scenes)
    for s in cfg.scenes
        s in SCENE_ORDER || error(tr("unknown scene: $s",
                                     "неизвестная сцена: $s"))
    end
    fmts = get(lab, "formats", ["glb", "png", "svg"])
    cfg.formats = [String(f) for f in fmts]
    for f in cfg.formats
        f in FORMAT_CHOICES || error(tr("unknown format: $f",
                                        "неизвестный формат: $f"))
    end
    (0 <= cfg.timeline_seconds <= 3600) || error(tr(
        "timeline_seconds must be within 0..3600",
        "timeline_seconds должен быть в диапазоне 0..3600"))
    (128 <= cfg.render_size <= 4096) || error(tr(
        "render_size must be within 128..4096",
        "render_size должен быть в диапазоне 128..4096"))
    return cfg
end

"All JSON files of the configs folder, sorted by name. ~RU~ Все JSON-файлы
папки configs, отсортированные по имени."
function list_configs()
    isdir(CONFIG_DIR) || return String[]
    return sort([joinpath(CONFIG_DIR, f) for f in readdir(CONFIG_DIR)
                 if endswith(f, ".json")])
end

"""
Load a built-in config by name (without .json) or any path to a JSON.

~RU~
Загрузить встроенный конфиг по имени (без .json) либо любой путь к JSON.
"""
function load_config(name_or_path::AbstractString)::LabConfig
    path = String(name_or_path)
    if !isfile(path)
        candidate = joinpath(CONFIG_DIR,
                             string(split(basename(path), ".")[1], ".json"))
        isfile(candidate) || error(tr(
            "config not found: $name_or_path",
            "конфиг не найден: $name_or_path"))
        path = candidate
    end
    raw = jsonparse(read(path, String))
    raw isa Dict || error(tr("config root must be an object",
                             "корень конфига должен быть объектом"))
    return validate_config(Dict{String,Any}(raw); source_path=path)
end

"Build the ScalingProfile of this config (validated overrides only).
~RU~ Собрать ScalingProfile конфига (только провалидированные
переопределения)."
function apply_scaling(cfg::LabConfig)::ScalingProfile
    prof = ScalingProfile(overrides=Dict{String,Any}(cfg.scaling))
    return validate_profile!(prof)
end

"Cost estimates of every non-default knob (warnings only, no caps).
~RU~ Оценки стоимости каждой нестандартной ручки (только предупреждения,
без потолков)."
function cost_warnings(cfg::LabConfig)
    using_physics = SCALABLE_FIELDS
    out = String[]
    for (key, value) in cfg.scaling
        spec = using_physics[key]
        mib = Float64(spec["cost"](value)) / (1024.0^2)
        mem = mib >= 1024.0 ? string(round(mib / 1024.0; digits=2), " GiB") :
              string(round(mib; digits=1), " MiB")
        warn = mib > 4096.0 ? "  [!] > 4 GiB" :
               mib > 512.0 ? "  [!] heavy run" : ""
        push!(out, "  $key = $value -> ~$mem intermediate buffers$warn")
    end
    return out
end

"Colored human-readable summary lines of the config. ~RU~ Цветные
человекочитаемые строки сводки конфига."
function summary_lines(cfg::LabConfig)
    lines = ["конфиг / config: $(cfg.name)" *
             (isempty(cfg.title) ? "" : " -- $(cfg.title)")]
    isempty(cfg.description) || push!(lines, "  $(cfg.description)")
    push!(lines, "  физическая шкала / timeline: $(cfg.timeline_seconds) с (1 Гц)")
    push!(lines, "  сцены / scenes: $(join(cfg.scenes, ", "))")
    push!(lines, "  форматы / formats: $(join(cfg.formats, ","))  " *
                 "render: $(cfg.render_size)px  тема: $(cfg.theme)")
    if isempty(cfg.scaling)
        push!(lines, "  масштаб / scaling: значения по умолчанию / defaults")
    else
        push!(lines, "  переопределения масштаба / scaling overrides:")
        for (k, v) in sort(collect(cfg.scaling); by=first)
            push!(lines, "    $k = $v")
        end
    end
    return lines
end

end # module configs
