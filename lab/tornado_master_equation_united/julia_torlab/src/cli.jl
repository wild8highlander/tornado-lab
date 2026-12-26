# =====================================================================
# TorLab.cli -- the command line of the Julia clone (zero dependencies).
#
# English: manual argument parsing (no ArgParse); mirrors the Python
# flags: --run-all, --config, --timeline, --engines, --engine-seconds,
# --verify, --lang, --version, --no-banner, --quiet, --help.
# ~RU~
# TorLab.cli -- командная строка Julia-клона (без зависимостей). Ручной
# разбор аргументов (без ArgParse); флаги зеркалят Python: --run-all,
# --config, --timeline, --engines, --engine-seconds, --verify, --lang,
# --version, --no-banner, --quiet, --help.
# =====================================================================

module cli

using ..lang: set_language, get_language, tr
using ..theme: print_banner, section_header, warnc, okc
using ..configs: LabConfig, load_config, list_configs, apply_scaling
using ..runner: run_full, run_timeline_only, run_engines_only
using ..physics: CorkscrewParams, SiConfig, si_config
using ..verify: unified_verification, print_verification

export main

const HELP_TEXT = """
Tor - 🧪 LAB 🧫 (Julia clone) -- оболочка лаборатории мастер-уравнения торнадо

Использование / usage:
  julia --project=. run.jl                     # справка / help
  julia --project=. run.jl --run-all           # полный прогон / full run
  julia --project=. run.jl --run-all --config fast_preview
  julia --project=. run.jl --timeline          # шкала 1 Гц / 1 Hz timeline
  julia --project=. run.jl --engines           # 4 независимых движка
  julia --project=. run.jl --engines --engine-seconds 120
  julia --project=. run.jl --verify            # только проверки / checks only
  julia --project=. run.jl --lang ru|en|both   # язык интерфейса / language
"""

"""
Parse ARGS and dispatch every flag (bilingual messages).

~RU~
Разобрать ARGS и диспатчить все флаги (двуязычные сообщения).
"""
function main(args::Vector{String}=ARGS)::Nothing
    run_all = timeline_only = engines_only = verify_only = false
    no_banner = quiet = false
    config_name = "default"
    engine_seconds = 60
    seed = 42
    i = 1
    while i <= length(args)
        a = args[i]
        if a == "--run-all"; run_all = true
        elseif a == "--timeline"; timeline_only = true
        elseif a == "--engines"; engines_only = true
        elseif a == "--verify"; verify_only = true
        elseif a == "--no-banner"; no_banner = true
        elseif a == "--quiet"; quiet = no_banner = true
        elseif a == "--config"
            i += 1; i <= length(args) || _die("--config ожидает имя")
            config_name = args[i]
        elseif a == "--engine-seconds"
            i += 1; i <= length(args) || _die("--engine-seconds ожидает число")
            engine_seconds = clamp(parse(Int, args[i]), 10, 600)
        elseif a == "--seed"
            i += 1; i <= length(args) || _die("--seed ожидает число")
            seed = parse(Int, args[i])
        elseif a == "--lang"
            i += 1; i <= length(args) || _die("--lang ожидает ru|en|both")
            set_language(args[i])
        elseif a == "--version"
            println("Tor LAB Julia clone 2.0.0; julia ", VERSION)
            println("physics core: master_equation.py (Python) -- ",
                    "порт, ядро не изменено")
            return nothing
        elseif a == "--help" || a == "-h"
            print(HELP_TEXT)
            return nothing
        else
            _die("неизвестный флаг / unknown flag: $a")
        end
        i += 1
    end

    if verify_only
        no_banner || print_banner()
        println()
        cfg = load_config(config_name)
        prof = apply_scaling(cfg)
        res = unified_verification(p=CorkscrewParams(),
                                   cfg=si_config(prof))
        print_verification(res)
        return nothing
    end

    if engines_only
        cfg = load_config(config_name)
        no_banner || print_banner()
        println()
        run_engines_only(cfg; seconds=engine_seconds, seed=seed)
        return nothing
    end

    if timeline_only
        cfg = load_config(config_name)
        no_banner || print_banner()
        println()
        run_timeline_only(cfg)
        return nothing
    end

    if run_all
        cfg = load_config(config_name)
        summary = run_full(cfg; seed=seed, no_banner=no_banner)
        println()
        println(section_header("✓", "Прогон завершён", "run finished"))
        if summary["all_ok"]
            println("  ", okc("ЕДИНАЯ ПРОВЕРКА: ALL OK"; bold=true))
        else
            println("  ", warnc("ЕДИНАЯ ПРОВЕРКА: FAILURES PRESENT"))
        end
        println("  ", tr("results folder", "папка результатов"),
                ": ", summary["run_dir"])
        return nothing
    end

    no_banner || print_banner()
    println()
    print(HELP_TEXT)
    return nothing
end

function _die(msg::AbstractString)::Nothing
    println(stderr, warnc("  ! $msg"))
    exit(2)
end

end # module cli
