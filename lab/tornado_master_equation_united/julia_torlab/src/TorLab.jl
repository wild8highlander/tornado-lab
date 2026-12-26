# =====================================================================
# TorLab -- the Julia clone of the tornado master equation lab.
#
# English: a zero-external-dependency Julia port of the Tor - LAB shell:
# the physics core letters (W/K/H/T2 + SI q*) mirrored from
# master_equation.py, the 1 Hz timeline with derived diagnostics, the
# five validated configs, the four standalone physics engines (own FFT),
# the compact unified verification, the bilingual summary report and the
# CLI. The Python core stays byte-identical -- this clone is an
# independent implementation verified against the same identities.
#
# ~RU~
# TorLab -- Julia-клон лаборатории мастер-уравнения торнадо. Клон без
# внешних зависимостей: физические буквы ядра (W/K/H/T2 + SI q*),
# зеркалящие master_equation.py, шкала 1 Гц с производными диагностиками,
# пять валидируемых конфигов, четыре самостоятельных физических движка
# (свой FFT), компактная единая проверка, двуязычный сводный отчёт и CLI.
# Python-ядро остаётся байт-в-байт неизменным -- клон независим и
# проверяется теми же тождествами.
# =====================================================================
module TorLab

include("lang.jl")
include("theme.jl")
include("jsonx.jl")
include("physics.jl")
include("timeline.jl")
include("engines.jl")
include("configs.jl")
include("verify.jl")
include("report_lite.jl")
include("runner.jl")
include("cli.jl")

# re-exports (the public API of the clone)
using .lang: set_language, get_language, tr
using .physics: CorkscrewParams, SiConfig, ScalingProfile, SCALABLE_FIELDS
using .configs: LabConfig, load_config, list_configs
using .runner: run_full, run_timeline_only, run_engines_only
using .verify: unified_verification, print_verification
using .engines: run_engine_comparison, comparison_console_table
using .cli: main

export set_language, get_language, tr, CorkscrewParams, SiConfig,
       ScalingProfile, SCALABLE_FIELDS, LabConfig, load_config,
       list_configs, run_full, run_timeline_only, run_engines_only,
       unified_verification, print_verification, run_engine_comparison,
       comparison_console_table, main

const LAB_VERSION = "2.0.0-julia"

end # module TorLab
