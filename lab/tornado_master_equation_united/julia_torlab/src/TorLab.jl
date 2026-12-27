# =====================================================================
# TorLabAllInOne -- the Julia clone of the tornado master equation lab
# (multi-file layout of tornado_all_in_one.jl; full parity with the
# Python original: the 50-check unified task, the four engines, the
# SHA-256 anchor gate, the 35 regression self-tests and the staged CLI).
#
# English: same sections, same functions and the same verdicts as the
# single-file tornado_all_in_one.jl -- the sources below are the same
# section files, included in order inside one module.
#
# ~RU~
# TorLabAllInOne -- Julia-клон лаборатории мастер-уравнения торнадо
# (многофайловая раскладка tornado_all_in_one.jl; полная паритет с
# Python-оригиналом). Те же секции, те же функции и те же вердикты.
# =====================================================================
module TorLabAllInOne

include("numerics.jl")
include("solvers.jl")
include("core.jl")
include("task.jl")
include("engines.jl")
include("timeline.jl")
include("anchors.jl")
include("selftests.jl")
include("cli.jl")

export CorkscrewParams, SiConfig, ControlVector, ScalingProfile,
       unified_task, empirical_benchmark, master_verification,
       corkscrew_verification, precise_solver_verification,
       run_engine_comparison, comparison_console_table,
       run_selftests, main

end # module TorLabAllInOne
