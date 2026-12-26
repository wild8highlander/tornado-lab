# Tor - 🧪 LAB 🧫 (Julia clone) -- entry point.
#
# Usage (see src/cli.jl --help for the full list):
#   julia --project=. run.jl --run-all --config fast_preview
#   julia --project=. run.jl --timeline
#   julia --project=. run.jl --engines --engine-seconds 120
#   julia --project=. run.jl --verify
#   julia --project=. run.jl --lang ru|en|both
#
# Использование (полный список -- src/cli.jl --help):
#   julia --project=. run.jl --run-all --config fast_preview
#   julia --project=. run.jl --timeline
#   julia --project=. run.jl --engines --engine-seconds 120
#   julia --project=. run.jl --verify
#   julia --project=. run.jl --lang ru|en|both

include(joinpath(@__DIR__, "src", "TorLab.jl"))
using .TorLab

TorLab.main(ARGS)
