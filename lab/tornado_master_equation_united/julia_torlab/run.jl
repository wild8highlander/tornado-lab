# Tor - LAB (Julia clone) -- entry point of the multi-file tree.
#
# Usage (see src/cli.jl --help for the full list):
#   julia --project=. run.jl                     # everything, exit code 0/1
#   julia --project=. run.jl --verify-all        # the unified task (50 checks)
#   julia --project=. run.jl --benchmark         # the empirical benchmark
#   julia --project=. run.jl --engines           # the four physics engines
#   julia --project=. run.jl --selftest          # the 35 regression self-tests
#   julia --project=. run.jl --data-out DIR      # extract the embedded protocols
#
# Использование (полный список -- src/cli.jl --help):
#   julia --project=. run.jl                     # всё, код выхода 0/1
#   julia --project=. run.jl --verify-all        # единая задача (50 проверок)
#   julia --project=. run.jl --benchmark         # эмпирический бенчмарк
#   julia --project=. run.jl --engines           # четыре физических движка
#   julia --project=. run.jl --selftest          # 35 регрессионных селфтестов
#   julia --project=. run.jl --data-out DIR      # извлечь встроенные протоколы

include(joinpath(@__DIR__, "src", "TorLab.jl"))
using .TorLabAllInOne

TorLabAllInOne.main(ARGS)
