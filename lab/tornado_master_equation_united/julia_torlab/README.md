# TorLabAllInOne -- Julia clone of the tornado master equation lab

Multi-file layout of `tornado_all_in_one.jl` (full parity with the Python
original `tornado_all_in_one.py`). Zero external dependencies: Julia
stdlib only (SHA, Printf, Random). Julia >= 1.9 (tested on 1.10 LTS).

## Run

    julia --project=. run.jl                     # everything, exit code 0/1
    julia --project=. run.jl --verify-all        # the unified task (50 checks)
    julia --project=. run.jl --benchmark         # the empirical benchmark
    julia --project=. run.jl --engines           # the four physics engines
    julia --project=. run.jl --engines --engine-seconds 120
    julia --project=. run.jl --selftest          # the 35 regression self-tests
    julia --project=. run.jl --julia             # the native clone smoke stage
    julia --project=. run.jl --legacy            # build + verify + write anchors
    julia --project=. run.jl --data-out DIR      # extract the embedded protocols
    julia --project=. run.jl --scale si_grid_nr=160
    julia --project=. run.jl --help              # the full staged list

## Tests

    julia --project=. test/runtests.jl           # 35/35 regression checks

## Layout

    src/numerics.jl   SECTION 0  mixed-radix FFT, JSON, array helpers
    src/solvers.jl    SECTION 1  brentq, adaptive Gauss-Legendre, RK4, Jacobi
    src/core.jl       SECTION 2  letters, corkscrew closure, identities
    src/task.jl       SECTION 2  letter table, anchors, SI solver, benchmark,
                                 unified task, scaling console
    src/engines.jl    SECTION 3  four standalone physics engines (own FFT)
    src/timeline.jl   SECTION 4  1 Hz timeline diagnostics
    src/anchors.jl    SECTION 5-6 embedded protocols + SHA-256 gate
    src/selftests.jl  SECTION 7  the 35 regression self-tests
    src/cli.jl        SECTION 8  entry point and staged modes

# TorLabAllInOne -- Julia-клон лаборатории мастер-уравнения торнадо

Многофайловая раскладка `tornado_all_in_one.jl` (полная паритет с
Python-оригиналом `tornado_all_in_one.py`). Ноль внешних зависимостей:
только стандартная библиотека Julia. Julia >= 1.9 (проверено на 1.10 LTS).

## Запуск

    julia --project=. run.jl                     # всё, код выхода 0/1
    julia --project=. run.jl --verify-all        # единая задача (50 проверок)
    julia --project=. run.jl --selftest          # 35 регрессионных селфтестов

## Тесты

    julia --project=. test/runtests.jl           # 35/35 регрессионных проверок
