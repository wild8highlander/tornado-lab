# TorLabAllInOne test suite (julia --project=. test/runtests.jl).
#
# The 35 regression self-tests (one check per advisor-reported bug) run
# through the same runner the CLI uses, wrapped in a @testset so
# `Pkg.test` semantics apply. Zero external dependencies besides the
# stdlib Test module.
#
# ~RU~
# Тестовый набор TorLabAllInOne (julia --project=. test/runtests.jl): те
# же 35 регрессионных селфтестов, что и в CLI, обёрнутые в @testset.

using Test

include(joinpath(@__DIR__, "..", "src", "TorLab.jl"))
using .TorLabAllInOne

st = run_selftests()

@testset "TorLabAllInOne regression suite ($(st["n_tests"]) checks)" begin
    @test st["n_tests"] == 35
    for row in st["results"]
        @test row["status"] == "PASS" || row["error"]
    end
    @test st["all_ok"] == true
end

if st["all_ok"]
    println("TorLabAllInOne runtests: ALL OK (35/35)")
else
    println("TorLabAllInOne runtests: FAILURES PRESENT")
    exit(1)
end
