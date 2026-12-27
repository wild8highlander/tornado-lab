
# =========================================================================
# SECTION 8. Entry point: one command -- the full result.
#
#   julia tornado_all_in_one.jl                 # everything, exit code 0/1
#   julia tornado_all_in_one.jl --verify-all    # the unified task only
#   julia tornado_all_in_one.jl --benchmark     # model vs observed anchors
#   julia tornado_all_in_one.jl --legacy        # build + verify + write anchors
#   julia tornado_all_in_one.jl --engines       # the four physics engines
#   julia tornado_all_in_one.jl --selftest      # the regression suite only
#   julia tornado_all_in_one.jl --julia         # the native clone smoke stage
#   julia tornado_all_in_one.jl --data-out DIR  # extract the embedded protocols
# =========================================================================

const _HELP_TEXT = """
TORNADO MASTER EQUATION LAB -- all-in-one single file (Julia), zero external
dependencies: unified verification (50 checks), four physics engines,
regression suite, embedded anchor protocols with the SHA-256 gate.

Usage:
  julia tornado_all_in_one.jl                 everything, exit code 0/1
  julia tornado_all_in_one.jl --verify-all    the unified task only
  julia tornado_all_in_one.jl --benchmark     print the empirical benchmark only
  julia tornado_all_in_one.jl --legacy        build + verify + write anchor
                                              artifacts into a private directory
  julia tornado_all_in_one.jl --engines       run the four standalone engines
  julia tornado_all_in_one.jl --engine-seconds N   model seconds for --engines (default 10)
  julia tornado_all_in_one.jl --selftest      run the regression self-test suite only
  julia tornado_all_in_one.jl --julia         the native Julia clone smoke stage
  julia tornado_all_in_one.jl --data-dir DIR  override the embedded anchors with an
                                              external directory (corruption tests)
  julia tornado_all_in_one.jl --data-out DIR  extract the embedded protocols and
                                              the SHA256SUMS manifest into DIR and exit
  julia tornado_all_in_one.jl --scale NAME=VALUE   override a scalable knob (repeatable),
                                                   e.g. --scale si_grid_nr=160
  julia tornado_all_in_one.jl --json PATH     write the JSON report to PATH
  julia tornado_all_in_one.jl --no-selftest   skip the self-test suite in the default run
  julia tornado_all_in_one.jl --no-julia      skip the native clone stage in the default run
  julia tornado_all_in_one.jl --write-anchors with --legacy: allow rewriting differing anchors
  julia tornado_all_in_one.jl --help          this help

~RU~
ЛАБОРАТОРИЯ МАСТЕР-УРАВНЕНИЯ ТОРНАДО -- один файл (Julia), ноль внешних
зависимостей: единая проверка (50 проверок), четыре физических движка,
набор регрессионных селфтестов, встроенные якорные протоколы с
SHA-256-гейтом.

Использование:
  julia tornado_all_in_one.jl                 всё, код выхода 0/1
  julia tornado_all_in_one.jl --verify-all    только единая задача
  julia tornado_all_in_one.jl --benchmark     только эмпирический бенчмарк
  julia tornado_all_in_one.jl --legacy        собрать + проверить + записать якоря
  julia tornado_all_in_one.jl --engines       четыре самостоятельных движка
  julia tornado_all_in_one.jl --selftest      только селфтесты
  julia tornado_all_in_one.jl --data-out DIR  извлечь встроенные протоколы
  julia tornado_all_in_one.jl --scale NAME=VALUE  переопределить ручку масштаба
  julia tornado_all_in_one.jl --help          эта справка
"""

# ---------------------------------------------------------------------------
# argument parsing (the argparse subset the runner needs)
# ---------------------------------------------------------------------------
mutable struct _Args
    data_dir::Union{String,Nothing}
    data_out::Union{String,Nothing}
    verify_all::Bool
    benchmark::Bool
    legacy::Bool
    write_anchors::Bool
    engines::Bool
    engine_seconds::Int
    selftest::Bool
    no_selftest::Bool
    julia::Bool
    no_julia::Bool
    scale::Vector{String}
    json::Union{String,Nothing}
    help::Bool
end

_Args() = _Args(nothing, nothing, false, false, false, false, false, 10,
                false, false, false, false, String[], nothing, false)

_parse_args(argv::Vector{String}) = begin
    a = _Args()
    i = 1
    while i <= length(argv)
        arg = argv[i]
        if arg == "--data-dir" && i < length(argv)
            a.data_dir = argv[i+1]; i += 2
        elseif arg == "--data-out" && i < length(argv)
            a.data_out = argv[i+1]; i += 2
        elseif arg == "--verify-all"
            a.verify_all = true; i += 1
        elseif arg == "--benchmark"
            a.benchmark = true; i += 1
        elseif arg == "--legacy"
            a.legacy = true; i += 1
        elseif arg == "--write-anchors"
            a.write_anchors = true; i += 1
        elseif arg == "--engines"
            a.engines = true; i += 1
        elseif arg == "--engine-seconds" && i < length(argv)
            a.engine_seconds = parse(Int, argv[i+1]); i += 2
        elseif arg == "--selftest"
            a.selftest = true; i += 1
        elseif arg == "--no-selftest"
            a.no_selftest = true; i += 1
        elseif arg == "--julia"
            a.julia = true; i += 1
        elseif arg == "--no-julia"
            a.no_julia = true; i += 1
        elseif arg == "--scale" && i < length(argv)
            push!(a.scale, argv[i+1]); i += 2
        elseif arg == "--json" && i < length(argv)
            a.json = argv[i+1]; i += 2
        elseif arg == "--help" || arg == "-h"
            a.help = true; i += 1
        else
            error("argparse error: unrecognized argument: $arg " *
                  "(see --help)")
        end
    end
    return a
end

_run_engines_stage(seconds::Int; seed::Int=42, nu::Float64=1.0) = begin
    res = run_engine_comparison(seconds=seconds, seed=seed, nu=nu)
    for line in comparison_console_table(res)
        println(line)
    end
    return res
end

"""
    main_impl(argv) -> Int

The staged runner; returns the process exit code (0/1) instead of
exiting, so the self-tests can call it in-process.

~RU~
Постадийный запуск; возвращает код выхода процесса (0/1) вместо вызова
exit, чтобы селфтесты могли звать его внутри процесса.
"""
function main_impl(argv::Vector{String}=String[])::Int
    local args::_Args
    try
        args = _parse_args(argv)
    catch exc
        println(stderr, sprint(showerror, exc))
        return 2
    end

    if args.help
        print(_HELP_TEXT)
        return 0
    end

    actions = [args.verify_all, args.benchmark, args.legacy, args.engines,
               args.selftest, args.data_out !== nothing]
    default_run = !any(actions)

    local prof::ScalingProfile
    try
        prof = scaling_profile_from_pairs(args.scale)
    catch exc
        println(stderr, "argparse error: ", sprint(showerror, exc))
        return 2
    end

    report = Dict{String,Any}("runner" => RUNNER_VERSION,
                              "julia" => string(VERSION))
    verdicts = Bool[]

    # -- extract-only mode ------------------------------------------------
    if args.data_out !== nothing
        out = args.data_out
        mkpath(joinpath(out, "data"))
        data_dir = default_data_dir()
        for name in sort(collect(keys(_DATA_JSONS)))
            open(joinpath(out, "data", name), "w") do fh
                write(fh, _DATA_JSONS[name])
            end
        end
        gate = verify_embedded_data()
        open(joinpath(out, "SHA256SUMS.txt"), "w") do fh
            for r in gate["rows"]
                println(fh, r["sha256"], "  data/", r["file"])
            end
        end
        println("extracted: $out (data/ + SHA256SUMS.txt)")
        return 0
    end

    # -- data integrity gate ----------------------------------------------
    data_dir = args.data_dir === nothing ? default_data_dir() : args.data_dir
    embedded = args.data_dir === nothing
    if embedded
        println("DATA INTEGRITY: verifying the 7 embedded anchor protocols ...")
        gate = verify_embedded_data()
        println("  SHA-256 gate: ALL OK ($(length(gate["rows"])) files, " *
                "$(sum(r["bytes"] for r in gate["rows"])) bytes total)")
        report["data_integrity"] = Dict{String,Any}(
            "ok" => true, "files" => [r["file"] for r in gate["rows"]])
        push!(verdicts, true)
    end

    # -- benchmark ---------------------------------------------------------
    if args.benchmark
        println("\nEMPIRICAL BENCHMARK: model vs observed anchors ...")
        bench = empirical_benchmark(data_dir)
        print_benchmark(bench)
        report["benchmark"] = Dict{String,Any}("all_ok" => bench["all_ok"],
                                               "n_rows" => length(bench["rows"]))
        push!(verdicts, bench["all_ok"])
        return bench["all_ok"] ? 0 : 1
    end

    # -- legacy build+write --------------------------------------------------
    if args.legacy
        println("\nLEGACY RUN: build + verify + write anchor artifacts ...")
        out_text = _capture_stdout() do
            _legacy_run(data_dir; write=true, force=args.write_anchors)
        end
        print(out_text)
        ok = occursin("all_ok = true", out_text)
        report["legacy"] = Dict{String,Any}("ok" => ok)
        push!(verdicts, ok)
        return ok ? 0 : 1
    end

    # -- unified task --------------------------------------------------------
    if args.verify_all || default_run
        rep = unified_task(data_dir, prof, ControlVector())
        report["unified_task"] = Dict{String,Any}(
            "all_ok" => rep["all_ok"],
            "corkscrew" => rep["corkscrew"],
            "letters" => rep["letters"],
            "precise_solvers" => rep["precise_solvers"],
            "si_field" => rep["si_field"],
            "empirical_benchmark" => Dict{String,Any}(
                "all_ok" => rep["empirical_benchmark"]["all_ok"],
                "n_rows" => length(rep["empirical_benchmark"]["rows"])))
        push!(verdicts, rep["all_ok"])
        if args.verify_all
            return rep["all_ok"] ? 0 : 1
        end
    end

    # -- engines -------------------------------------------------------------
    if args.engines || default_run
        println("\nPHYSICS ENGINES: four independent formulations, one environment " *
                "(u_max=30 m/s, rc0=35 m, nu=1/Re) ...")
        seconds = max(1, Int(args.engine_seconds))
        eng = _run_engines_stage(seconds)
        report["engines"] = Dict{String,Any}("consensus" => eng["consensus"])
        push!(verdicts, abs(Float64(eng["consensus"]["spectral_core_law_ratio"]) - 1.0) < 0.05)
    end

    # -- self-tests ------------------------------------------------------------
    if args.selftest || (default_run && !args.no_selftest)
        println("\nSELF-TESTS: one check per regression ($(length(_SELFTESTS)) checks) ...")
        st = run_selftests()
        println("  self-tests: $(st["n_tests"] - st["n_failed"])/$(st["n_tests"]) PASS" *
                (st["all_ok"] ? "" : "  <-- FAILURES PRESENT"))
        report["selftests"] = Dict{String,Any}("all_ok" => st["all_ok"],
                                               "n_tests" => st["n_tests"],
                                               "n_failed" => st["n_failed"])
        push!(verdicts, st["all_ok"])
        if args.selftest
            return st["all_ok"] ? 0 : 1
        end
    end

    # -- Julia clone (native stage) ------------------------------------------
    if args.julia || (default_run && !args.no_julia)
        println("\nJULIA CLONE (native single-file stage, zero external deps) ...")
        jl = run_julia_stage()
        for (identity, ok, err) in jl["checks"]
            flag = ok ? "OK " : "FAIL"
            @printf("    [%s] %-44s err=%.3e\n", flag, identity, err)
        end
        println("  julia native stage: ", jl["ok"] ? "ALL OK" : "FAILURES",
                "  (julia ", jl["julia_version"], "; the clone travels as this file)")
        report["julia"] = Dict{String,Any}("ran" => true, "ok" => jl["ok"])
        push!(verdicts, jl["ok"])
    end

    all_ok = isempty(verdicts) ? true : all(verdicts)
    report["all_ok"] = all_ok
    if args.json !== nothing
        open(args.json, "w") do fh
            write(fh, jsonwrite(report; indent=1))
        end
        println("\nreport: ", args.json)
    end
    println("\nTORNADO ALL-IN-ONE RESULT: ", all_ok ? "ALL OK" : "FAILURES PRESENT")
    return all_ok ? 0 : 1
end

"""
    main(argv=ARGS)

CLI entry: run `main_impl` and exit with its code.

~RU~
Точка входа CLI: запускает main_impl и выходит с её кодом.
"""
function main(argv::Vector{String}=ARGS)
    exit(main_impl(argv))
end

# script execution (include-safe: running via `julia tornado_all_in_one.jl`)
if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
