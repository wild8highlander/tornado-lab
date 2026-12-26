# =====================================================================
# TorLab.runner -- the one-command full run of the Julia clone.
#
# English: stages = (1) compact unified verification, (2) the 1 Hz physics
# timeline (CSV+JSON), (3) the 4-engine cross-check (JSON), (4) the
# bilingual summary HTML report (SVG charts, RU/EN switch), (5) the
# provenance manifest with SHA-256 (stdlib SHA). Output layout mirrors
# results/run_<stamp>/ of the Python shell.
#
# ~RU~
# TorLab.runner -- полный прогон Julia-клона одной командой. Этапы:
# (1) компактная единая проверка, (2) физическая шкала 1 Гц (CSV+JSON),
# (3) кросс-сравнение 4 движков (JSON), (4) двуязычный сводный HTML-отчёт
# (SVG-графики, переключатель RU/EN), (5) манифест провенанса с SHA-256
# (стдlib SHA). Раскладка результатов зеркалит results/run_<stamp>/
# Python-оболочки.
# =====================================================================

module runner

using Printf: @printf
using Dates: Dates, format, now
using SHA: sha256
using ..lang: tr
using ..theme
using ..jsonx: jsonwrite
using ..physics: CorkscrewParams, SiConfig, ScalingProfile, si_config
using ..configs: LabConfig, apply_scaling, summary_lines
using ..timeline: physics_timeline, save_timeline_csv, save_timeline_json,
                  timeline_console_preview, TIMELINE_COLUMNS
using ..verify: unified_verification, print_verification
using ..engines: run_engine_comparison, comparison_console_table,
                 save_engines_json
using ..report_lite: build_summary_html

export run_full, run_timeline_only, run_engines_only, sha256_text

"SHA-256 of a text string (manifest + fingerprints). ~RU~ SHA-256 строки
(манифест и отпечатки)."
sha256_text(s::AbstractString) = bytes2hex(sha256(s))

"""
Execute the complete Julia-clone pipeline and return the run summary.

~RU~
Выполнить полный конвейер Julia-клона и вернуть сводку прогона.
"""
function run_full(cfg::LabConfig; out_root::AbstractString="",
                  seed::Int=42, no_banner::Bool=false)
    project_dir = normpath(joinpath(@__DIR__, ".."))
    root = isempty(out_root) ? joinpath(project_dir, "results") : out_root
    stamp = Dates.format(Dates.now(), "yyyymmdd_HHMMSS")
    run_dir = joinpath(root, stamp)
    mkpath(joinpath(run_dir, "data"))
    mkpath(joinpath(run_dir, "logs"))
    log_path = joinpath(run_dir, "logs", "run.log")

    no_banner || print_banner()
    println(section_header("▶", "Полный прогон Julia-клона",
                           "full Julia-clone run"))
    for line in summary_lines(cfg)
        println("  ", line)
    end
    open(log_path, "w") do fh
        println(fh, "[0.000] run start: ", cfg.name, " seed=", seed)
    end

    prof = apply_scaling(cfg)
    cfg_si = si_config(prof)
    p = CorkscrewParams()
    summary = Dict{String,Any}("run_label" => stamp,
                               "config" => cfg.name, "seed" => seed,
                               "shell" => "julia_torlab")

    # -- [1/4] unified verification -------------------------------------
    println(section_header("✓", "Единая проверка (компакт)",
                           "compact unified verification"))
    res = unified_verification(p=p, cfg=cfg_si)
    print_verification(res)
    write(joinpath(run_dir, "data", "unified_verification.json"),
          jsonwrite(res))
    summary["unified_all_ok"] = res["all_ok"]
    summary["n_checks"] = res["n_checks"]

    # -- [2/4] physics timeline 1 Hz -------------------------------------
    println(section_header("∿", "Физическая шкала 1 Гц",
                           "per-second physics timeline"))
    rows = physics_timeline(p, cfg_si; seconds=cfg.timeline_seconds)
    tmeta = Dict{String,Any}("H_m" => p.H, "R1_m" => p.R1, "R2_m" => p.R2,
                             "nu_m2_s" => p.nu,
                             "z_top_m" => cfg_si.z_top_m,
                             "seconds" => cfg.timeline_seconds,
                             "grid" => Any[cfg_si.nr, cfg_si.nz])
    save_timeline_csv(rows, joinpath(run_dir, "data", "physics_timeline.csv"))
    save_timeline_json(rows, joinpath(run_dir, "data", "physics_timeline.json");
                       meta=tmeta)
    timeline_console_preview(rows)
    summary["timeline_rows"] = length(rows)

    # -- [3/4] independent engine comparison ------------------------------
    println(section_header("⚙", "Независимые физические движки",
                           "independent physics engines"))
    eng = run_engine_comparison(
        seconds=clamp(cfg.timeline_seconds, 10, 60), seed=seed,
        u_max=cfg_si.u_max_ref, rc0=cfg_si.r0_m, nu=p.nu, quality="high")
    for line in comparison_console_table(eng)
        println(line)
    end
    save_engines_json(eng, joinpath(run_dir, "data", "engines_report.json"))
    summary["engines"] = [e["engine"] for e in eng["engines"]]

    # -- [4/4] bilingual summary report + manifest ------------------------
    println(section_header("✦", "Сводный отчёт (двуязычный)",
                           "bilingual summary report"))
    html = build_summary_html(res, rows, tmeta, eng, cfg, summary, seed)
    report_path = joinpath(run_dir, "index.html")
    write(report_path, html)
    println("  ", tr("report", "отчёт"), ": ", report_path, " (",
            round(filesize(report_path) / 1e6; digits=2), " MB)")

    # provenance manifest with SHA-256 of every file
    files = Any[]
    for (root_dir, _, fs) in walkdir(run_dir)
        for f in fs
            fp = joinpath(root_dir, f)
            rel = relpath(fp, run_dir)
            push!(files, Dict{String,Any}(
                "path" => rel,
                "size" => filesize(fp),
                "sha256" => bytes2hex(sha256(read(fp)))))
        end
    end
    manifest = Dict{String,Any}(
        "run_label" => stamp, "seed" => seed, "shell" => "julia_torlab",
        "config" => cfg.name,
        "config_fingerprint_sha256" =>
            sha256_text(read(joinpath(run_dir, "data", "physics_timeline.csv"),
                             String)),
        "n_files" => length(files), "files" => files)
    write(joinpath(run_dir, "manifest.json"), jsonwrite(manifest))
    open(joinpath(run_dir, "SHA256SUMS.txt"), "w") do fh
        for f in files
            println(fh, f["sha256"], "  ", f["path"])
        end
    end
    summary["run_dir"] = run_dir
    summary["n_files"] = length(files)
    summary["all_ok"] = res["all_ok"]
    write(joinpath(run_dir, "data", "summary.json"), jsonwrite(summary))
    return summary
end

"The 1 Hz timeline alone (CSV+JSON+console preview). ~RU~ Только шкала
1 Гц (CSV+JSON+консольный превью)."
function run_timeline_only(cfg::LabConfig; out::AbstractString="out")
    prof = apply_scaling(cfg)
    cfg_si = si_config(prof)
    rows = physics_timeline(CorkscrewParams(), cfg_si;
                            seconds=cfg.timeline_seconds)
    save_timeline_csv(rows, joinpath(out, "physics_timeline.csv"))
    save_timeline_json(rows, joinpath(out, "physics_timeline.json"),
                       meta=Dict{String,Any}("seconds" => cfg.timeline_seconds))
    timeline_console_preview(rows)
    return rows
end

"The engine cross-check alone (console table + JSON). ~RU~ Только
сравнение движков (консольная таблица + JSON)."
function run_engines_only(cfg::LabConfig; seconds::Int=60,
                          out::AbstractString="out", seed::Int=42)
    prof = apply_scaling(cfg)
    cfg_si = si_config(prof)
    eng = run_engine_comparison(seconds=seconds, seed=seed,
                                u_max=cfg_si.u_max_ref, rc0=cfg_si.r0_m,
                                nu=1.0, quality="high")
    for line in comparison_console_table(eng)
        println(line)
    end
    path = save_engines_json(eng, joinpath(out, "engines_$(seconds)s.json"))
    println("  JSON: ", path)
    return eng
end

end # module runner
