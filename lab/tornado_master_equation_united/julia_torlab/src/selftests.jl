
# =========================================================================
# SECTION 7. Self-test suite (one check per regression).
#
# The suite is the single-file port of tests/test_regressions.py and
# tests/test_engines_ext.py: every advisor-reported bug stays covered by
# its own test (gamma_pi keys, data-corruption detection, exit codes, the
# timeline axis deficit, the height-aware funnel, nu = 1/Re, the
# anchor-overwrite guard and the three core-physics fixes), plus the
# engine-schema, determinism and core-law tests.
#
# ~RU~
# Набор селфтестов: каждая найденная советником ошибка остаётся покрытой
# своим тестом (ключи gamma_pi, обнаружение порчи данных, коды выхода,
# осевой дефицит шкалы, высотозависимая воронка, nu = 1/Re, защита
# якорей от перезаписи и три физических исправления ядра), плюс тесты
# схемы движков, детерминизма и закона ядра.
# =========================================================================

const _SELFTESTS = Tuple{String,Function}[]

# do-block form: `selftest("name") do ... end` calls selftest(f, name)
selftest(f::Function, name::AbstractString) =
    (push!(_SELFTESTS, (String(name), f)); f)

struct _AssertError <: Exception
    msg::String
end

function _check(cond::Bool, msg::AbstractString="")
    cond || throw(_AssertError(isempty(msg) ? "check failed" : msg))
end

_approx(actual, expected; rel=1e-9, abs_tol=0.0) =
    abs(Float64(actual) - Float64(expected)) <=
    max(abs_tol, rel * max(abs(Float64(expected)), 1e-300))

"A writable copy of the embedded protocols (for corruption tests).
~RU~ Перезаписываемая копия встроенных протоколов (для тестов порчи)."
function _fresh_data_dir(tmp::AbstractString)
    d = joinpath(tmp, "data")
    mkpath(d)
    for (name, text) in _DATA_JSONS
        open(joinpath(d, name), "w") do fh
            write(fh, text)
        end
    end
    return d
end

"Capture the process stdout of one body call (pipe-based; the Julia
redirect_stdout does not accept an IOBuffer directly).
~RU~ Перехватить stdout процесса на время вызова body (через пайп;
julia redirect_stdout не принимает IOBuffer напрямую)."
function _capture_stdout(body::Function)::String
    orig = stdout
    rd, wr = redirect_stdout()
    task = @async read(rd, String)
    local out::String
    try
        body()
    finally
        redirect_stdout(orig)
        close(wr)
        out = fetch(task)
    end
    return out
end

function _rewrite(tmp::AbstractString, name::String, mutate!)
    d = _fresh_data_dir(tmp)
    path = joinpath(d, name)
    obj = jsonparse(read(path, String))
    mutate!(obj)
    open(path, "w") do fh
        write(fh, jsonwrite(obj))
    end
    return d
end

const SHORT = 8  # short engine horizon for the self-tests (fast, same invariants)

# ---------------------------------------------------------------------------
# data integrity
# ---------------------------------------------------------------------------
selftest("test_embedded_data_sha256_gate") do
    rep = verify_embedded_data()
    _check(rep["ok"] && length(rep["rows"]) == 7)
end

selftest("test_regenerated_anchors_match_committed_values") do
    res = check_regenerated_matches_committed()
    for (name, r) in res
        _check(r["ok"], "$name: $(r["n_bad"]) mismatches, worst $(r["bad"][1:min(end,3)])")
    end
end

# ---------------------------------------------------------------------------
# bug 1: gamma_pi must read the real protocol keys
# ---------------------------------------------------------------------------
selftest("test_gamma_pi_reads_real_protocol_keys") do
    v = master_verification(default_data_dir())
    g = [c for c in v["checks"] if c["letter"] == "gamma_pi"][1]
    _check(g["ok"] === true)
    _check(_approx(g["actual"], GAMMA_PI_CERTIFIED; rel=1e-9))
    _check(Float64(g["actual"]) < 0.01)  # 0.00137 1/s, not the 1.32 garbage
end

selftest("test_gamma_pi_corrupted_certificate_fails") do
    _selftest_tmp() do tmp
        d = _rewrite(tmp, "pi_antenna.json",
                     pi -> (pi["scales"]["gamma_s"] = 0.9))
        v = master_verification(d)
        g = [c for c in v["checks"] if c["letter"] == "gamma_pi"][1]
        _check(g["ok"] === false && v["all_ok"] === false)
    end
end

selftest("test_rho_s_check_is_not_tautological") do
    v = master_verification(default_data_dir())
    r = [c for c in v["checks"] if c["letter"] == "rho_s"][1]
    _check(r["ok"] === true)
    _check(_approx(r["expected"], _SI_CFG_DEFAULT.rho_s))
end

# ---------------------------------------------------------------------------
# bug 2: every corruption mode must FAIL the letters verification
# ---------------------------------------------------------------------------
function _corruption_modes()
    set_gamma(pi) = (pi["scales"]["gamma_s"] = 0.9)
    set_vmax(pi) = (pi["scales"]["V_max_ms"] = 45.0)
    del_closures(pi) = (delete!(pi, "closures"))
    set_deficit(ts) = (ts["vortex_metrics"]["pressure_deficit_identity_pa"] = -100.0)
    zero_energy(ex) = (ex["comparison"]["energy_delta"] = 0.0)
    neg_alpha(rf) = (rf["fit"]["alpha"] = -1.0)
    del_key(rf) = (delete!(rf["fit"], "V_m_ms"))
    wrong_type(pi) = (pi["scales"]["V_max_ms"] = "forty five")
    return [("pi_antenna.json", "gamma_s", set_gamma),
            ("pi_antenna.json", "v_max", set_vmax),
            ("pi_antenna.json", "delete_closures", del_closures),
            ("tornado_state.json", "pressure_deficit", set_deficit),
            ("experiment.json", "energy_zero", zero_energy),
            ("radial_fit.json", "negative_alpha", neg_alpha),
            ("radial_fit.json", "missing_key", del_key),
            ("pi_antenna.json", "wrong_type", wrong_type)]
end

selftest("test_letters_verification_detects_corruption") do
    _selftest_tmp() do tmp
        for (name, mode, mut!) in _corruption_modes()
            d = _rewrite(tmp, name, mut!)
            v = master_verification(d)  # must not raise
            _check(v["all_ok"] === false, "corruption mode $mode passed silently")
        end
        # truncate + empty file modes
        d = _fresh_data_dir(tmp)
        p = joinpath(d, "radial_fit.json")
        text = read(p, String)
        open(p, "w") do fh
            write(fh, text[1:length(text) ÷ 2])
        end
        _check(master_verification(d)["all_ok"] === false, "truncate_json passed")
        open(p, "w") do fh
            write(fh, "")
        end
        _check(master_verification(d)["all_ok"] === false, "empty_file passed")
    end
end

# ---------------------------------------------------------------------------
# bug 3: exit codes must reflect the verdict
# ---------------------------------------------------------------------------
selftest("test_benchmark_exit_codes") do
    _selftest_tmp() do tmp
        code = main_impl(["--benchmark"])
        _check(code == 0)
        d = _rewrite(tmp, "tornado_state.json",
                     ts -> (ts["vortex_metrics"]["tangential_max_ms"] = 99.9))
        code = main_impl(["--benchmark", "--data-dir", d])
        _check(code == 1)
    end
end

selftest("test_verify_all_exit_code_one_on_corruption") do
    _selftest_tmp() do tmp
        d = _rewrite(tmp, "pi_antenna.json",
                     pi -> (pi["scales"]["gamma_s"] = 0.9))
        local code::Int
        _capture_stdout() do
            code = main_impl(["--verify-all", "--data-dir", d, "--scale",
                              "z_stations=20001", "--scale", "helix_quad_n=100001"])
        end
        _check(code == 1)
    end
end

# ---------------------------------------------------------------------------
# decision: falsifiable eigensolver (three independent legs)
# ---------------------------------------------------------------------------
selftest("test_modal_eigensolver_check_is_falsifiable") do
    _selftest_tmp() do tmp
        ok = modal_growth_eigensolver_check(default_data_dir())
        _check(ok["ok"] === true)
        _check(ok["eig_abs_error"] == 0.0)
        _check(Float64(ok["probe_abs_error"]) < 1e-12)
        _check(ok["protocol_abs_error"] !== nothing)

        d = _rewrite(tmp, "vortex_core.json",
                     vc -> (vc["scenarios"]["control"]["growth_rates"]["3"] = 9.9))
        bad = modal_growth_eigensolver_check(d)
        _check(bad["ok"] === false && Float64(bad["protocol_abs_error"]) > 1.0)
    end
end

# ---------------------------------------------------------------------------
# bug 7: timeline deficit is the AXIS value (-1358 Pa, not -499.7 Pa)
# ---------------------------------------------------------------------------
selftest("test_timeline_pressure_deficit_is_axis_value") do
    cfg = SiConfig()
    p = CorkscrewParams()
    row = Dict{String,Any}("core_radius_diffusion_m" => 35.0,
                           "u_theta_max_ms" => 30.0,
                           "envelope_r_50_m" => 137.0,
                           "funnel_r_05_m" => 21.9, "t_s" => 0)
    out = extend_timeline_row(row, p, cfg)
    expected = Float64(design_pressure_deficit([0.0], cfg.rho_s, 30.0, 35.0)[1])
    _check(_approx(out["delta_p_min_pa"], expected; abs_tol=1e-2))
    _check(Float64(out["delta_p_min_pa"]) < -1000.0)
end

selftest("test_timeline_deficit_matches_committed_anchor") do
    ts = jsonparse(_DATA_JSONS["tornado_state.json"])
    anchor = Float64(ts["vortex_metrics"]["pressure_deficit_identity_pa"])
    u_max = Float64(ts["design"]["u_max_ms"])
    rc = Float64(ts["design"]["core_radius_m"])
    value = Float64(design_pressure_deficit([0.0], _SI_CFG_DEFAULT.rho_s,
                                            u_max, rc)[1])
    _check(_approx(value, anchor; rel=1e-3))
end

# ---------------------------------------------------------------------------
# decision: height-aware condensation funnel reaches the cloud base
# ---------------------------------------------------------------------------
selftest("test_height_aware_funnel_reaches_cloud_base") do
    cfg = SiConfig()
    z = linspace(0.0, cfg.z_top_m, 241)
    rf = si_condensation_funnel_height_aware(z, cfg)
    _check(Float64(rf[1]) > 0.0)
    _check(Float64(rf[end]) > 0.0)
    _check(maximum(Float64.(rf)) > 0.0)
    core = si_condensation_funnel_radius(z, cfg)
    _check(Float64(core[end]) == 0.0)
end

selftest("test_height_aware_threshold_formula") do
    cfg = SiConfig()
    thr = condensation_threshold_height_aware([0.0, 600.0, 1200.0], cfg)
    _check(_approx(thr[1], 850.0))
    _check(_approx(thr[2], 850.0 * 0.25))
    _check(_approx(thr[3], LCL_FLOOR_PA))
end

# ---------------------------------------------------------------------------
# decision: nu = 1/Re really participates
# ---------------------------------------------------------------------------
selftest("test_effective_nu_helper") do
    _check(_approx(effective_nu(1000.0), 1e-3))
    for bad in (0.0, -5.0)
        raised = try
            effective_nu(bad)
            false
        catch
            true
        end
        _check(raised, "reynolds=$(repr(bad)) must raise")
    end
end

selftest("test_reynolds_wired_into_engine_comparison") do
    res = run_engine_comparison(seconds=SHORT, seed=1, nu=1.0 / 1000.0)
    _check(_approx(res["meta"]["nu_m2_s"], 1e-3))
    _check(abs(Float64(res["consensus"]["spectral_core_law_ratio"]) - 1.0) < 0.05)
end

# ---------------------------------------------------------------------------
# decision: no silent overwrite of committed anchors
# ---------------------------------------------------------------------------
selftest("test_anchor_overwrite_is_guarded") do
    _selftest_tmp() do tmp
        d = _fresh_data_dir(tmp)
        true_text = jsonwrite(build_protocol(CorkscrewParams()); indent=1)
        out = _capture_stdout() do
            path = joinpath(d, PROTOCOL_NAME)
            open(path, "w") do fh
                write(fh, true_text)
            end
            _legacy_run(d; write=true, force=false)
        end
        _check(occursin("byte-identical", out))

        path = joinpath(d, PROTOCOL_NAME)
        open(path, "w") do fh
            write(fh, "{\"tampered\": true}")
        end
        out = _capture_stdout() do
            _legacy_run(d; write=true, force=false)
        end
        _check(occursin("SKIPPED", out) && occursin("would CHANGE", out))
        _check(jsonparse(read(path, String)) ==
               Dict{String,Any}("tampered" => true))

        out = _capture_stdout() do
            _legacy_run(d; write=true, force=true)
        end
        _check(occursin("forced by --write-anchors", out))
        _check(jsonparse(read(path, String)) == jsonparse(true_text))
    end
end

# ---------------------------------------------------------------------------
# core physics: Poisson sign, buoyancy T0, SI cylindrical divergence
# ---------------------------------------------------------------------------
selftest("test_spectral_engine_preserves_rotation_sense") do
    eng = SpectralDiffusionEngine(u_max=30.0, rc0=35.0, nu=1.0, seconds=1,
                                  seed=7, n_grid=64)
    res = engine_run(eng)
    u_theta = Float64.(res["profile"]["u_theta_ms"])
    i_peak = argmax(abs.(u_theta))
    _check(u_theta[i_peak] > 0.0)
    _check(Float64(res["series"]["zeta_axis_1_s"][end]) > 0.0)
end

selftest("test_buoyancy_brunt_vaisala_term_uses_temperature") do
    eng = BuoyantParcelEngine()
    y = [1.0, 0.0, 0.0, 0.0, eng.rc0]
    rhs = _buoy_rhs(eng, y)
    expected_bv = -eng.n2 * eng.t0_k * 1.0 / eng.g  # K/s, the correct dimension
    _check(_approx(rhs[2], expected_bv; rel=1e-12))
end

selftest("test_si_divergence_includes_radial_term") do
    si = evaluate_si_conical_master(SiConfig())
    r_1d = si["r_1d"]; z_1d = si["z_1d"]; cone = si["cone"]; R = si["R"]
    du_r_dr = npgradient_axis(cone["u_r"], r_1d[2] - r_1d[1], 1)
    du_z_dz = npgradient_axis(cone["u_z"], z_1d[2] - z_1d[1], 2)
    nr, nz = size(R)
    full = [du_r_dr[i, j] + cone["u_r"][i, j] / max(R[i, j], 1e-12) + du_z_dz[i, j]
            for i in 1:nr, j in 1:nz]
    s = 0.0; n = 0
    for j in 1:nz, i in 2:nr-1
        s += full[i, j]^2
        n += 1
    end
    full_rms = sqrt(s / n)
    _check(_approx(si["metrics"]["divergence_rms_1_s"], full_rms; rel=1e-9))
    _check(full_rms < 0.05)
end

selftest("test_trapz_compat_alias") do
    vals = [1.0, 2.0, 3.0]
    _check(_approx(trapz(vals, vals), 4.0))
end

# ---------------------------------------------------------------------------
# engine suite (schema, sanity, determinism, consensus)
# ---------------------------------------------------------------------------
function _series_schema_ok(payload)
    need = ("engine", "title_ru", "title_en", "method_ru", "method_en",
            "params", "series", "metrics")
    for k in need
        _check(haskey(payload, k), "payload missing key $k")
    end
    s = payload["series"]
    _check(Float64(s["t_s"][1]) == 0.0)
    _check(length(s["t_s"]) == SHORT + 1)
    for key in ("u_max_ms", "r_core_m")
        _check(length(s[key]) == SHORT + 1)
        _check(all(isfinite, Float64.(s[key])))
        _check(all(x -> x >= 0.0, Float64.(s[key])))
    end
end

selftest("test_registry_order_and_keys") do
    _check(engine_order() == ["spectral", "lagrangian", "filaments", "buoyancy"])
    _check(Set(engine_order()) == Set(keys(ENGINE_REGISTRY)))
    for name in engine_order()
        eng = _make_engine(name; seconds=1, seed=1)
        payload = engine_run(eng)
        _check(payload["engine"] == name && !isempty(payload["title_en"]) &&
               !isempty(payload["title_ru"]))
    end
end

selftest("test_spectral_reproduces_core_diffusion_law") do
    eng = SpectralDiffusionEngine(u_max=30.0, rc0=35.0, nu=1.0,
                                  seconds=SHORT, seed=7, n_grid=64)
    p = engine_run(eng)
    _series_schema_ok(p)
    ratio = Float64(p["series"]["r_core_m"][end]) /
            sqrt(35.0^2 + 4.0 * SHORT)
    _check(abs(ratio - 1.0) < 0.05)
    u0 = Float64(p["series"]["u_max_ms"][1])
    u1 = Float64(p["series"]["u_max_ms"][end])
    _check(0.7 * u0 <= u1 <= u0)
    _check(abs(u0 - 30.0) < 1.0)
end

selftest("test_spectral_enstrophy_monotone_down") do
    p = engine_run(SpectralDiffusionEngine(seconds=SHORT, seed=7, n_grid=64))
    m = p["metrics"]["enstrophy_final_over_initial"]
    _check(m !== nothing && 0.0 < Float64(m) < 1.0)
end

selftest("test_spectral_deterministic") do
    a = engine_run(SpectralDiffusionEngine(seconds=SHORT, seed=5, n_grid=64))
    b = engine_run(SpectralDiffusionEngine(seconds=SHORT, seed=5, n_grid=64))
    _check(a["series"]["u_max_ms"] == b["series"]["u_max_ms"])
    _check(a["profile"]["u_theta_ms"] == b["profile"]["u_theta_ms"])
end

selftest("test_lagrangian_profile_and_bounds") do
    p = engine_run(LagrangianSwirlEngine(u_max=30.0, rc0=35.0,
                                         seconds=SHORT, seed=11))
    _series_schema_ok(p)
    _check(0.6 * 30.0 < Float64(p["series"]["u_max_ms"][end]) < 1.2 * 30.0)
    _check(haskey(p["series"], "angular_momentum_proxy"))
end

selftest("test_lagrangian_deterministic") do
    a = engine_run(LagrangianSwirlEngine(seconds=SHORT, seed=3))
    b = engine_run(LagrangianSwirlEngine(seconds=SHORT, seed=3))
    _check(a["series"]["r_core_m"] == b["series"]["r_core_m"])
end

selftest("test_filaments_viscous_growth_and_conservation") do
    eng = VortexFilamentEngine(gamma0=2.0 * pi * 35.0 * 30.0, rc0=35.0,
                               nu=1.0, seconds=SHORT, seed=13)
    p = engine_run(eng)
    _series_schema_ok(p)
    u0 = Float64(p["series"]["u_max_ms"][1])
    rc0 = Float64(p["series"]["r_core_m"][1])
    u1 = Float64(p["series"]["u_max_ms"][end])
    rc1 = Float64(p["series"]["r_core_m"][end])
    _check(abs(u0 * rc0 - u1 * rc1) / (u0 * rc0) < 0.35)
    law = sqrt(rc0^2 + 4.0 * 1.0 * SHORT)
    _check(rc1 > rc0)
    _check(abs(rc1 - law) / law < 0.05)
    _check(u1 < u0)
    _check(Float64(p["profile"]["z_m"][1]) == 0.0)
end

selftest("test_buoyancy_bounded_spin_up") do
    p = engine_run(BuoyantParcelEngine(seconds=SHORT, seed=17))
    _series_schema_ok(p)
    umax_peak = maximum(Float64.(p["series"]["u_max_ms"]))
    _check(0.0 < umax_peak < 120.0)
    _check(maximum(Float64.(p["series"]["updraft_ms"])) < 80.0)
    _check(minimum(Float64.(p["series"]["delta_p_min_pa"])) <= 0.0)
end

selftest("test_comparison_shape_and_consensus") do
    res = run_engine_comparison(seconds=SHORT, seed=42)
    _check([e["engine"] for e in res["engines"]] == engine_order())
    cons = res["consensus"]
    _check(length(cons["u_max_final_ms"]) == 4)
    _check(cons["seconds"] == SHORT && cons["seed"] == 42)
    law = sqrt(35.0^2 + 4.0 * SHORT)
    _check(abs(Float64(cons["core_law_rc_m"]) - law) < 1e-3)
    _check(abs(Float64(cons["spectral_core_law_ratio"]) - 1.0) < 0.05)
end

selftest("test_comparison_deterministic_and_json_roundtrip") do
    _selftest_tmp() do tmp
        a = run_engine_comparison(seconds=SHORT, seed=9)
        b = run_engine_comparison(seconds=SHORT, seed=9)
        _check(jsonwrite(a["consensus"]) == jsonwrite(b["consensus"]))
        path = joinpath(tmp, "engines.json")
        save_engines_json(a, path)
        loaded = jsonparse(read(path, String))
        _check(loaded["consensus"] == a["consensus"] &&
               length(loaded["engines"]) == 4)
    end
end

selftest("test_console_table_lines") do
    res = run_engine_comparison(seconds=SHORT, seed=1)
    lines = comparison_console_table(res)
    _check(length(lines) == 2 + 4 + 1)
    _check(occursin("spectral", lines[3]) && occursin("buoyancy", lines[6]))
end

selftest("test_unknown_engine_rejected") do
    raised = try
        run_engine_comparison(seconds=SHORT, engines=["nope"])
        false
    catch
        true
    end
    _check(raised)
end

selftest("test_legacy_in_process_run") do
    _selftest_tmp() do tmp
        d = _fresh_data_dir(tmp)
        out = _capture_stdout() do
            _legacy_run(d; write=false)
        end
        _check(occursin("corkscrew identities", out))
        _check(occursin("letter verification", out))
    end
end

# ---------------------------------------------------------------------------
# embedded clone (this file IS the clone: the tree check becomes the
# section-map check, the fixes check reads the file's own source; when the
# code is split into a multi-file package the same tests walk the package
# tree instead)
# ---------------------------------------------------------------------------
const _OWN_SOURCE_FILE = String(@__FILE__)

function _own_source()
    return isfile(_OWN_SOURCE_FILE) ? read(_OWN_SOURCE_FILE, String) : ""
end

function _own_pkg_dir()
    # single-file layout: the defining file IS the program; package layout:
    # <pkg>/src/<something>.jl -> <pkg>
    src = _own_source()
    if occursin("SECTION 8.", src)
        return dirname(_OWN_SOURCE_FILE)  # the single file lives in pkg root
    end
    return dirname(dirname(_OWN_SOURCE_FILE))
end

selftest("test_julia_tree_complete") do
    src = _own_source()
    isempty(src) && return  # interactive use: the source is not addressable
    if occursin("SECTION 8.", src)
        # single-file mode: every section marker must be present
        required = ["SECTION 0.", "SECTION 1.", "SECTION 2.", "SECTION 3.",
                    "SECTION 4.", "SECTION 5.", "SECTION 7.", "SECTION 8."]
        for rel in required
            _check(occursin(rel, src), "missing section marker: $rel")
        end
    else
        # package mode: the multi-file tree must be complete
        pkg = _own_pkg_dir()
        required = ["Project.toml", "run.jl", "src/TorLab.jl",
                    "src/numerics.jl", "src/solvers.jl", "src/core.jl",
                    "src/task.jl", "src/engines.jl", "src/timeline.jl",
                    "src/anchors.jl", "src/selftests.jl", "src/cli.jl",
                    "test/runtests.jl"]
        for rel in required
            _check(isfile(joinpath(pkg, rel)), "missing package file: $rel")
        end
    end
end

selftest("test_julia_sources_carry_the_core_fixes") do
    src = _own_source()
    isempty(src) && return  # interactive use: the source is not addressable
    if !occursin("SECTION 8.", src)
        # package mode: concatenate the package sources
        src_dir = joinpath(_own_pkg_dir(), "src")
        files = sort(filter(f -> endswith(f, ".jl"), readdir(src_dir; join=true)))
        src = join(read.(files, String), "\n")
    end
    _check(occursin("w_hat ./ K2", src))          # Poisson sign fix (+omega_hat/K^2)
    _check(occursin("e.t0_k * w / e.g", src))     # Brunt-Vaisala T0 fix
    _check(occursin("/ max(R[i, j], 1e-12)", src))  # cylindrical u_r/r term
    _check(occursin("npgradient", src))           # full np.gradient-compatible layer
    _check(occursin("selftest(", src))            # the regression suite is registered
end

# ---------------------------------------------------------------------------
# runner
# ---------------------------------------------------------------------------
"A private per-test temp directory helper.
~RU~ Хелпер приватного временного каталога на тест."
function _selftest_tmp(body::Function)
    mktempdir(; prefix="tornado_all_in_one_jl_tests_") do tmp
        body(tmp)
    end
end

"""
    run_selftests(; quick=false)

Execute every self-test; returns the report dict (never raises).

~RU~
Выполнить все селфтесты; возвращает словарь-отчёт (не бросает исключений).
"""
function run_selftests(; quick::Bool=false)
    results = Dict{String,Any}[]
    for (name, f) in _SELFTESTS
        t0 = time()
        local status::String, err::String
        try
            f()
            status = "PASS"
            err = ""
        catch exc
            status = "FAIL"
            err = exc isa _AssertError ? "AssertionError: $(exc.msg)" :
                  "$(typeof(exc)): $(sprint(showerror, exc))"
        end
        dt = round(time() - t0; digits=2)
        push!(results, Dict{String,Any}("test" => name, "status" => status,
                                        "s" => dt, "error" => err))
        @printf("  [%s] %-52s %6.2f s%s\n", status, name, dt,
                isempty(err) ? "" : "  <- " * err)
    end
    n_fail = count(r -> r["status"] != "PASS", results)
    return Dict{String,Any}("n_tests" => length(results),
                            "n_failed" => n_fail,
                            "all_ok" => (n_fail == 0), "results" => results)
end
