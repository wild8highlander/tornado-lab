# =====================================================================
# TorLab.jl test suite (julia --project=. test/runtests.jl).
#
# English: the same spirit as tests/test_engines_ext.py -- schema,
# determinism, physical sanity, the core-law cross-check of the spectral
# engine, config validation, JSON round-trips and the closed-form
# identities of the ported physics core.
#
# ~RU~
# Тестовый набор TorLab.jl (julia --project=. test/runtests.jl). Тот же
# дух, что и tests/test_engines_ext.py -- схема, детерминизм, физическая
# разумность, перекрёстная проверка закона ядра спектральным движком,
# валидация конфигов, JSON-круговорот и замкнутые тождества портированного
# ядра.
# =====================================================================

using Test
using Random

include(joinpath(@__DIR__, "..", "src", "TorLab.jl"))
using .TorLab
using .TorLab.physics
using .TorLab.timeline
using .TorLab.engines
using .TorLab.jsonx
using .TorLab.configs
using .TorLab.verify
using .TorLab.lang: normalize_lang
using .TorLab.physics: si_config
using .TorLab.engines: engine_run
using .TorLab.physics: si_config

const SHORT = 20

@testset "TorLab.jl" begin
    @testset "physics: closed-form identities" begin
        p = CorkscrewParams()
        @test isapprox(mean_chirality(p), log(5.0) / 4.0; atol=1e-15)
        @test isapprox(chirality(p.H / 2, p), 0.5; atol=1e-12)
        @test isapprox(local_pitch_tan_beta(p.H / 2, p), 1.0; atol=1e-12)
        @test isapprox(envelope_slope_straight(p), tan_alpha(p); atol=1e-15)
        @test isapprox(thrust_ratio(p.H, p), 2.0; atol=1e-12)
        @test isapprox(burgers_rott_peak_x(), 1.2564312086261697; atol=1e-12)
        # core diffusion law
        @test isapprox(core_radius(25.0, 1.0, 600.0)^2, 25.0^2 + 2400.0;
                       atol=1e-9)
        # helix length: closed form vs own quadrature
        zz = collect(range(0.0, p.H; length=200_001))
        ta = tan_alpha(p); kh = helix_wavenumber(p)
        it = [sqrt(1.0 + ta * ta * (1.0 + (kh * z)^2)) for z in zz]
        @test isapprox(helix_length(p), trapz(it, zz); atol=1e-6)
        # gamma2 golden relation
        @test isapprox(gamma2(p), p.Gamma1 / PHI; rtol=1e-15)
    end

    @testset "physics: SI branch" begin
        cfg = SiConfig()
        si = evaluate_si_conical_master(cfg)
        m = si["metrics"]
        # O(dr^2) grid metrics, tolerance band mirrors the Python runner
        @test m["cyclostrophic_residual_pa_per_m"] < 1.0
        @test m["zeta_exact_rel_err"] < 0.02
        @test m["divergence_rms_1_s"] < 0.05
        # 2nd-order convergence: halving dr must cut the residual ~4x
        fine = evaluate_si_conical_master(SiConfig(nr=cfg.nr * 2))
        conv = m["cyclostrophic_residual_pa_per_m"] /
               max(fine["metrics"]["cyclostrophic_residual_pa_per_m"], 1e-15)
        @test 2.5 < conv < 6.0
        @test m["u_theta_max_ms"] >= cfg.u_max_ref - 1.0
        # funnel radius: zero below the LCL threshold, positive above
        @test si_condensation_funnel_radius(0.0, cfg) >= 0.0
        hi = SiConfig(u_max_ref=45.0)
        @test si_condensation_funnel_radius(0.0, hi) > 0.0
    end

    @testset "fft: correctness vs direct DFT" begin
        Random.seed!(1)
        x = randn(8) .+ 1im .* randn(8)
        a = copy(x)
        fft1d!(a)
        # direct O(n^2) DFT for comparison
        n = 8
        dft = [sum(x[j] * exp(-2im * π * (j - 1) * (k - 1) / n)
                   for j in 1:n) for k in 1:n]
        @test maximum(abs.(a .- dft)) < 1e-9
        fft1d!(a, true)
        @test maximum(abs.(a .- x)) < 1e-12
        # 2D roundtrip
        M = randn(16, 16)
        A = fft2(M)
        invA = ifft2(A)
        @test maximum(abs.(real.(invA) .- M)) < 1e-10
    end

    @testset "timeline: schema and laws" begin
        rows = physics_timeline(CorkscrewParams(), SiConfig();
                                seconds=SHORT)
        @test length(rows) == SHORT + 1
        @test TIMELINE_COLUMNS ⊆ Set(keys(rows[1]))
        # core diffusion column follows R_c^2 = R_c0^2 + 4 nu t
        r20 = rows[end]["core_radius_diffusion_m"]
        @test isapprox(r20, sqrt(12.5^2 + 4.0 * SHORT); atol=5e-3)
        # every row carries an EF label and a nonnegative circulation
        @test all(r["circulation_gamma_m2_s"] >= 0.0 for r in rows)
        @test rows[end]["ef_label"] in ("sub-EF0", "EF0", "EF1", "EF2",
                                        "EF3", "EF4", "EF5")
        # Regression fix (mirror of tor_lab/diagnostics.py): the "minimum"
        # pressure deficit is the AXIS value (r = 0), about -1358 Pa for the
        # design wind; the old line evaluated it at r = rc (-499.7 Pa).
        expected_dp = design_pressure_deficit(0.0, SiConfig().rho_s, 30.0, 35.0)
        @test isapprox(rows[1]["delta_p_min_pa"], expected_dp; atol=1e-2)
        @test rows[1]["delta_p_min_pa"] < -1000.0
    end

    @testset "engines: schema, sanity, determinism" begin
        res = run_engine_comparison(seconds=SHORT, seed=42)
        @test [p["engine"] for p in res["engines"]] == ENGINE_ORDER()
        @test length(res["consensus"]["u_max_final_ms"]) == 4
        law = sqrt(35.0^2 + 4.0 * SHORT)
        @test isapprox(res["consensus"]["core_law_rc_m"], law; atol=1e-3)
        @test abs(res["consensus"]["spectral_core_law_ratio"] - 1.0) < 0.05
        # determinism of the spectral engine
        a = engine_run(SpectralDiffusionEngine(seconds=SHORT, seed=5))
        b = engine_run(SpectralDiffusionEngine(seconds=SHORT, seed=5))
        @test a["series"]["u_max_ms"] == b["series"]["u_max_ms"]
        # bounded moist-parcel spin-up
        bp = engine_run(BuoyantParcelEngine(seconds=SHORT, seed=17))
        @test 0.0 < maximum(bp["series"]["u_max_ms"]) < 120.0
        # filament stack keeps u_max*R near-constant
        vf = engine_run(VortexFilamentEngine(seconds=SHORT, seed=13))
        u0rc0 = vf["series"]["u_max_ms"][1] * vf["series"]["r_core_m"][1]
        u1rc1 = vf["series"]["u_max_ms"][end] * vf["series"]["r_core_m"][end]
        @test abs(u0rc0 - u1rc1) / u0rc0 < 0.35
    end

    @testset "json: parse/write roundtrip" begin
        src = "{\"a\": [1, 2.5, \"x\\n\", true, null], \"b\": {\"c\": -3}}"
        v = jsonparse(src)
        @test v["a"][1] == 1 && v["a"][2] == 2.5 && v["a"][3] == "x\n"
        @test v["a"][4] == true && v["a"][5] === nothing
        @test v["b"]["c"] == -3
        back = jsonparse(jsonwrite(v))
        @test back == v
        # sorted deterministic output
        @test jsonwrite(Dict("z" => 1, "a" => 2)) == "{\"a\":2,\"z\":1}"
    end

    @testset "configs: load and validate" begin
        cfg = load_config("fast_preview")
        @test cfg.name == "fast_preview"
        @test cfg.timeline_seconds > 0
        @test all(s -> s in SCENE_ORDER, cfg.scenes)
        prof = apply_scaling(cfg)
        cfg_si = si_config(prof)
        @test cfg_si.nr == 80  # fast_preview raises the SI grid to 80
        @test_throws ErrorException validate_config(Dict{String,Any}(
            "scaling" => Dict{String,Any}("no_such_knob" => 1)))
        @test_throws ErrorException load_config("__missing__")
    end

    @testset "verify: unified compact check" begin
        res = unified_verification()
        @test res["n_checks"] == 14
        @test res["all_ok"] == true
        for c in res["checks"]
            @test haskey(c, "letter") && haskey(c, "identity") &&
                  haskey(c, "identity_ru")
        end
    end

    @testset "lang: switcher" begin
        set_language("ru")
        @test get_language() == "ru"
        @test tr("hello", "привет") == "привет"
        set_language("en")
        @test tr("hello", "привет") == "hello"
        set_language("both")
        @test occursin("привет", tr("hello", "привет"))
        @test occursin("hello", tr("hello", "привет"))
        @test_throws ErrorException normalize_lang("de")
        set_language(get(ENV, "TOR_LANG", "both"))
    end
end
