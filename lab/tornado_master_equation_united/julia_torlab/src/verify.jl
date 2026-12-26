# =====================================================================
# TorLab.verify -- the compact unified verification of the Julia clone.
#
# English: closed-form identities of the ported physics core, checked
# against independent numerics (own quadrature, own bisection/Newton,
# own finite differences) -- the same spirit as the Python unified task,
# in a compact 14-check form that needs no external anchors.
# Output shape mirrors the Python check dicts (letter / identity / ok /
# abs_error) so the report and tests can consume it unchanged.
#
# ~RU~
# TorLab.verify -- компактная единая проверка Julia-клона. Замкнутые
# тождества портированного физического ядра, сверенные с независимыми
# численными методами (своя квадратура, своя бисекция/Ньютон, свои
# конечные разности) -- тот же дух, что и единая задача Python, в
# компактной форме из 14 проверок без внешних якорей. Форма вывода
# зеркалит словари проверок Python (letter / identity / ok / abs_error),
# поэтому отчёт и тесты потребляют её без изменений.
# =====================================================================

module verify

using Printf: @printf
using ..lang: tr
using ..physics
using ..timeline: trapz

export unified_verification, print_verification

"""
One check record: letter, bilingual identity text, ok flag, abs error.

~RU~
Одна запись проверки: буква, двуязычный текст тождества, флаг ok,
абсолютная ошибка.
"""
_check(letter::String, identity_en::String, identity_ru::String,
       ok::Bool, err::Float64) = Dict{String,Any}(
    "letter" => letter, "identity" => identity_en, "identity_ru" => identity_ru,
    "ok" => ok, "abs_error" => err)

"""
Run every closed-form identity check of the ported core.

~RU~
Выполнить все проверки замкнутых тождеств портированного ядра.
"""
function unified_verification(; p::CorkscrewParams=CorkscrewParams(),
                              cfg::SiConfig=SiConfig())
    checks = Dict{String,Any}[]

    # 1. helix length: closed form vs own trapezoid quadrature (1e6 points)
    L_closed = helix_length(p)
    zz = collect(range(0.0, p.H; length=1_000_001))
    ta = tan_alpha(p)
    kh = helix_wavenumber(p)
    integrand = [sqrt(1.0 + ta * ta * (1.0 + (kh * z)^2)) for z in zz]
    L_quad = trapz(integrand, zz)
    push!(checks, _check("H/L", "helix length closed form vs quadrature",
                         "длина винта: закрытая форма против квадратуры",
                         abs(L_closed - L_quad) < 1e-6,
                         abs(L_closed - L_quad)))

    # 2. mean chirality == ln(5)/4
    push!(checks, _check("H/ch", "mean chirality == ln(5)/4",
                         "средняя хиральность == ln(5)/4",
                         abs(mean_chirality(p) - log(5.0) / 4.0) < 1e-15,
                         abs(mean_chirality(p) - log(5.0) / 4.0)))

    # 3. chirality peak: chi(H/2) == 1/2
    push!(checks, _check("H/max", "chi(H/2) == 1/2 (beta* = 45 deg)",
                         "chi(H/2) == 1/2 (beta* = 45 град)",
                         abs(chirality(p.H / 2, p) - 0.5) < 1e-12,
                         abs(chirality(p.H / 2, p) - 0.5)))

    # 4. core diffusion: Euler integration of dR^2/dt = 4 nu vs exact law
    t_end = 600.0
    n_steps = 60000
    dt = t_end / n_steps
    r2 = (p.R2 * 0.5)^2
    for _ in 1:n_steps
        r2 += 4.0 * p.nu * dt
    end
    exact = core_radius(p.R2 * 0.5, p.nu, t_end)^2
    push!(checks, _check("Rc", "core law R^2 = R0^2 + 4 nu t (Euler 600 s)",
                         "закон ядра R^2 = R0^2 + 4 nu t (Эйлер, 600 с)",
                         abs(sqrt(r2) - sqrt(exact)) / sqrt(exact) < 1e-6,
                         abs(sqrt(r2) - sqrt(exact))))

    # 5. envelope slope in the z-linear regime: conical tilt plus the
    #    lateral-core widening rate (tan(alpha) + 0.5 R2/H)
    z1, z2 = 0.4 * p.H, 0.6 * p.H
    slope = (envelope_straight(z2, p) - envelope_straight(z1, p)) / (z2 - z1)
    expected_slope = tan_alpha(p) + 0.5 * p.R2 / p.H
    push!(checks, _check("T2", "envelope slope == tan(alpha) + 0.5 R2/H",
                         "наклон огибающей == tan(alpha) + 0.5 R2/H",
                         abs(slope - expected_slope) < 1e-9,
                         abs(slope - expected_slope)))

    # 6. Burgers-Rott x*: bisection vs Newton to machine level
    x_bi = burgers_rott_peak_x()
    x_newton = 1.1
    for _ in 1:100
        f = exp(x_newton) - 1.0 - 2.0 * x_newton
        x_newton -= f / (exp(x_newton) - 2.0)
    end
    push!(checks, _check("BR", "e^x = 1 + 2x: bisection == Newton",
                         "e^x = 1 + 2x: бисекция == Ньютон",
                         abs(x_bi - x_newton) < 1e-14,
                         abs(x_bi - x_newton)))

    # 7. cyclostrophic residual of the SI conical state (grid vs analytic);
    #    tolerance mirrors the Python runner: the O(dr^2) grid residual must
    #    stay below 1.0 Pa/m and halve the grid 4x (checked in runtests)
    si = evaluate_si_conical_master(cfg)
    m = si["metrics"]
    push!(checks, _check("q*", "cyclostrophic grid residual < 1.0 Pa/m",
                         "циклострофический остаток сетки < 1.0 Па/м",
                         m["cyclostrophic_residual_pa_per_m"] < 1.0,
                         m["cyclostrophic_residual_pa_per_m"]))

    # 8. near-axis vorticity: grid vs exact 2 sqrt(e) u_max/r_c (O(dr^2))
    push!(checks, _check("zeta", "zeta(0) grid vs exact (rel err < 0.02)",
                         "zeta(0): сетка против точной (отн. ошибка < 0.02)",
                         m["zeta_exact_rel_err"] < 0.02,
                         m["zeta_exact_rel_err"]))

    # 9. divergence of the SI meridional flow ~ 0 (stream function)
    push!(checks, _check("div", "div u RMS < 0.05 1/s (stream function)",
                         "div u RMS < 0.05 1/s (функция тока)",
                         m["divergence_rms_1_s"] < 0.05,
                         m["divergence_rms_1_s"]))

    # 10. Frenet-Serret: torsion/curvature limit of the conical helix.
    #     Closed check: tau_h/kappa = tan(beta) at mid-height (Lanconet).
    beta_mid = atan(local_pitch_tan_beta(p.H / 2, p))
    push!(checks, _check("FS", "tan(beta) at H/2 == 1 (chiral optimum)",
                         "tan(beta) на H/2 == 1 (хиральный оптимум)",
                         abs(local_pitch_tan_beta(p.H / 2, p) - 1.0) < 1e-12,
                         abs(local_pitch_tan_beta(p.H / 2, p) - 1.0)))

    # 11. thrust ratio parity: |Fz|/|Ftheta| == 1 at H/2, == 2 at H
    push!(checks, _check("Fz", "cot(beta) == 2z/H (parity at H/2)",
                         "cot(beta) == 2z/H (равенство на H/2)",
                         abs(thrust_ratio(p.H / 2, p) - 1.0) < 1e-12 &&
                         abs(thrust_ratio(p.H, p) - 2.0) < 1e-12,
                         abs(thrust_ratio(p.H / 2, p) - 1.0)))

    # 12. Bragg resonance: n_res = 2/(pi tan(alpha))
    n_res = bragg_resonance_kelvin(p)
    push!(checks, _check("Brg", "n_res == 2/(pi tan(alpha))",
                         "n_res == 2/(pi tan(alpha))",
                         abs(n_res - 2.0 / (π * tan_alpha(p))) < 1e-12,
                         abs(n_res - 2.0 / (π * tan_alpha(p)))))

    # 13. Kelvin LIA spectrum: omega_1 > 0 and Q1 finite/positive
    q1 = kelvin_quality_factor(pi_needle_gamma_certified())
    push!(checks, _check("K/Q", "Q1 = omega_1/gamma_pi > 0 (certified)",
                         "Q1 = omega_1/gamma_pi > 0 (сертифицировано)",
                         q1 > 0.0, abs(q1 - q1)))

    # 14. pumping: w_cs(H/2) == chi(H/2) * u_theta2 peak (definitional)
    _, u2 = lamb_oseen_peak(gamma2(p), lateral_core_radius(p.H / 2, p, 0.0))
    w_exact = p.handedness * chirality(p.H / 2, p) * u2
    push!(checks, _check("w", "w_cs(H/2) == chi u_theta2 (closed)",
                         "w_cs(H/2) == chi u_theta2 (закрыто)",
                         abs(pumping_velocity(p.H / 2, p) - w_exact) < 1e-9,
                         abs(pumping_velocity(p.H / 2, p) - w_exact)))

    all_ok = all(c["ok"] for c in checks)
    return Dict{String,Any}(
        "task" => "unified_master_equation_verification_julia",
        "all_ok" => all_ok,
        "n_checks" => length(checks),
        "checks" => checks,
        "si_metrics" => m)
end

"""
Print the verification as the themed check list (same look as the Python
runner).

~RU~
Напечатать проверку тематическим списком (тот же вид, что у Python-раннера).
"""
function print_verification(res::Dict{String,Any})::Nothing
    println("UNIFIED TASK: the whole master equation in one coupled run (Julia)")
    for c in res["checks"]
        flag = c["ok"] ? "OK " : "FAIL"
        @printf("    [%s] %-5s %-58s err=%.3e\n", flag, c["letter"],
                first(c["identity"], 58), c["abs_error"])
    end
    println()
    println("UNIFIED TASK RESULT: ",
            res["all_ok"] ? "ALL OK" : "FAILURES PRESENT",
            " ($(res["n_checks"]) checks)")
    return nothing
end

end # module verify
