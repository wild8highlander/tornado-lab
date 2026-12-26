# =====================================================================
# TorLab.timeline -- the 1 Hz physics timeline of the Julia clone.
#
# English: samples the solved tornado once per simulated second t = 0..T
# from the SAME closed forms as the Python shell (letters W/H/K/T2, the
# SI funnel/core, exact core diffusion, axial pumping) and appends the
# derived diagnostics (Stokes circulation, swirl ratio, core vorticity,
# enstrophy proxy, KE proxy, cyclostrophic deficit, EF class, funnel
# aspect). Column names and order are identical to
# tor_lab.telemetry.TIMELINE_COLUMNS (34 columns).
#
# ~RU~
# TorLab.timeline -- физическая шкала 1 Гц Julia-клона. Просэмплировать
# решённый торнадо раз в модельную секунду t = 0..T из ТЕХ ЖЕ замкнутых
# форм, что и Python-оболочка (буквы W/H/K/T2, SI-воронка/ядро, точная
# диффузия ядра, осевая накачка), добавив производные диагностики
# (циркуляция Стокса, отношение закрутки, завихренность ядра,
# прокси-энстрофия, прокси кинетической энергии, циклострофический
# дефицит, класс EF, аспект воронки). Имена и порядок колонок совпадают
# с tor_lab.telemetry.TIMELINE_COLUMNS (34 колонки).
# =====================================================================

module timeline

using Printf: @printf
using ..lang: tr
using ..physics
using ..jsonx: jsonwrite

export TIMELINE_Z_FRACTIONS, TIMELINE_COLUMNS, EXTENDED_COLUMNS,
       physics_timeline_row, physics_timeline, extend_timeline_row,
       save_timeline_csv, save_timeline_json, timeline_console_preview,
       trapz

const TIMELINE_Z_FRACTIONS = (0.05, 0.25, 0.50, 0.75, 0.95)

const BASE_COLUMNS = String[
    "t_s",
    "precession_omega_rad_s", "precession_phase_rad",
    "chirality_mid", "axis_offset_mid_m", "helix_phase_mid_rad",
    "kelvin_eta_mid_m", "kelvin_omega_rad_s",
    "envelope_r_05_m", "envelope_r_25_m", "envelope_r_50_m",
    "envelope_r_75_m", "envelope_r_95_m",
    "funnel_r_05_m", "funnel_r_25_m", "funnel_r_50_m",
    "funnel_r_75_m", "funnel_r_95_m",
    "si_rc_ground_m", "si_rc_top_m",
    "core_radius_diffusion_m", "pumping_w_mid_ms",
    "u_theta_max_ms", "zeta_axis_ground_1_s"]

const EXTENDED_COLUMNS = String[
    "circulation_gamma_m2_s", "swirl_ratio", "core_vorticity_1_s",
    "enstrophy_proxy_m2_s2", "ke_proxy_j_per_m_height", "delta_p_min_pa",
    "ef_class", "funnel_aspect_ratio"]

const TIMELINE_COLUMNS = vcat(BASE_COLUMNS, EXTENDED_COLUMNS)

"""
    trapz(y, x) -> Float64

Trapezoidal integral (own implementation, replaces numpy.trapz).

~RU~
Интеграл трапециями (своя реализация, вместо numpy.trapz).
"""
function trapz(y::AbstractVector{<:Real}, x::AbstractVector{<:Real})::Float64
    s = 0.0
    for i in 1:length(y)-1
        s += 0.5 * (y[i] + y[i+1]) * (x[i+1] - x[i])
    end
    return s
end

"""
One per-second snapshot of the solved physics (closed forms only) -- a
faithful mirror of tor_lab.telemetry.physics_timeline_row.

~RU~
Один покадровый снимок решённой физики за секунду (только закрытые
формы) -- точное зеркало tor_lab.telemetry.physics_timeline_row.
"""
function physics_timeline_row(t::Float64, p::CorkscrewParams,
                              cfg::SiConfig, cache::Dict{String,Any})
    row = Dict{String,Any}()
    row["t_s"] = isinteger(t) ? Int(round(t)) : round(t; digits=3)

    # letter W: precession phase of the tilted axis about the vertical
    omega_p = precession_omega(p)
    row["precession_omega_rad_s"] = round(omega_p; digits=6)
    row["precession_phase_rad"] = round(mod(omega_p * t, 2π); digits=6)

    # letter H: helix phase and lateral axis offset at mid-height
    z_mid = 0.5 * p.H
    row["chirality_mid"] = round(chirality(z_mid, p); digits=6)
    ax = screw_axis(z_mid, t, p)
    row["axis_offset_mid_m"] = round(hypot(ax[1], ax[2]); digits=4)
    row["helix_phase_mid_rad"] = round(mod(helix_phase(z_mid, t, p), 2π); digits=6)

    # letter K: bending Kelvin wave at mid-height
    eta = p.A_snake * straight_axis_offset(z_mid, p) *
          sin(helix_wavenumber(p) * z_mid - flexural_wave_frequency(p) * t)
    row["kelvin_eta_mid_m"] = round(eta; digits=4)
    row["kelvin_omega_rad_s"] = round(flexural_wave_frequency(p); digits=6)

    # letter T2: envelope radii at fixed height fractions (viscous growth)
    for frac in TIMELINE_Z_FRACTIONS
        zz = frac * p.H
        r_env = envelope_straight(zz, p, t)
        row[envelope_key(frac)] = round(r_env; digits=4)
    end

    # SI balanced branch: condensation funnel and core (interpolated in z)
    for frac in TIMELINE_Z_FRACTIONS
        z_val = frac * cfg.z_top_m
        row[funnel_key(frac)] = round(cache["interp"](z_val); digits=4)
    end
    row["si_rc_ground_m"] = round(cache["r_core"][1]; digits=3)
    row["si_rc_top_m"] = round(cache["r_core"][end]; digits=3)

    # exact NS core diffusion: R_c^2(t) = R_c0^2 + 4 nu t
    row["core_radius_diffusion_m"] =
        round(core_radius(p.R2 * 0.5, p.nu, t); digits=4)

    # axial pumping at mid-height (chiral conversion of azimuthal speed)
    row["pumping_w_mid_ms"] = round(pumping_velocity(z_mid, p, t); digits=4)

    # peak tangential wind and axis vorticity (steady balanced state)
    row["u_theta_max_ms"] = round(cache["u_theta_max"]; digits=4)
    row["zeta_axis_ground_1_s"] = round(cache["zeta_axis_ground"]; digits=4)
    return row
end

envelope_key(frac) = "envelope_r_$(lpad(Int(round(frac * 100)), 2, "0"))_m"
funnel_key(frac) = "funnel_r_$(lpad(Int(round(frac * 100)), 2, "0"))_m"

"""
Add the derived diagnostic columns to one per-second timeline row
(mirror of tor_lab.diagnostics.extend_timeline_row).

~RU~
Добавить производные диагностические колонки в одну строку шкалы
(зеркало tor_lab.diagnostics.extend_timeline_row).
"""
function extend_timeline_row(row::Dict{String,Any},
                             p::CorkscrewParams, cfg::SiConfig)
    rc = Float64(get(row, "core_radius_diffusion_m", 0.0))
    u = Float64(get(row, "u_theta_max_ms", 0.0))
    r_env = Float64(get(row, "envelope_r_50_m", 0.0))
    r_env = r_env == 0.0 ? 1.0 : r_env
    r_fun = Float64(get(row, "funnel_r_05_m", 0.0))
    rho = cfg.rho_s

    gamma_core = (u > 0 && rc > 0) ? design_circulation(rc, u, rc) : 0.0
    row["circulation_gamma_m2_s"] = round(gamma_core; digits=4)
    row["swirl_ratio"] = round(
        gamma_core / max(2π * r_env * u, 1e-12); digits=5)
    row["core_vorticity_1_s"] = rc > 0 ?
        round(design_core_vorticity(u, rc); digits=5) : 0.0

    zeta_c = Float64(row["core_vorticity_1_s"])
    row["enstrophy_proxy_m2_s2"] = rc > 0 ?
        round(zeta_c * zeta_c * π * rc * rc; digits=3) : 0.0

    # KE proxy: rho/2 * INT u_theta^2 2 pi r dr over 0..3 r_c
    if rc > 0 && u > 0
        n = 49
        r_grid = collect(range(0.0, 3.0 * rc; length=n))
        u_grid = design_tangential_profile(r_grid, u, rc)
        integrand = [u_grid[i]^2 * r_grid[i] for i in 1:n]
        row["ke_proxy_j_per_m_height"] = round(π * rho * trapz(integrand, r_grid); digits=2)
    else
        row["ke_proxy_j_per_m_height"] = 0.0
    end

    # Fix (mirror of tor_lab/diagnostics.py): the "minimum" deficit is the
    # AXIS value (r = 0), not the value at r = rc. The old line reported
    # -499.7 Pa instead of the true axial minimum -1358 Pa (the committed
    # tornado_state anchor).
    dp = rc > 0 ? design_pressure_deficit(0.0, rho, u, rc) : 0.0
    row["delta_p_min_pa"] = round(dp; digits=3)

    ef_num, ef_label = ef_scale_class(u)
    row["ef_class"] = ef_num
    row["ef_label"] = ef_label

    row["funnel_aspect_ratio"] = r_fun > 0 ?
        round(cfg.z_top_m / max(r_fun, 1e-6); digits=3) : 0.0
    return row
end

"""
Sample the solved tornado once per simulated second, t = 0..seconds
(mirror of tor_lab.telemetry.physics_timeline). The SI profiles are
computed once on a 257-point z-grid and reused for every second;
`progress(done, total)` is called each second.

~RU~
Просэмплировать решённый торнадо раз в модельную секунду t = 0..seconds
(зеркало tor_lab.telemetry.physics_timeline). SI-профили считаются один
раз на сетке из 257 точек по z и переиспользуются; `progress(done, total)`
вызывается каждую секунду.
"""
function physics_timeline(p::CorkscrewParams, cfg::SiConfig;
                          seconds::Int=120,
                          progress::Union{Nothing,Function}=nothing)
    z_arr = collect(range(0.0, cfg.z_top_m; length=257))
    r_funnel = si_condensation_funnel_radius(z_arr, cfg)
    r_core = si_r_c_profile(z_arr, cfg)
    u_theta_max = si_u_max_profile(0.0, cfg)
    zeta_axis_ground = si_zeta_axis_exact(0.0, cfg)
    interp = z_val -> begin
        idx = clamp(Int(round(z_val / cfg.z_top_m * 256)) + 1, 1, 257)
        return r_funnel[idx]
    end
    cache = Dict{String,Any}("r_funnel" => r_funnel, "r_core" => r_core,
                             "interp" => interp,
                             "u_theta_max" => u_theta_max,
                             "zeta_axis_ground" => zeta_axis_ground)
    rows = Dict{String,Any}[]
    for t in 0:seconds
        row = physics_timeline_row(Float64(t), p, cfg, cache)
        push!(rows, extend_timeline_row(row, p, cfg))
        progress !== nothing && progress(t, seconds)
    end
    return rows
end

"""
Write the timeline as CSV with the fixed column order.

~RU~
Записать шкалу времени в CSV с фиксированным порядком колонок.
"""
function save_timeline_csv(rows::Vector{Dict{String,Any}}, path::AbstractString)
    mkpath(dirname(abspath(path)))
    open(path, "w") do fh
        println(fh, join(TIMELINE_COLUMNS, ","))
        for row in rows
            vals = [string(get(row, c, "")) for c in TIMELINE_COLUMNS]
            println(fh, join(vals, ","))
        end
    end
    return path
end

"""
Write the timeline as a self-describing JSON (columns + meta + rows).

~RU~
Записать шкалу времени в самодокументируемый JSON (колонки + мета + строки).
"""
function save_timeline_json(rows::Vector{Dict{String,Any}},
                            path::AbstractString; meta=Dict{String,Any}())
    mkpath(dirname(abspath(path)))
    payload = Dict{String,Any}(
        "description" => "raw per-second state of the solved tornado " *
                         "(closed forms of the master equation, 1 Hz)",
        "columns" => TIMELINE_COLUMNS,
        "n_rows" => length(rows),
        "meta" => meta,
        "rows" => rows)
    write(path, jsonwrite(payload))
    return path
end

"""
A small themed table: every 10th second of the timeline.

~RU~
Небольшая тематическая таблица: каждая десятая секунда шкалы.
"""
function timeline_console_preview(rows::Vector{Dict{String,Any}})::Nothing
    println("  t,s   R_env(50%),м  R_fun(50%),м  Rc.диф,м   w_mid,м/с  " *
            "eta_K,м   Дp_min,Па   EF")
    for row in rows
        mod(Int(row["t_s"]), 10) == 0 || continue
        @printf("  %4d   %10.2f   %11.2f   %7.3f   %8.3f  %7.3f  %9.1f  %5s\n",
                row["t_s"], row["envelope_r_50_m"],
                row["funnel_r_50_m"], row["core_radius_diffusion_m"],
                row["pumping_w_mid_ms"], row["kelvin_eta_mid_m"],
                row["delta_p_min_pa"], row["ef_label"])
    end
    println(tr("  rows total: $(length(rows)) (every second); columns: $(length(TIMELINE_COLUMNS))",
               "  всего строк: $(length(rows)) (каждую секунду); колонок: $(length(TIMELINE_COLUMNS))"))
    return nothing
end

end # module timeline
