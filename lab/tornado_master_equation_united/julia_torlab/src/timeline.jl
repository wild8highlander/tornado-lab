
# =========================================================================
# SECTION 4. Timeline diagnostics.
#
# Every column here is a *closed-form* identity of the core evaluated on
# the already-solved state -- no re-solving, no extra cost:
#   * circulation        Gamma(R) = 2 pi R u_theta(R)          (Stokes)
#   * swirl ratio        S = Gamma(R_env) / (2 pi R_env u_max)
#   * core vorticity     zeta(0) = 2 sqrt(e) u_max / r_c       (solid-core limit)
#   * enstrophy proxy    zeta_c^2 * pi r_c^2                    (core-area integral)
#   * kinetic energy     rho/2 INT u_theta^2 2 pi r dr          (Lamb-type profile)
#   * pressure deficit   Delta p(0) = -1/2 e rho u_max^2        (axis minimum)
#   * EF class           model u_max mapped onto the EF wind scale (proxy)
#   * funnel aspect      H_trunk / R_funnel(50%H)
#
# ~RU~
# Производные диагностики для физической шкалы 1 Гц. Каждая колонка --
# закрытая тождественность ядра, вычисленная на уже решённом состоянии.
# Отображение EF считает модельный пиковый ветер прокси 3-секундного
# порыва и везде помечается как таковое.
# =========================================================================

# EF (Enhanced Fujita) 3-second gust boundaries, m/s
const EF_BOUNDS = ((29.0, "EF0"), (38.0, "EF1"), (49.0, "EF2"), (60.0, "EF3"),
                   (74.0, "EF4"), (89.0, "EF5"))
const EF_LABELS = ("EF0", "EF1", "EF2", "EF3", "EF4", "EF5")

# Height-aware condensation threshold (user-approved model decision):
# the surface LCL pressure drop ramps to ~0 at the cloud base, because the
# ambient air there is at its lifted-condensation level (RH -> 100%), so any
# pressure deficit condenses. The floor prevents the geometric blow-up of
# sqrt(-ln(ratio)) as the ratio tends to zero.
const LCL_FLOOR_PA = 25.0

"""
    condensation_threshold_height_aware(z, cfg)

LCL pressure-drop threshold Delta p_LCL(z) with the cloud-base ramp:
``Delta p_LCL(z) = max(delta_lcl_pa * (1 - z/z_top)^2, LCL_FLOOR_PA)``:
the surface value ``delta_lcl_pa`` is calibrated against the surface
dewpoint depression, and the quadratic ramp encodes that the ambient air
approaches saturation at the cloud base (z_top).

~RU~
Порог перепада давления конденсации с высотным спадом: поверхностное
значение квадратично спадает к нулю у облачной базы, с нижним пределом
LCL_FLOOR_PA, защищающим от расходимости sqrt(-ln(ratio)).
"""
function condensation_threshold_height_aware(z, cfg::SiConfig)
    zz = max.(Float64.(z), 0.0)
    z_top = max(cfg.z_top_m, 1.0)
    ramp = clamp.(1.0 .- zz ./ z_top, 0.0, 1.0)
    return max.(cfg.delta_lcl_pa .* ramp .^ 2, LCL_FLOOR_PA)
end

"""
    si_condensation_funnel_height_aware(z, cfg)

Visible condensation funnel R_funnel(z) with the height-aware threshold:
same cyclostrophic deficit as the core solver, but the LCL threshold
decreases with height, so the funnel is no longer cut off near the
ground and reaches the cloud base: without the ramp the funnel died near
~300 m and never reached the 1200 m cloud.

~RU~
Видимая конденсационная воронка R_funnel(z) с высотозависимым порогом:
порог LCL спадает с высотой, поэтому воронка не обрывается у земли и
достигает облачной базы (без спада она исчезала уже к ~300 м).
"""
function si_condensation_funnel_height_aware(z, cfg::SiConfig)
    z_arr = Float64.(z)
    rc = si_r_c_profile(z_arr, cfg)
    um = si_u_max_profile(z_arr, cfg)
    p_axis = 0.5 * ℯ * cfg.rho_s .* (um .^ 2)
    thr = condensation_threshold_height_aware(z_arr, cfg)
    ratio = thr ./ max.(p_axis, 1e-12)
    r_funnel = zeros(Float64, length(z_arr))
    for i in eachindex(ratio)
        if ratio[i] < 1.0
            r_funnel[i] = rc[i] * sqrt(-log(clamp(ratio[i], 1e-12, 1.0)))
        end
    end
    return r_funnel
end

"Map a wind speed (m/s) onto the EF scale; below EF0 -> class -1.
~RU~ Сопоставить скорость ветра (м/с) шкале EF; ниже EF0 -> класс -1."
function ef_scale_class(u_max_ms::Real)
    cls = -1
    for (i, (lo, _label)) in enumerate(EF_BOUNDS)
        if u_max_ms >= lo
            cls = i - 1
        end
    end
    return cls, (cls >= 0 ? EF_LABELS[cls+1] : "sub-EF0")
end

"""
    extend_timeline_row(row, p, cfg)

Add the derived diagnostic columns to one per-second timeline row.
``p`` is the CorkscrewParams of the run, ``cfg`` the SiConfig (for rho_s
and z_top_m). Everything is computed from columns the row already has.

~RU~
Добавить производные диагностические колонки в одну строку шкалы.
``p`` -- CorkscrewParams прогона, ``cfg`` -- SiConfig (для rho_s и
z_top_m). Всё считается из колонок, которые в строке уже есть.
"""
function extend_timeline_row(row::Dict{String,Any}, p::CorkscrewParams,
                             cfg::SiConfig)
    rc = Float64(get(row, "core_radius_diffusion_m", 0.0))
    u = Float64(get(row, "u_theta_max_ms", 0.0))
    r_env = Float64(get(row, "envelope_r_50_m", 0.0))
    r_env = r_env == 0.0 ? 1.0 : r_env
    r_fun = Float64(get(row, "funnel_r_05_m", 0.0))  # near-ground condensation funnel
    rho = cfg.rho_s

    gamma_core = (u > 0 && rc > 0) ? design_circulation(rc, u, rc) : 0.0
    row["circulation_gamma_m2_s"] = round(gamma_core; digits=4)
    # core-to-envelope swirl compactness: Gamma(rc)/(2 pi R_env u_max) = rc/R_env
    row["swirl_ratio"] = round(gamma_core / max(2.0 * pi * r_env * u, 1e-12); digits=5)
    row["core_vorticity_1_s"] = rc > 0 ? round(design_core_vorticity(u, rc); digits=5) : 0.0

    zeta_c = row["core_vorticity_1_s"]
    row["enstrophy_proxy_m2_s2"] = rc > 0 ?
        round(zeta_c * zeta_c * pi * rc * rc; digits=3) : 0.0

    # kinetic-energy proxy: rho/2 * INT u_theta^2 2 pi r dr over 0..3 r_c
    if rc > 0 && u > 0
        r_grid = linspace(0.0, 3.0 * rc, 49)
        u_grid = design_tangential_profile(r_grid, u, rc)
        integrand = u_grid .^ 2 .* r_grid
        ke = pi * rho * trapz(integrand, r_grid)
        row["ke_proxy_j_per_m_height"] = round(ke; digits=2)
    else
        row["ke_proxy_j_per_m_height"] = 0.0
    end

    # Regression fix: the "minimum" deficit is the AXIS value (r = 0). The old
    # code evaluated it at r = rc, reporting -499.7 Pa instead of the true
    # axial minimum -1358 Pa (the committed tornado_state anchor).
    dp = rc > 0 ? design_pressure_deficit([0.0], rho, u, rc) : [0.0]
    row["delta_p_min_pa"] = round(Float64(dp[1]); digits=3)

    ef_num, ef_label = ef_scale_class(u)
    row["ef_class"] = ef_num
    row["ef_label"] = ef_label

    row["funnel_aspect_ratio"] = r_fun > 0 ?
        round(cfg.z_top_m / max(r_fun, 1e-6); digits=3) : 0.0
    return row
end

const EXTENDED_COLUMNS = [
    "circulation_gamma_m2_s", "swirl_ratio", "core_vorticity_1_s",
    "enstrophy_proxy_m2_s2", "ke_proxy_j_per_m_height", "delta_p_min_pa",
    "ef_class", "funnel_aspect_ratio",
]

# ---------------------------------------------------------------------------
# Data dictionary: every timeline column documented (ru + en + unit)
# ---------------------------------------------------------------------------

const TIMELINE_COLUMN_DOCS = [
    Dict("column" => "t_s", "ru" => "модельное время", "en" => "model time (1 Hz)", "unit" => "s"),
    Dict("column" => "precession_omega_rad_s", "ru" => "скорость прецессии наклонной оси (W)",
         "en" => "precession rate of the tilted axis (W)", "unit" => "rad/s"),
    Dict("column" => "precession_phase_rad", "ru" => "фаза прецессии Omega_p*t (mod 2pi)",
         "en" => "precession phase Omega_p*t (mod 2pi)", "unit" => "rad"),
    Dict("column" => "chirality_mid", "ru" => "хиральность винта на H/2",
         "en" => "corkscrew chirality at H/2", "unit" => "-"),
    Dict("column" => "axis_offset_mid_m", "ru" => "смещение оси A2 от вертикали на H/2",
         "en" => "lateral axis offset A2 at H/2", "unit" => "m"),
    Dict("column" => "helix_phase_mid_rad", "ru" => "фаза спирали psi(H/2,t) (mod 2pi)",
         "en" => "helix phase psi(H/2,t) (mod 2pi)", "unit" => "rad"),
    Dict("column" => "kelvin_eta_mid_m", "ru" => "Кельвиновская волна eta(H/2,t)",
         "en" => "Kelvin bending wave eta(H/2,t)", "unit" => "m"),
    Dict("column" => "kelvin_omega_rad_s", "ru" => "частота изгибной волны",
         "en" => "flexural wave frequency", "unit" => "rad/s"),
    Dict("column" => "envelope_r_05_m", "ru" => "радиус огибающей T2 на 5%H",
         "en" => "T2 envelope radius at 5%H", "unit" => "m"),
    Dict("column" => "envelope_r_25_m", "ru" => "радиус огибающей T2 на 25%H",
         "en" => "T2 envelope radius at 25%H", "unit" => "m"),
    Dict("column" => "envelope_r_50_m", "ru" => "радиус огибающей T2 на 50%H",
         "en" => "T2 envelope radius at 50%H", "unit" => "m"),
    Dict("column" => "envelope_r_75_m", "ru" => "радиус огибающей T2 на 75%H",
         "en" => "T2 envelope radius at 75%H", "unit" => "m"),
    Dict("column" => "envelope_r_95_m", "ru" => "радиус огибающей T2 на 95%H",
         "en" => "T2 envelope radius at 95%H", "unit" => "m"),
    Dict("column" => "funnel_r_05_m", "ru" => "радиус конденсационной воронки SI на 5%H (порог LCL зависит от высоты)",
         "en" => "SI condensation funnel radius at 5%H (height-aware LCL threshold)", "unit" => "m"),
    Dict("column" => "funnel_r_25_m", "ru" => "радиус воронки SI на 25%H (высотозависимый порог)",
         "en" => "SI funnel radius at 25%H (height-aware threshold)", "unit" => "m"),
    Dict("column" => "funnel_r_50_m", "ru" => "радиус воронки SI на 50%H (высотозависимый порог)",
         "en" => "SI funnel radius at 50%H (height-aware threshold)", "unit" => "m"),
    Dict("column" => "funnel_r_75_m", "ru" => "радиус воронки SI на 75%H (высотозависимый порог)",
         "en" => "SI funnel radius at 75%H (height-aware threshold)", "unit" => "m"),
    Dict("column" => "funnel_r_95_m", "ru" => "радиус воронки SI на 95%H (высотозависимый порог)",
         "en" => "SI funnel radius at 95%H (height-aware threshold)", "unit" => "m"),
    Dict("column" => "si_rc_ground_m", "ru" => "ядро r_c(0) SI-солвера у земли",
         "en" => "SI core radius r_c(0) at the ground", "unit" => "m"),
    Dict("column" => "si_rc_top_m", "ru" => "ядро r_c(z_top) SI-солвера",
         "en" => "SI core radius r_c(z_top)", "unit" => "m"),
    Dict("column" => "core_radius_diffusion_m",
         "ru" => "ядро точной диффузии R_c^2=R_c0^2+4 nu t",
         "en" => "exact NS core diffusion R_c^2=R_c0^2+4 nu t", "unit" => "m"),
    Dict("column" => "pumping_w_mid_ms", "ru" => "осевая накачка винта w(H/2,t)",
         "en" => "axial corkscrew pumping w(H/2,t)", "unit" => "m/s"),
    Dict("column" => "u_theta_max_ms", "ru" => "пиковая тангенциальная скорость (SI)",
         "en" => "peak tangential wind (SI)", "unit" => "m/s"),
    Dict("column" => "zeta_axis_ground_1_s", "ru" => "вертикальная завихренность на оси у земли",
         "en" => "axis vorticity at the ground", "unit" => "1/s"),
    Dict("column" => "circulation_gamma_m2_s",
         "ru" => "циркуляция Гамма(R_env) = 2 pi R u_theta(R) (Стокс)",
         "en" => "circulation Gamma(R_env) = 2 pi R u_theta(R) (Stokes)", "unit" => "m^2/s"),
    Dict("column" => "swirl_ratio",
         "ru" => "отношение закрутки S = Gamma/(2 pi R_env u_max)",
         "en" => "swirl ratio S = Gamma/(2 pi R_env u_max)", "unit" => "-"),
    Dict("column" => "core_vorticity_1_s",
         "ru" => "завихренность ядра zeta(0)=2 sqrt(e) u_max/r_c",
         "en" => "core vorticity zeta(0)=2 sqrt(e) u_max/r_c", "unit" => "1/s"),
    Dict("column" => "enstrophy_proxy_m2_s2",
         "ru" => "прокси-энстрофия zeta_c^2 pi r_c^2",
         "en" => "enstrophy proxy zeta_c^2 pi r_c^2", "unit" => "m^2/s^2"),
    Dict("column" => "ke_proxy_j_per_m_height",
         "ru" => "прокси кинетической энергии rho/2 INT u^2 2 pi r dr (0..3 r_c)",
         "en" => "KE proxy rho/2 INT u^2 2 pi r dr (0..3 r_c)", "unit" => "J/m"),
    Dict("column" => "delta_p_min_pa",
         "ru" => "циклострофический дефицит давления на оси Delta p(0)",
         "en" => "cyclostrophic pressure deficit on the axis Delta p(0)", "unit" => "Pa"),
    Dict("column" => "ef_class",
         "ru" => "класс EF по пиковому ветру (прокси 3-с порыва)",
         "en" => "EF class from peak wind (3-s gust proxy)", "unit" => "-"),
    Dict("column" => "funnel_aspect_ratio",
         "ru" => "отношение высоты ствола к радиусу воронки на 50%H",
         "en" => "trunk height over funnel radius at 50%H", "unit" => "-"),
]

"Save the column dictionary next to the raw data (data_dictionary.csv).
~RU~ Сохранить словарь колонок рядом с сырыми данными (data_dictionary.csv)."
function write_data_dictionary_csv(path::AbstractString)
    mkpath(dirname(String(path)))
    open(String(path), "w") do fh
        println(fh, "column,ru,en,unit")
        for row in TIMELINE_COLUMN_DOCS
            println(fh, _csv_line(row["column"], row["ru"], row["en"], row["unit"]))
        end
    end
    return path
end

_csv_field(s::AbstractString) = any(c -> c in (',', '"', '\n'), s) ?
    "\"" * replace(String(s), "\"" => "\"\"") * "\"" : String(s)
_csv_line(args...) = join(_csv_field.(args), ",")
