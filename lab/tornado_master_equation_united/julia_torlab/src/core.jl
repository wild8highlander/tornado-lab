
# =========================================================================
# SECTION 2. The core: the unified master equation task.
# =========================================================================

const PHI = (1.0 + sqrt(5.0)) / 2.0
const FIBONACCI = (13.0, 13.0, 21.0, 21.0)
const THETA_B = asin(1.0 / (4.0 * pi + 2.0 * sqrt(3.0)))
const TWO_PI = 2.0 * pi
const E_REF = 0.50  # normalisation of the initial kinetic energy of the phi-seed

# ---------------------------------------------------------------------------
# 1. Control vector k: every interface button and every config key
# ---------------------------------------------------------------------------
"""
    ControlVector

The full control vector k = k(buttons, config) of the task. Every field
is exactly one element of the control panel or one DEFAULT_CONFIG key;
the formulas of the repository contain no parameter outside this vector.

~RU~
Полный вектор управления k = k(кнопки, конфиг). Каждое поле -- ровно один
элемент панели управления или один ключ DEFAULT_CONFIG; формулы
репозитория не содержат параметров вне этого вектора.
"""
Base.@kwdef struct ControlVector
    # branch (select #branch)
    branch::String = "ns"                 # ns | boussinesq | compressible | atmospheric_fv
    # ns branch (select #mode + sliders)
    mode::String = "gyre"                 # control | gyre | pulsed
    re::Float64 = 400.0                   # slider Re: 100..1600
    theta::Float64 = THETA_B              # slider theta: 0..12 deg, default theta_b
    gain::Float64 = 0.35                  # gyre force slider: 0..1
    tornado_seed::Float64 = 1.0           # tornado core slider: 0..2
    gate::Float64 = 1.0                   # gate threshold relative to rms vorticity
    delta::Float64 = 0.05                 # regulariser delta (fraction of omega_rms)
    dt::Float64 = 0.025                   # Heun step
    kick_every::Int = 5                   # gyre kick period
    rossby::Float64 = 1.0                 # f = 1/Ro (Coriolis button)
    rotation::Bool = true                 # checkbox "rotating frame"
    grid::Int = 16                        # grid select 16..48
    seed::Int = 424242                    # perturbation seed
    circulation_scale::Float64 = 0.035    # Fibonacci circulation scale
    # atmospheric_fv branch (SI panel)
    velocity_scale_ms::Float64 = 25.0     # vortex scale slider 5..40 m/s
    sounding_utc::String = "2013-05-20T12:00:00Z"   # OUN 72357 sounding
    coriolis_f_s1::Float64 = 8.43e-5      # Coriolis checkbox (SPC track latitude)
    les_enabled::Bool = true              # LES checkbox
    smagorinsky_cs::Float64 = 0.12        # Smagorinsky constant
    moisture::Bool = true                 # moisture checkbox
    ambient_wind::Bool = true             # storm-relative wind checkbox
end

control_vector_as_dict(k::ControlVector) = Dict{String,Any}(
    "branch" => k.branch, "mode" => k.mode, "re" => k.re,
    "theta" => k.theta, "gain" => k.gain, "tornado_seed" => k.tornado_seed,
    "gate" => k.gate, "delta" => k.delta, "dt" => k.dt,
    "kick_every" => k.kick_every, "rossby" => k.rossby,
    "rotation" => k.rotation, "grid" => k.grid, "seed" => k.seed,
    "circulation_scale" => k.circulation_scale,
    "velocity_scale_ms" => k.velocity_scale_ms,
    "sounding_utc" => k.sounding_utc,
    "coriolis_f_s1" => k.coriolis_f_s1, "les_enabled" => k.les_enabled,
    "smagorinsky_cs" => k.smagorinsky_cs, "moisture" => k.moisture,
    "ambient_wind" => k.ambient_wind)

# ---------------------------------------------------------------------------
# 2. Algebraic letter formulas of the master operator
# ---------------------------------------------------------------------------
"""
    phi_geometry_terms()

spectral_ns_phase_gyre family: phi-seed geometry (solver.py).

~RU~
Семейство spectral_ns_phase_gyre: геометрия phi-зародыша (solver.py).
"""
function phi_geometry_terms()
    r1 = 0.72
    r2 = r1 / PHI
    return Dict{String,Any}(
        "phi" => PHI,
        "R1" => r1,
        "R2" => r2,
        "monograph_rho_R1_over_R2" => r1 / r2,
        "theta_b_deg" => rad2deg(THETA_B),
        "circulations" => 0.0)  # the quadruple (13,13,21,21)*scale is fixed separately
end

"""
    btheta_correction(u_mag, omega_rms, k)

spectral_ns_phase_gyre family: the "b" correction -- the phase gyre
Btheta. Btheta[u] = u + sin(theta_eff)(n x u_perp) - (1-cos(theta_eff)) u_perp;
this helper returns the effective angle field and diagnostic scalars (the
actual rotation is applied in solver.rodrigues_gyre_kick). The velocity
modifier inside the master operator is the letter B_b.

~RU~
Семейство spectral_ns_phase_gyre: "b"-поправка -- фазовый гир Btheta.
Возвращает поле эффективного угла и диагностические скаляры (сам поворот
применяется в solver.rodrigues_gyre_kick). Модификатор скорости внутри
мастер-оператора -- буква B_b.
"""
function btheta_correction(u_mag, omega_rms::Real, k::ControlVector)
    wrms = max(Float64(omega_rms), 1e-10)
    gate = clamp.((u_mag .- k.gate * wrms) ./ wrms, 0.0, 1.0)
    regularizer = u_mag ./ sqrt.(u_mag .^ 2 .+ k.delta^2)
    theta_eff = k.theta * k.gain .* gate .* regularizer
    info = Dict{String,Any}(
        "theta_eff_mean" => mean_safe(theta_eff),
        "theta_eff_max" => maximum(theta_eff),
        "mode_switch" => (k.mode == "control" ? 0.0 : 1.0),
        "pulse_window" => Float64(0.75 <= 0 <= 2.15))  # s_mode(t) for control time 0
    return theta_eff, info
end

mean_safe(v::AbstractVector{<:Real}) = isempty(v) ? 0.0 : sum(v) / length(v)

"""
    mode_switch(t, k)

The button multiplier s_mode(t) in front of the "b" correction:
control -> 0; gyre -> 1; pulsed -> the Phase-Gyre window t in [0.75, 2.15].

~RU~
Множитель кнопки s_mode(t) перед "b"-поправкой: control -> 0; gyre -> 1;
pulsed -> окно Phase-Gyre t в [0.75, 2.15].
"""
function mode_switch(t::Real, k::ControlVector)
    (k.mode == "control" || k.gain <= 0.0) && return 0.0
    k.mode == "gyre" && return 1.0
    return (0.75 <= t <= 2.15) ? 1.0 : 0.0
end

"needle_models family: viscous core growth a^2(t) = a0^2 + 4 nu t.
~RU~ Семейство needle_models: вязкий рост ядра a^2(t) = a0^2 + 4 nu t."
function needle_core_radius(cfg_like::AbstractDict, t::Real)
    a0 = 0.5 * Float64(cfg_like["transverse_diameter"])
    nu = Float64(cfg_like["viscosity"])
    return sqrt(a0 * a0 + 4.0 * nu * t)
end

"needle_models family: regularised Biot-Savart factor
u_swirl = gamma/(2 pi (r_perp^2 + a^2)).
~RU~ Семейство needle_models: регуляризованный фактор Био-Савара
u_swirl = gamma/(2 pi (r_perp^2 + a^2))."
function needle_biot_savart_factor(gamma::Real, r_perp2::Real, core2::Real)
    return gamma / (TWO_PI * (r_perp2 + core2))
end

"needle_coupling family: Gaussian deposition of the vector potential
A += t_hat*w*ds*exp(-r^2/(2 sigma^2)), then delta u = curl A (divergence-free).
~RU~ Семейство needle_coupling: гауссова укладка векторного потенциала
A += t_hat*w*ds*exp(-r^2/(2 sigma^2)), затем delta u = curl A (бездивергентно)."
function needle_coupling_amp_factor(sigma::Real, r2, ds::Real, weight::Real)
    return exp.(-0.5 .* r2 ./ (sigma * sigma)) .* (weight * ds)
end

"pi_needles family: pi-needle stabilisation rate
gamma = n_theta*C_n*V*Pi_a*ln(1+Pi_l)/(pi*R*Pi_l) [1/s].
~RU~ Семейство pi_needles: скорость стабилизации pi-иглы
gamma = n_theta*C_n*V*Pi_a*ln(1+Pi_l)/(pi*R*Pi_l) [1/с]."
function pi_needle_gamma(n_theta::Real, v_max::Real, radius_m::Real,
                         c_n::Real, pi_a::Real, pi_l::Real)
    return (n_theta * c_n * v_max * pi_a * log(1.0 + pi_l)) /
           (pi * radius_m * pi_l)
end

"boussinesq_les / atmospheric_fv_si families: mu_t = rho (Cs Delta)^2 |S|,
Delta = (dx*dy*dz)^(1/3).
~RU~ Семейства boussinesq_les / atmospheric_fv_si:
mu_t = rho (Cs Delta)^2 |S|, Delta = (dx*dy*dz)^(1/3)."
function smagorinsky_eddy_viscosity(rho, s_dev_sq, dx::Real, dy::Real, dz::Real,
                                    cs::Real)
    delta = (dx * dy * dz)^(1.0 / 3.0)
    return rho .* (cs * delta)^2 .* sqrt.(max.(2.0 .* s_dev_sq, 0.0))
end

"tornado_state family: design tangential velocity profile
u_theta(r) = u_max (r/rc) exp(-(r^2-rc^2)/(2 rc^2)); maximum at r = rc.
~RU~ Семейство tornado_state: проектный тангенциальный профиль
u_theta(r) = u_max (r/rc) exp(-(r^2-rc^2)/(2 rc^2)); максимум на r = rc."
function design_tangential_profile(r, u_max::Real, rc::Real)
    return u_max .* (r ./ rc) .* exp.(-((r .^ 2 .- rc * rc) ./ (2.0 * rc * rc)))
end

"tornado_state family: cyclostrophic deficit (identity)
Delta p(r) = -1/2 e rho u_max^2 exp(-r^2/rc^2).
~RU~ Семейство tornado_state: циклострофический дефицит (тождество)
Delta p(r) = -1/2 e rho u_max^2 exp(-r^2/rc^2)."
function design_pressure_deficit(r, rho::Real, u_max::Real, rc::Real)
    return -0.5 * ℯ * rho * u_max * u_max .* exp.(-(r .^ 2 ./ (rc * rc)))
end

"tornado_state family: exact zeta(0) = 2 sqrt(e) u_max/rc (solid-core limit).
~RU~ Семейство tornado_state: точная zeta(0) = 2 sqrt(e) u_max/rc (предел
твердого ядра)."
function design_core_vorticity(u_max::Real, rc::Real)
    return 2.0 * sqrt(ℯ) * u_max / rc
end

"tornado_state family: Gamma(R) = 2 pi R u_theta(R) -- Stokes identity.
~RU~ Семейство tornado_state: Gamma(R) = 2 pi R u_theta(R) -- тождество Стокса."
function design_circulation(radius::Real, u_max::Real, rc::Real)
    return 2.0 * pi * radius * design_tangential_profile([Float64(radius)], u_max, rc)[1]
end

"radial_fit family: generalized profile Phi(x; alpha, beta), x = r/R_m:
Phi = V_m (1 + alpha/beta) x^alpha / (1 + (alpha/beta) x^(alpha+beta)).
~RU~ Семейство radial_fit: обобщённый профиль Phi(x; alpha, beta), x = r/R_m:
Phi = V_m (1 + alpha/beta) x^alpha / (1 + (alpha/beta) x^(alpha+beta))."
function generalized_profile(r, v_m::Real, r_m::Real, alpha::Real, beta::Real)
    x = Float64.(r) ./ Float64(r_m)
    xa = [xx > 0.0 ? xx^Float64(alpha) : 0.0 for xx in x]
    xb = [xx > 0.0 ? xx^Float64(alpha + beta) : 0.0 for xx in x]
    denom = 1.0 .+ (Float64(alpha) / Float64(beta)) .* xb
    den = [d != 0.0 ? d : 1.0 for d in denom]
    return Float64(v_m) * (1.0 + Float64(alpha) / Float64(beta)) .* xa ./ den
end

"vortex_core family: Phi_R = 2 Omega zeta (centrifugal stability sign).
~RU~ Семейство vortex_core: Phi_R = 2 Omega zeta (знак центробежной
устойчивости)."
rayleigh_discriminant(omega::Real, zeta::Real) = 2.0 * omega * zeta

"vortex_core family: sigma_m = g0 - nu (k^2 + m^2) - d_m + cross_m.
~RU~ Семейство vortex_core: sigma_m = g0 - nu (k^2 + m^2) - d_m + cross_m."
function modal_growth_rate(m::Int, g0::Real, nu::Real, kk::Real, d_m::Real,
                           cross_m::Real)
    return g0 - nu * (kk * kk + m * m) - d_m + cross_m
end

"bkm_integral metric: trapezoid dBKM = 1/2 (Omega_inf^n + Omega_inf^{n+1}) dt.
~RU~ Метрика bkm_integral: трапеция dBKM = 1/2 (Omega_inf^n + Omega_inf^{n+1}) dt."
bkm_step(w_max_prev::Real, w_max_now::Real, dt::Real) =
    0.5 * (w_max_prev + w_max_now) * dt

"atmospheric_fv_si family (moisture.py): data identities
r_vs = r_v/RH and T_v = T theta_v/theta (on common Exner factors).
~RU~ Семейство atmospheric_fv_si (moisture.py): тождества данных
r_vs = r_v/RH и T_v = T theta_v/theta (на общих факторах Экслера)."
function moisture_identities(mixing_ratio::Real, rh_percent::Real,
                             theta::Real, theta_v::Real)
    rh = rh_percent / 100.0
    return Dict{String,Any}(
        "saturation_mixing_ratio" => mixing_ratio / max(rh, 1e-12),
        "virtual_temperature_ratio" => theta_v / theta)
end

# ---------------------------------------------------------------------------
# 3. Master equation: record forms
# ---------------------------------------------------------------------------
const MASTER_EQUATION_DIMENSIONLESS =
    "du/dt = P[ u x omega + s_mode(t) B_b(u) + C(u; f) + N(u; w_f, w_s, w_k) " *
    "+ P_pi(u; gamma) ] - nu Lap u ,   omega = curl u ,  nu = 1/Re ,  div u = 0"

const MASTER_EQUATION_SI =
    "dq/dt = -div F(q) + div tau(u,T) + M(q) + F_s + C(f) + G(Cs) + N(q; w) " *
    "+ C_hold(q) ,   q = (rho, rho u, rho e_tot) -- five conservative components " *
    "of tasks/atmospheric_fv/atmospheric_fv.py (dry core; no water vapour), " *
    "q_m = (q, rho r_v) -- the optional extension of tasks/moisture/moisture.py ," *
    "  tau = 2 (mu_mol + mu_t) S_dev ,  mu_t = rho (Cs Delta)^2 |S_dev|"

const MASTER_EQUATION_STATE =
    "q* : u_theta(r) = u_max (r/rc) exp(-(r^2-rc^2)/(2 rc^2)),  Delta p(r) = -1/2 e rho_s u_max^2 exp(-r^2/rc^2)," *
    "  G+G Delta p = -G+ R_h(q*),  C(q*) = -rhs(q*)"

const MASTER_EQUATION_METRICS =
    "E = 1/2 <|u|^2>,  Z = 1/2 <|omega|^2>,  Omega_inf = ||omega||_inf,  BKM = int Omega_inf dt,  eps = nu <|omega|^2>," *
    "  Delta E_gyre,  Phi(x; alpha, beta),  Delta p_cyclo,  R_funnel,  Phi_R = 2 Omega zeta,  sigma_m,  gamma_pi"

# ---------------------------------------------------------------------------
# 4. Corkscrew closure: design constants and exact Navier-Stokes primitives
# ---------------------------------------------------------------------------
const H_BASE = 1200.0            # trunk height (cloud base), m
const R1_BASE = 40.0             # core radius of the main cylinder, m
const R2_BASE = 25.0             # core radius of the lateral cylinder at the ground, m
const ALPHA_DEG = 10.0           # lateral cylinder tilt from the vertical, deg
const GAMMA1_BASE = 33000.0      # circulation of the main trunk, m^2/s
const NU_BASE = 1.0              # effective turbulent viscosity, m^2/s
const KAPPA_W = 0.08             # precession as a fraction of the core-edge angular rate
const A_SNAKE = 0.10             # bending Kelvin-wave amplitude (fraction of d0)
const OMEGA_W_REL = 0.8          # bending-wave frequency (fraction of Omega_p)
const M_TREM = 6.0               # tremble frequency = m_trem * Omega_p

const RC_MOORE = 53.6861631170474           # m, Moore couplet anchor (R_c)
const V_MOORE = 23.25                       # m/s, peak velocity of the Moore couplet
const SHEAR_S_THETA = V_MOORE / RC_MOORE    # V_max/R_c core shear, 1/s (exact ratio)
const PI_A = pi / 1200.0                    # needle radius (fraction of R_c)
const PI_L = pi / 30.0                      # needle length (fraction of R_c)
const N_STATIONS = 30                       # antenna tiers along the trunk
const GAMMA_PI_CERTIFIED = 1.3728838912813e-3   # 1/s, Moore couplet (n_theta=4, C_n=1)

const MASTER_EQUATION_CORKSCREW =
    "Unified dynamical principle (corkscrew): " *
    "du/dt = P[ u x omega + s_mode B_b(u) + C(u; f) + N(u) + P_pi(u; gamma) ] - nu Lap u ; " *
    "dA2/dt = u1(A2) ;  dR_ci^2/dt = 4 nu ;  psi(z,t) = k_h z - sigma Omega_p t ; " *
    "R_env(z,t) = max(R1, |A2| + R_c2(z,t)) ; " *
    "chi(z) = sin(beta) cos(beta) = 2Hz/(4z^2+H^2) ;  |F_z^ind|/|F_theta| = cot(beta) = 2z/H ; " *
    "w_cs = sigma chi u_theta2 ,   k_h = 2/(H tan(alpha)) ,  Omega_p = kappa_w Gamma1/(2 pi R1^2) ,  div u = 0"

# ---------------------------------------------------------------------------
# 5. Corkscrew parameters and exact Navier-Stokes primitives
# ---------------------------------------------------------------------------
"""
    CorkscrewParams

Parameters of the two-cylinder corkscrew (SI; design values).

~RU~
Параметры двухцилиндрового штопора (СИ; проектные значения).
"""
Base.@kwdef struct CorkscrewParams
    H::Float64 = H_BASE
    R1::Float64 = R1_BASE
    R2::Float64 = R2_BASE
    alpha_deg::Float64 = ALPHA_DEG
    Gamma1::Float64 = GAMMA1_BASE
    nu::Float64 = NU_BASE
    kappa_w::Float64 = KAPPA_W
    A_snake::Float64 = A_SNAKE
    omega_w_rel::Float64 = OMEGA_W_REL
    m_trem::Float64 = M_TREM
    scale::Float64 = 1.0          # phi-ladder multiplier SCALE = phi^k
    handedness::Int = 1           # sigma = +1 right-handed screw (cyclonic lift)
end

"Golden-ratio relation of the circulations: Gamma2 = Gamma1/phi (as R1/R2 = phi).
~RU~ Золотое сечение циркуляций: Gamma2 = Gamma1/phi (как R1/R2 = phi)."
gamma2(p::CorkscrewParams) = p.Gamma1 / PHI

tan_alpha(p::CorkscrewParams) = tan(deg2rad(p.alpha_deg))

"""
    scale_params(p, scale)

Phi-ladder scaling: lengths and circulations x S, winds preserved,
time x S (one turnover L/U), viscosity x S. Returns the scaled parameters.

~RU~
Масштабирование по фи-лестнице: длины и циркуляции x S, ветры
сохраняются, время x S (один оборот L/U), вязкость x S.
"""
function scale_params(p::CorkscrewParams, scale::Float64)
    return CorkscrewParams(
        H=p.H * scale, R1=p.R1 * scale, R2=p.R2 * scale,
        alpha_deg=p.alpha_deg, Gamma1=p.Gamma1 * scale, nu=p.nu * scale,
        kappa_w=p.kappa_w, A_snake=p.A_snake, omega_w_rel=p.omega_w_rel,
        m_trem=p.m_trem, scale=scale, handedness=p.handedness)
end

"Exact Navier-Stokes solution: u_t(r) = Gamma/(2 pi r) (1 - exp(-r^2/Rc^2)).
~RU~ Точное решение Навье-Стокса: u_t(r) = Gamma/(2 pi r) (1 - exp(-r^2/Rc^2))."
function lamb_oseen(r, gamma::Real, rc::Real)
    rr = max.(Float64.(r), 1e-12)
    return gamma ./ (TWO_PI .* rr) .* (1.0 .- exp.(-(rr .^ 2 ./ (rc * rc))))
end

"Exact Navier-Stokes core-diffusion law: R_c^2(t) = R_c0^2 + 4 nu t.
~RU~ Точный закон вязкой диффузии ядра: R_c^2(t) = R_c0^2 + 4 nu t."
function core_radius(rc0::Real, nu::Real, t::Real)
    return sqrt(rc0 * rc0 + 4.0 * nu * max(t, 0.0))
end

"""
    burgers_rott_peak_x()

Root x* of e^x = 1 + 2x (Lamb-Oseen peak, x = r^2/Rc^2). Bisection to
machine epsilon; the same equation defines the Burgers-Rott peak ratio
1.1209*Rc.

~RU~
Корень x* уравнения e^x = 1 + 2x (пик Лэмба-Озеена, x = r^2/Rc^2).
Бисекция до машинной точности; то же уравнение задаёт отношение пика
Бургерса-Ротта 1.1209*Rc.
"""
function burgers_rott_peak_x()
    lo, hi = 1.0, 2.0
    for _ in 1:200
        mid = 0.5 * (lo + hi)
        if exp(mid) - (1.0 + 2.0 * mid) > 0.0
            hi = mid
        else
            lo = mid
        end
    end
    return 0.5 * (lo + hi)
end

const BURGERS_ROTT_X = burgers_rott_peak_x()
const BURGERS_ROTT_RPEAK_OVER_RC = sqrt(BURGERS_ROTT_X)  # 1.12090642...
# V_peak/V0 under the normalisation vortex_core.ts c = 1 - e^{-1} (V(R0) = V0):
# V_peak/V0 = (1 - e^{-x*})/(sqrt(x*) (1 - e^{-1})) = 1.00957
const BURGERS_ROTT_VPEAK_FACTOR = (1.0 - exp(-BURGERS_ROTT_X)) /
    (sqrt(BURGERS_ROTT_X) * (1.0 - exp(-1.0)))

"Lamb-Oseen vortex peak: r_peak = sqrt(x*) Rc,
V_peak = Gamma/(2 pi r_peak) (1 - e^{-x*}).
~RU~ Пик вихря Лэмба-Озеена: r_peak = sqrt(x*) Rc,
V_peak = Gamma/(2 pi r_peak) (1 - e^{-x*})."
function lamb_oseen_peak(gamma::Real, rc::Real)
    x = BURGERS_ROTT_X
    r_peak = sqrt(x) * rc
    v_peak = gamma / (TWO_PI * r_peak) * (1.0 - exp(-x))
    return r_peak, v_peak
end

"Angular velocity Omega_1(r) = u_theta/r = Gamma/(2 pi r^2) (1 - e^{-r^2/Rc^2}) --
the differential rotation that winds the tilted axis onto the trunk.
~RU~ Угловая скорость Omega_1(r) = u_theta/r = Gamma/(2 pi r^2)
(1 - e^{-r^2/Rc^2}) -- дифференциальное вращение, наматывающее наклонную
ось на ствол."
function lamb_oseen_angular_velocity(r, gamma::Real, rc::Real)
    rr = max.(Float64.(r), 1e-12)
    return gamma ./ (TWO_PI .* rr .^ 2) .* (1.0 .- exp.(-(rr .^ 2 ./ (rc * rc))))
end

# ---------------------------------------------------------------------------
# 6. Base letters: W precession, K Kelvin waves
# ---------------------------------------------------------------------------
"Letter W: Omega_p = kappa_w Gamma1/(2 pi R1^2) -- a fraction of the
core-edge angular rate (m=1 mode, precession of the tilted axis about
the vertical).
~RU~ Буква W: Omega_p = kappa_w Gamma1/(2 pi R1^2) -- доля угловой
скорости края ядра (мода m=1, прецессия наклонной оси вокруг вертикали)."
precession_omega(p::CorkscrewParams) = p.kappa_w * p.Gamma1 / (TWO_PI * p.R1^2)

"Azimuthal tremble: omega_t = m_trem Omega_p (m_trem = 6).
~RU~ Азимутальная дрожь: omega_t = m_trem Omega_p (m_trem = 6)."
tremble_frequency(p::CorkscrewParams) = p.m_trem * precession_omega(p)

"Letter K (snake): omega_w = 0.8 Omega_p.
~RU~ Буква K (змейка): omega_w = 0.8 Omega_p."
flexural_wave_frequency(p::CorkscrewParams) = p.omega_w_rel * precession_omega(p)

"Spectrum of the bending Kelvin modes in the local-induction approximation:
omega_k = (2 S_theta/pi_L^2) ln(1/Pi_a) sin^2(pi k/(2 N)), N = 30 tiers.
~RU~ Спектр изгибных мод Кельвина в приближении локальной индукции:
omega_k = (2 S_theta/pi_L^2) ln(1/Pi_a) sin^2(pi k/(2 N)), N = 30 ярусов."
function kelvin_lia_omega(k::Int)
    return (2.0 * SHEAR_S_THETA / PI_L^2) * log(1.0 / PI_A) *
           sin(pi * k / (2.0 * N_STATIONS))^2
end

"Certified pi-antenna closure:
gamma = n_theta C_n V Pi_a ln(1+Pi_l)/(pi R Pi_l) on the Moore couplet anchor.
~RU~ Сертифицированное замыкание pi-антенны:
gamma = n_theta C_n V Pi_a ln(1+Pi_l)/(pi R Pi_l) на якоре пары Мура."
function pi_needle_gamma_certified(n_theta::Real=4, c_n::Real=1.0)
    return (n_theta * c_n * V_MOORE * PI_A * log(1.0 + PI_L)) /
           (pi * RC_MOORE * PI_L)
end

"Quality factor of the fundamental bending mode Q1 = omega_1/gamma.
~RU~ Добротность фундаментальной изгибной моды Q1 = omega_1/gamma."
kelvin_quality_factor(gamma::Real) = kelvin_lia_omega(1) / gamma

# ---------------------------------------------------------------------------
# 7. Letter T2: envelope of the two cylinders (straight base case)
# ---------------------------------------------------------------------------
"Straight tilt of the base system: d0(z) = z tan(alpha) (conical offset).
~RU~ Прямой наклон базовой системы: d0(z) = z tan(alpha) (коническое смещение)."
straight_axis_offset(z, p::CorkscrewParams) = Float64.(z) .* tan_alpha(p)

"Lateral cylinder core: linear widening with height (0.5 fraction over H)
plus the exact viscous growth R_c^2 = R_c0^2 + 4 nu t.
~RU~ Ядро бокового цилиндра: линейное расширение с высотой (доля 0.5 на H)
плюс точный вязкий рост R_c^2 = R_c0^2 + 4 nu t."
function lateral_core_radius(z, p::CorkscrewParams, t::Real=0.0)
    zz = Float64.(z)
    r2z = p.R2 .* (1.0 .+ 0.5 .* clamp.(zz ./ p.H, 0.0, 1.0))
    return sqrt.(r2z .^ 2 .+ 4.0 .* p.nu .* max(t, 0.0))
end

"Letter T2 (base case): R_env = max(R1, d0(z) + R_c2(z,t)).
~RU~ Буква T2 (базовый случай): R_env = max(R1, d0(z) + R_c2(z,t))."
function envelope_straight(z, p::CorkscrewParams, t::Real=0.0)
    return max.(p.R1, straight_axis_offset(z, p) .+ lateral_core_radius(z, p, t))
end

"Envelope slope in the z-linear regime: exactly tan(alpha) (identity).
~RU~ Наклон огибающей в z-линейном режиме: точно tan(alpha) (тождество)."
envelope_slope_straight(p::CorkscrewParams) = tan_alpha(p)

# ---------------------------------------------------------------------------
# 8. The corkscrew deepening: letter H -- the conical screw axis
# ---------------------------------------------------------------------------
"""
    helix_wavenumber(p)

Winding wavenumber of the corkscrew: k_h = 2/(H tan(alpha)). Chiral-
optimum closure: the thread pitch angle beta(z) is chosen so that at
mid-height of the cone it equals beta* = 45 deg -- the exact maximum of
the chirality chi.

~RU~
Волновое число намотки штопора: k_h = 2/(H tan(alpha)). Хирально-
оптимальное замыкание: угол подъёма витка beta(z) выбран так, что на
середине конуса он равен beta* = 45 град -- точный максимум хиральности chi.
"""
helix_wavenumber(p::CorkscrewParams) = 2.0 / (p.H * tan_alpha(p))

"Helical phase transport: psi(z,t) = k_h z - sigma Omega_p t (sigma =
handedness). The vertical phase speed of the winding dz/dt = Omega_p/k_h
(\"screwing\" into the cloud) is a phase speed, not a fluid speed.
~RU~ Перенос винтовой фазы: psi(z,t) = k_h z - sigma Omega_p t
(sigma -- направление). Вертикальная фазовая скорость намотки
dz/dt = Omega_p/k_h (\"ввинчивание\" в облако) -- фазовая скорость,
а не скорость жидкости."
function helix_phase(z, t::Real, p::CorkscrewParams)
    return p.handedness .* (helix_wavenumber(p) .* Float64.(z) .-
                            precession_omega(p) .* t)
end

"""
    screw_axis(z, t, p)

Axis of the corkscrew lateral cylinder: conical helix
A2(z,t) = (rho(z) cos psi, rho(z) sin psi, z), rho(z) = z tan(alpha).
The radius modulus |A2| = rho(z) is independent of the winding: the T2
envelope preserves the cone of the base system.

~RU~
Ось бокового цилиндра штопора: коническая спираль
A2(z,t) = (rho(z) cos psi, rho(z) sin psi, z), rho(z) = z tan(alpha).
Модуль радиуса |A2| = rho(z) не зависит от намотки: огибающая T2
сохраняет конус базовой системы.
"""
function screw_axis(z, t::Real, p::CorkscrewParams)
    rho = straight_axis_offset(z, p)
    psi = helix_phase(z, t, p)
    return rho .* cos.(psi), rho .* sin.(psi), Float64.(z)
end

"""
    local_pitch_tan_beta(z, p)

Local tangent of the thread pitch angle: tan(beta(z)) = 1/(k_h rho(z)) =
H/(2z). beta is measured from the horizontal plane (as in needles.ts:
sin(beta) = s/n_theta -> beta = 90 deg for rings at z -> 0, beta -> 0 for
vertical turns at z -> H).

~RU~
Локальный тангенс угла подъёма витка: tan(beta(z)) = 1/(k_h rho(z)) =
H/(2z). beta отсчитывается от горизонтальной плоскости (как в needles.ts:
sin(beta) = s/n_theta -> beta = 90 град для колец при z -> 0, beta -> 0
для вертикальных витков при z -> H).
"""
function local_pitch_tan_beta(z, p::CorkscrewParams)
    zz = Float64.(z)
    return p.H ./ (2.0 .* max.(zz, 1e-12))
end

"""
    chirality(z, p)

Letter H: chiral coupling chi(z) = sin(beta) cos(beta) = 2Hz/(4z^2 + H^2).
Closed form: substituting tan(beta) = H/(2z) into chi = tan(beta)/(1+tan^2(beta)).
Maximum chi_max = 1/2 at z = H/2 (beta* = 45 deg) -- the exact chirality
optimum; a phi-ladder invariant.

~RU~
Буква H: хиральная связь chi(z) = sin(beta) cos(beta) = 2Hz/(4z^2 + H^2).
Замкнутая форма: подстановка tan(beta) = H/(2z) в chi = tan(beta)/(1+tan^2(beta)).
Максимум chi_max = 1/2 при z = H/2 (beta* = 45 град) -- точный хиральный
оптимум; инвариант фи-лестницы.
"""
function chirality(z, p::CorkscrewParams)
    zz = Float64.(z)
    return 2.0 .* p.H .* zz ./ (4.0 .* zz .^ 2 .+ p.H * p.H)
end

"""
    mean_chirality(p)

Mean chirality of the cone: <chi> = (1/H) integral_0^H chi dz = ln(5)/4.
Exact antiderivative: integral 2Hz/(4z^2+H^2) dz = (H/4) ln(4z^2+H^2) + C,
hence <chi> = (1/4) [ln(5H^2) - ln(H^2)] = ln(5)/4 = 0.40236...

~RU~
Средняя хиральность конуса: <chi> = (1/H) int_0^H chi dz = ln(5)/4.
Точная первообразная: int 2Hz/(4z^2+H^2) dz = (H/4) ln(4z^2+H^2) + C,
отсюда <chi> = (1/4) [ln(5H^2) - ln(H^2)] = ln(5)/4 = 0.40236...
"""
mean_chirality(p::CorkscrewParams) = log(5.0) / 4.0

"""
    thrust_ratio(z, p)

Induced axial thrust of the corkscrew: |F_z^ind|/|F_theta| = cot(beta(z))
= 2z/H. From the normal-drag projector P_perp(beta): the off-diagonal
term -chi = -sin(beta)cos(beta) converts azimuthal flow into vertical
force with ratio chi/sin^2(beta) = cot(beta). Linear growth with height:
0 at the ground (pure drift) -> 2 at the cloud base (thrust twice the
drift), parity exactly at mid-height z = H/2.

~RU~
Индуцированная осевая тяга штопора: |F_z^ind|/|F_theta| = cot(beta(z))
= 2z/H. Из проектора нормального сопротивления P_perp(beta):
внедиагональный член -chi = -sin(beta)cos(beta) переводит азимутальный
поток в вертикальную силу с отношением chi/sin^2(beta) = cot(beta).
Линейный рост с высотой: 0 у земли (чистый дрейф) -> 2 у облачной базы
(тяга вдвое больше дрейфа), паритет ровно на середине z = H/2.
"""
function thrust_ratio(z, p::CorkscrewParams)
    zz = Float64.(z)
    return 2.0 .* zz ./ p.H
end

"""
    pumping_velocity(z, p, t=0)

Axial pumping of the corkscrew: w_cs(z) = sigma chi(z) u_theta2(z,t) --
the chiral conversion of the lateral cylinder's azimuthal speed into a
vertical one (projector P_perp: vertical component chi v_theta). The
direction is set by the handedness sigma (right screw + cyclonic
rotation -> lift).

~RU~
Осевая накачка штопора: w_cs(z) = sigma chi(z) u_theta2(z,t) -- хиральное
преобразование азимутальной скорости бокового цилиндра в вертикальную
(проектор P_perp: вертикальная компонента chi v_theta). Направление
задаётся направлением винта sigma (правый винт + циклоническое
вращение -> подъём).
"""
function pumping_velocity(z, p::CorkscrewParams, t::Real=0.0)
    zz = Float64.(z)
    u_th2 = Float64[lamb_oseen_peak(gamma2(p), rc)[2]
                    for rc in lateral_core_radius(zz, p, t)]
    return p.handedness .* (chirality(zz, p) .* u_th2)
end

"""
    helix_length(p)

Length of the helical axis: L = integral_0^H sqrt(1 + tan^2(alpha)
(1 + k_h^2 z^2)) dz. Closed form: with A = 1/cos^2(alpha),
B = (k_h tan(alpha))^2 the integral of sqrt(A + B z^2) dz =
(z/2) sqrt(A + B z^2) + (A/(2 sqrt(B))) asinh(z sqrt(B)/A). Verified by
quadrature to machine precision.

~RU~
Длина винтовой оси: L = int_0^H sqrt(1 + tan^2(alpha) (1 + k_h^2 z^2)) dz.
Замкнутая форма: при A = 1/cos^2(alpha), B = (k_h tan(alpha))^2 интеграл
sqrt(A + B z^2) dz = (z/2) sqrt(A + B z^2) + (A/(2 sqrt(B))) asinh(z sqrt(B)/A).
Проверено квадратурой до машинной точности.
"""
function helix_length(p::CorkscrewParams)
    ta = tan_alpha(p)
    kh = helix_wavenumber(p)
    A = 1.0 + ta * ta
    B = (kh * ta)^2
    H = p.H
    return (H / 2.0) * sqrt(A + B * H * H) +
           (A / (2.0 * sqrt(B))) * asinh(H * sqrt(B / A))
end

"Independent numerical check of the helical axis length (quadrature).
~RU~ Независимая численная проверка длины винтовой оси (квадратура)."
function helix_length_quadrature(p::CorkscrewParams, n::Int=2_000_001)
    zz = linspace(0.0, p.H, n)
    ta = tan_alpha(p)
    kh = helix_wavenumber(p)
    integrand = [sqrt(1.0 + ta * ta * (1.0 + (kh * z)^2)) for z in zz]
    return trapz(integrand, zz)
end

"""
    frenet_serret_conical_helix(theta, p)

Exact curvature and torsion of the conical helix (Frenet-Serret).
Parameterisation theta = k_h z, R(theta) = (tan(alpha) theta cos(theta),
tan(alpha) theta sin(theta), theta); the true curve is r = R/k_h, so
kappa_true = k_h kappa_R, tau_true = k_h tau_R. Limits: theta -> infinity
gives a locally cylindrical helix kappa -> 1/rho, tau -> 1/rho^2.

~RU~
Точные кривизна и кручение конической спирали (Френе-Серре).
Параметризация theta = k_h z, R(theta) = (tan(alpha) theta cos(theta),
tan(alpha) theta sin(theta), theta); истинная кривая r = R/k_h, поэтому
kappa_true = k_h kappa_R, tau_true = k_h tau_R. Пределы: theta -> oo даёт
локально цилиндрическую спираль kappa -> 1/rho, tau -> 1/rho^2.
"""
function frenet_serret_conical_helix(theta::Real, p::CorkscrewParams)
    a = tan_alpha(p)
    b = 1.0
    t2 = theta * theta
    kappa_R = sqrt(a * a * b * b * (t2 + 4.0) + a^4 * (t2 + 2.0)^2) /
              (a * a * (1.0 + t2) + b * b)^1.5
    tau_R = a * a * b * (t2 + 6.0) /
            (a * a * b * b * (t2 + 4.0) + a^4 * (t2 + 2.0)^2)
    kh = helix_wavenumber(p)
    return kh * kappa_R, kh * tau_R
end

"""
    frenet_serret_numeric(theta, p, h=1e-3)

Independent check of kappa, tau by central differences on the curve
r(theta) = (tan(alpha) theta cos(theta), tan(alpha) theta sin(theta),
theta)/k_h (pure geometry).

~RU~
Независимая проверка kappa, tau центральными разностями на кривой
r(theta) = (tan(alpha) theta cos(theta), tan(alpha) theta sin(theta),
theta)/k_h (чистая геометрия).
"""
function frenet_serret_numeric(theta::Real, p::CorkscrewParams, h::Float64=1e-3)
    kh = helix_wavenumber(p)
    curvef(th) = [tan_alpha(p) * th * cos(th), tan_alpha(p) * th * sin(th), th] ./ kh
    r0 = curvef(theta)
    rp = curvef(theta + h)
    rm = curvef(theta - h)
    d1 = (rp .- rm) ./ (2.0 * h)
    d2 = (rp .- 2.0 .* r0 .+ rm) ./ (h * h)
    rpp = curvef(theta + 2h)
    rmm = curvef(theta - 2h)
    d3 = (rpp .- 2.0 .* rp .+ 2.0 .* rm .- rmm) ./ (2.0 * h^3)
    cr = _cross3(d1, d2)
    kappa = _vnorm(cr) / _vnorm(d1)^3
    tau = _dot3(d1, _cross3(d2, d3)) / _dot3(cr, cr)
    return kappa, tau
end

_cross3(a, b) = [a[2]*b[3]-a[3]*b[2], a[3]*b[1]-a[1]*b[3], a[1]*b[2]-a[2]*b[1]]
_dot3(a, b) = a[1]*b[1] + a[2]*b[2] + a[3]*b[3]

"""
    bragg_resonance_kelvin(p)

Bragg synchronism of the winding with the bending Kelvin modes:
k_h = k_n = pi n/H -> n_res = k_h H/pi = 2/(pi tan(alpha)). For
alpha = 10 deg: n_res = 3.6096 -- the winding lies between the modes
n = 3 and n = 4, avoiding direct coincidence with the fundamental mode n = 1.

~RU~
Брэгговский синхронизм намотки с изгибными модами Кельвина:
k_h = k_n = pi n/H -> n_res = k_h H/pi = 2/(pi tan(alpha)). Для
alpha = 10 град: n_res = 3.6096 -- намотка лежит между модами n = 3 и
n = 4, минуя прямое совпадение с фундаментальной модой n = 1.
"""
bragg_resonance_kelvin(p::CorkscrewParams) = helix_wavenumber(p) * p.H / pi

# ---------------------------------------------------------------------------
# 9. Unified principle: connectivity of the letters and phi-invariance
# ---------------------------------------------------------------------------
"""
    phi_ladder_invariants(p)

Dimensionless corkscrew invariants on the phi-ladder SCALE in
{1, phi, phi^2}. Ladder rule: all lengths x S, circulations x S (winds
preserved), time x S (one turnover L/U), viscosity x S.

~RU~
Безразмерные инварианты штопора на фи-лестнице SCALE в {1, phi, phi^2}.
Правило лестницы: все длины x S, циркуляции x S (ветры сохраняются),
время x S (один оборот L/U), вязкость x S.
"""
function phi_ladder_invariants(p::CorkscrewParams)
    invariants = Dict{String,Vector{Float64}}(
        "chi_mean" => Float64[], "cot_beta_mid" => Float64[],
        "kh_over_H" => Float64[], "envelope_slope" => Float64[],
        "gamma2_over_gamma1" => Float64[], "v_peak1_ms" => Float64[],
        "wobble_period_s" => Float64[], "n_res" => Float64[])
    for scale in (1.0, PHI, PHI * PHI)
        pp = scale_params(p, scale)
        push!(invariants["chi_mean"], mean_chirality(pp))
        push!(invariants["cot_beta_mid"], thrust_ratio([pp.H / 2.0], pp)[1])
        push!(invariants["kh_over_H"], helix_wavenumber(pp) * pp.H)
        push!(invariants["envelope_slope"], envelope_slope_straight(pp))
        push!(invariants["gamma2_over_gamma1"], gamma2(pp) / pp.Gamma1)
        push!(invariants["v_peak1_ms"], lamb_oseen_peak(pp.Gamma1, pp.R1)[2])
        push!(invariants["wobble_period_s"], TWO_PI / precession_omega(pp))
        push!(invariants["n_res"], bragg_resonance_kelvin(pp))
    end
    return invariants
end

"All closed quantities of the unified principle in one dictionary (SI).
~RU~ Все замкнутые величины единого принципа в одном словаре (СИ)."
function unified_state_summary(p::CorkscrewParams)
    omega_p = precession_omega(p)
    kh = helix_wavenumber(p)
    r_pk1, v_pk1 = lamb_oseen_peak(p.Gamma1, p.R1)
    r_pk2, v_pk2 = lamb_oseen_peak(gamma2(p), p.R2)
    kappa_mid, tau_mid = frenet_serret_conical_helix(kh * p.H / 2.0, p)
    w_vals = pumping_velocity(linspace(1e-6, p.H, 20001), p)
    return Dict{String,Any}(
        "field" => Dict{String,Any}(
            "Gamma1_m2_s" => p.Gamma1, "Gamma2_m2_s" => gamma2(p),
            "Gamma2_over_Gamma1" => gamma2(p) / p.Gamma1,
            "nu_eff_m2_s" => p.nu,
            "r_peak_over_Rc" => BURGERS_ROTT_RPEAK_OVER_RC,
            "V_peak1_ms" => v_pk1, "V_peak2_ms" => v_pk2,
            "r_peak1_m" => r_pk1, "r_peak2_m" => r_pk2),
        "axes" => Dict{String,Any}(
            "H_m" => p.H, "R1_m" => p.R1, "R2_m" => p.R2,
            "alpha_deg" => p.alpha_deg,
            "envelope_slope_m_per_m" => envelope_slope_straight(p),
            "axis_offset_at_H_m" => p.H * tan_alpha(p)),
        "cores" => Dict{String,Any}(
            "core_diffusion_law" => "R_c^2(t) = R_c0^2 + 4 nu t",
            "Rc1_at_Tw_m" => core_radius(p.R1, p.nu, TWO_PI / omega_p),
            "Rc2_mid_at_Tw_m" => lateral_core_radius([p.H / 2.0], p, TWO_PI / omega_p)[1]),
        "phase" => Dict{String,Any}(
            "k_h_rad_per_m" => kh,
            "Omega_p_rad_s" => omega_p,
            "wobble_period_s" => TWO_PI / omega_p,
            "tremble_freq_hz" => tremble_frequency(p) / TWO_PI,
            "flexural_wave_freq_hz" => flexural_wave_frequency(p) / TWO_PI,
            "screwing_speed_m_s" => omega_p / kh,
            "handedness_sigma" => p.handedness),
        "corkscrew" => Dict{String,Any}(
            "chi_formula" => "chi(z) = 2 H z / (4 z^2 + H^2)",
            "chi_max" => 0.5, "chi_max_at_z_over_H" => 0.5,
            "chi_mean_ln5_over_4" => mean_chirality(p),
            "cot_beta_formula" => "cot(beta) = 2 z / H",
            "cot_beta_at_ground" => 0.0, "cot_beta_at_cloud" => 2.0,
            "cot_beta_mean" => 1.0,
            "w_pump_max_ms" => maximum(w_vals),
            "w_pump_mean_ms" => sum(w_vals) / length(w_vals),
            "helix_length_m" => helix_length(p),
            "straight_axis_length_m" => p.H / cos(deg2rad(p.alpha_deg)),
            "bragg_n_res" => bragg_resonance_kelvin(p),
            "frenet_kappa_mid_m1" => kappa_mid,
            "frenet_tau_mid_m1" => tau_mid),
        "kelvin_tie_in" => Dict{String,Any}(
            "omega1_LIA_rad_s" => kelvin_lia_omega(1),
            "gamma_pi_certified_s1" => GAMMA_PI_CERTIFIED,
            "gamma_pi_formula_s1" => pi_needle_gamma_certified(),
            "Q1_quality" => kelvin_quality_factor(GAMMA_PI_CERTIFIED)))
end
