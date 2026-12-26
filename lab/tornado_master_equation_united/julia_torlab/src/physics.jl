# =====================================================================
# TorLab.physics -- faithful Julia port of the master-equation physics
# core (the closed-form letters W, K, H, T2, the SI balanced branch q*
# and the tornado_state design family).
#
# English: every formula mirrors master_equation.py exactly; constants,
# defaults and anchors are byte-for-byte the same values. The Julia clone
# does NOT modify the Python core -- this file is an independent
# implementation of the same equations, verified against the same
# identities (see verify.jl / runtests.jl).
#
# ~RU~
# TorLab.physics -- точный Julia-порт физического ядра мастер-уравнения
# (замкнутые буквы W, K, H, T2, SI-равновесная ветвь q* и семейство
# tornado_state). Каждая формула зеркалит master_equation.py; константы,
# значения по умолчанию и якоря -- те же числа. Клон НЕ меняет Python-ядро:
# этот файл -- независимая реализация тех же уравнений, проверяемая теми же
# тождествами (см. verify.jl / runtests.jl).
# =====================================================================

module physics

export PHI, TWO_PI, THETA_B, H_BASE, R1_BASE, R2_BASE, ALPHA_DEG,
       GAMMA1_BASE, NU_BASE, KAPPA_W, A_SNAKE, OMEGA_W_REL, M_TREM,
       RC_MOORE, V_MOORE, SHEAR_S_THETA, PI_A, PI_L, N_STATIONS,
       GAMMA_PI_CERTIFIED,
       MASTER_EQUATION_DIMENSIONLESS, MASTER_EQUATION_SI,
       MASTER_EQUATION_CORKSCREW,
       CorkscrewParams, SiConfig, gamma2, tan_alpha, gamma0,
       lamb_oseen, core_radius, burgers_rott_peak_x, lamb_oseen_peak,
       precession_omega, tremble_frequency, flexural_wave_frequency,
       kelvin_lia_omega, pi_needle_gamma_certified, kelvin_quality_factor,
       straight_axis_offset, lateral_core_radius, envelope_straight,
       envelope_slope_straight, helix_wavenumber, helix_phase, screw_axis,
       local_pitch_tan_beta, chirality, mean_chirality, thrust_ratio,
       pumping_velocity, helix_length, bragg_resonance_kelvin,
       si_r_c_profile, si_u_max_profile, si_zeta_axis_exact,
       si_conical_state, si_condensation_funnel_radius,
       evaluate_si_conical_master,
       SCALABLE_FIELDS, ScalingProfile, scale_cost_estimate,
       design_tangential_profile, design_pressure_deficit,
       design_core_vorticity, design_circulation,
       EF_BOUNDS, ef_scale_class

# ---------------------------------------------------------------------
# record constants (mirrored from master_equation.py)
# ---------------------------------------------------------------------

const PHI = (1.0 + sqrt(5.0)) / 2.0
const TWO_PI = 2.0 * π
const H_BASE = 1200.0            # trunk height (cloud base), m
const R1_BASE = 40.0             # core radius of the main cylinder, m
const R2_BASE = 25.0             # lateral cylinder core at the ground, m
const ALPHA_DEG = 10.0           # lateral cylinder tilt, deg
const GAMMA1_BASE = 33000.0      # main trunk circulation, m^2/s
const NU_BASE = 1.0              # effective turbulent viscosity, m^2/s
const KAPPA_W = 0.08             # precession fraction of the core-edge rate
const A_SNAKE = 0.10             # bending Kelvin-wave amplitude fraction
const OMEGA_W_REL = 0.8          # bending-wave frequency fraction of Omega_p
const M_TREM = 6.0               # tremble frequency = m_trem * Omega_p

const RC_MOORE = 53.6861631170474          # m, Moore couplet anchor R_c
const V_MOORE = 23.25                      # m/s, Moore couplet peak speed
const SHEAR_S_THETA = V_MOORE / RC_MOORE   # V_max/R_c core shear, 1/s
const PI_A = π / 1200.0                    # needle radius fraction of R_c
const PI_L = π / 30.0                      # needle length fraction of R_c
const N_STATIONS = 30                      # antenna tiers along the trunk
const GAMMA_PI_CERTIFIED = 1.3728838912813e-3  # 1/s, Moore couplet

const MASTER_EQUATION_DIMENSIONLESS =
    "du/dt = P[ u x omega + s_mode(t) B_b(u) + C(u; f) + N(u; w_f, w_s, w_k) " *
    "+ P_pi(u; gamma) ] - nu Lap u ,   omega = curl u ,  nu = 1/Re ,  div u = 0"
const MASTER_EQUATION_SI =
    "dq/dt = -div F(q) + div tau(u,T) + M(q) + F_s + C(f) + G(Cs) + N(q; w) " *
    "+ C_hold(q) ,   q = (rho, rho u, rho e_tot)"
const MASTER_EQUATION_CORKSCREW =
    "Unified dynamical principle (corkscrew): " *
    "du/dt = P[ u x omega + s_mode B_b(u) + C(u; f) + N(u) + P_pi(u; gamma) ] - nu Lap u ; " *
    "dA2/dt = u1(A2) ;  dR_ci^2/dt = 4 nu ;  psi(z,t) = k_h z - sigma Omega_p t ; " *
    "R_env(z,t) = max(R1, |A2| + R_c2(z,t)) ; " *
    "chi(z) = sin(beta) cos(beta) = 2Hz/(4z^2+H^2) ;  |F_z^ind|/|F_theta| = cot(beta) = 2z/H ; " *
    "w_cs = sigma chi u_theta2 ,   k_h = 2/(H tan(alpha)) ,  Omega_p = kappa_w Gamma1/(2 pi R1^2) ,  div u = 0"

# ---------------------------------------------------------------------
# CorkscrewParams / SiConfig
# ---------------------------------------------------------------------

"""
Parameters of the two-cylinder corkscrew (SI; design values) -- mirrored
from master_equation.CorkscrewParams.

~RU~
Параметры двухцилиндрового винта (SI; проектные значения) -- зеркало
master_equation.CorkscrewParams.
"""
Base.@kwdef mutable struct CorkscrewParams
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
    scale::Float64 = 1.0        # phi-ladder multiplier SCALE = phi^k
    handedness::Int = 1         # sigma = +1 right-handed screw
end

"Golden-ratio relation Gamma2 = Gamma1/phi (as R1/R2 = phi). ~RU~ Золотое
отношение Gamma2 = Gamma1/phi (как R1/R2 = phi)."
gamma2(p::CorkscrewParams) = p.Gamma1 / PHI

"tan(alpha) of the lateral tilt. ~RU~ tan(alpha) наклона бокового цилиндра."
tan_alpha(p::CorkscrewParams) = tan(deg2rad(p.alpha_deg))

"""
Control vector of the dimensional SI (r, z) conical solver -- mirrored
from master_equation.SiConfig (all fields SI; defaults are the committed
sounding/panel values).

~RU~
Вектор управления размерного SI-конического солвера (r, z) -- зеркало
master_equation.SiConfig (все поля SI; значения по умолчанию --
зафиксированные зондировочные/панельные).
"""
Base.@kwdef mutable struct SiConfig
    rho_s::Float64 = 1.1104            # kg/m^3 (OUN 72357 surface)
    u_max_ref::Float64 = 30.0          # m/s near-ground peak tangential
    delta_lcl_pa::Float64 = 850.0      # Pa LCL pressure-drop threshold
    cone_mode::String = "smooth_tanh"  # cylinder | linear | smooth_tanh
    r0_m::Float64 = 35.0               # core radius at the ground, m
    alpha_c::Float64 = 0.08            # cone half-opening tangent
    z_top_m::Float64 = 1200.0          # trunk height, m
    z_trans_m::Float64 = 250.0         # smooth near-ground transition, m
    conserve_circulation::Bool = true  # Gamma(z) = 2 pi r_c u_max ~ const
    w_up_peak_ms::Float64 = 18.0       # stream-function peak updraft, m/s
    domain_radius_m::Float64 = 350.0   # radial extent of the grid, m
    nr::Int = 80                       # radial nodes
    nz::Int = 64                       # vertical nodes
end

"Gamma0 = 2 pi r0 u_max of the SI config. ~RU~ Gamma0 = 2 pi r0 u_max SI-конфига."
gamma0(cfg::SiConfig) = 2.0 * π * cfg.r0_m * cfg.u_max_ref

# ---------------------------------------------------------------------
# exact NS primitives
# ---------------------------------------------------------------------

"""
Exact Navier-Stokes solution: u_t(r) = Gamma/(2 pi r) (1 - exp(-r^2/Rc^2)).
Scalar or array `r`.

~RU~
Точное решение НС: u_t(r) = Gamma/(2 pi r) (1 - exp(-r^2/Rc^2)).
Скалярный или массивный `r`.
"""
lamb_oseen(r::Real, gamma::Real, rc::Real) =
    gamma / (TWO_PI * max(r, 1e-12)) * (1.0 - exp(-(r * r) / (rc * rc)))
lamb_oseen(r::AbstractVector, gamma::Real, rc::Real) =
    [lamb_oseen(ri, gamma, rc) for ri in r]

"""
Exact NS core-diffusion law: R_c^2(t) = R_c0^2 + 4 nu t.

~RU~
Точный закон вязкой диффузии ядра НС: R_c^2(t) = R_c0^2 + 4 nu t.
"""
core_radius(rc0::Real, nu::Real, t::Real) =
    sqrt(rc0 * rc0 + 4.0 * nu * max(t, 0.0))

"""
Root x* of e^x = 1 + 2x (Lamb-Oseen peak) by 200 bisection steps to
machine epsilon; the same equation defines the Burgers-Rott peak.

~RU~
Корень x* уравнения e^x = 1 + 2x (пик Лэмба-Озеена) 200 шагами бисекции
до машинного эпсилона; то же уравнение задаёт пик Бургерса-Ротта.
"""
function burgers_rott_peak_x()::Float64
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

"""
Lamb-Oseen vortex peak: r_peak = sqrt(x*) Rc,
V_peak = Gamma/(2 pi r_peak) (1 - e^{-x*}).

~RU~
Пик вихря Лэмба-Озеена: r_peak = sqrt(x*) Rc,
V_peak = Gamma/(2 pi r_peak) (1 - e^{-x*}).
"""
function lamb_oseen_peak(gamma::Real, rc::Real)::Tuple{Float64,Float64}
    x = BURGERS_ROTT_X
    r_peak = sqrt(x) * rc
    v_peak = gamma / (TWO_PI * r_peak) * (1.0 - exp(-x))
    return r_peak, v_peak
end

# ---------------------------------------------------------------------
# letters W (precession) and K (Kelvin bending wave)
# ---------------------------------------------------------------------

"""
Letter W: Omega_p = kappa_w Gamma1/(2 pi R1^2) -- precession of the
tilted axis about the vertical (m=1 mode).

~RU~
Буква W: Omega_p = kappa_w Gamma1/(2 pi R1^2) -- прецессия наклонной оси
около вертикали (мода m=1).
"""
precession_omega(p::CorkscrewParams) =
    p.kappa_w * p.Gamma1 / (TWO_PI * p.R1^2)

"Azimuthal tremble: omega_t = m_trem Omega_p. ~RU~ Азимутальное дрожание:
omega_t = m_trem Omega_p."
tremble_frequency(p::CorkscrewParams) = p.m_trem * precession_omega(p)

"Letter K (snake): omega_w = 0.8 Omega_p. ~RU~ Буква K (змейка):
omega_w = 0.8 Omega_p."
flexural_wave_frequency(p::CorkscrewParams) =
    p.omega_w_rel * precession_omega(p)

"""
Spectrum of the bending Kelvin modes (local induction):
omega_k = (2 S_theta/pi_L^2) ln(1/Pi_a) sin^2(pi k/(2 N)).

~RU~
Спектр изгибных Кельвиновских мод (локальная индукция):
omega_k = (2 S_theta/pi_L^2) ln(1/Pi_a) sin^2(pi k/(2 N)).
"""
kelvin_lia_omega(k::Int) =
    (2.0 * SHEAR_S_THETA / PI_L^2) * log(1.0 / PI_A) *
    sin(π * k / (2.0 * N_STATIONS))^2

"""
Certified pi-antenna closure:
gamma = n_theta C_n V Pi_a ln(1+Pi_l)/(pi R Pi_l) on the Moore anchor.

~RU~
Сертифицированное замыкание пи-антенны:
gamma = n_theta C_n V Pi_a ln(1+Pi_l)/(pi R Pi_l) на якоре Мура.
"""
pi_needle_gamma_certified(n_theta::Int=4, c_n::Float64=1.0) =
    (n_theta * c_n * V_MOORE * PI_A * log(1.0 + PI_L)) / (π * RC_MOORE * PI_L)

"Quality factor of the fundamental bending mode Q1 = omega_1/gamma.
~RU~ Добротность фундаментальной изгибной моды Q1 = omega_1/gamma."
kelvin_quality_factor(gamma::Real) = kelvin_lia_omega(1) / gamma

# ---------------------------------------------------------------------
# letter T2: the two-cylinder envelope (straight base case)
# ---------------------------------------------------------------------

"Straight tilt of the base system: d0(z) = z tan(alpha). ~RU~ Прямой наклон
базовой системы: d0(z) = z tan(alpha)."
straight_axis_offset(z::Real, p::CorkscrewParams) = z * tan_alpha(p)
straight_axis_offset(z::AbstractVector, p::CorkscrewParams) =
    [straight_axis_offset(zi, p) for zi in z]

"""
Lateral cylinder core: linear widening with height (0.5 fraction over H)
plus the exact viscous growth R_c^2 = R_c0^2 + 4 nu t.

~RU~
Ядро бокового цилиндра: линейное расширение с высотой (доля 0.5 на H)
плюс точный вязкий рост R_c^2 = R_c0^2 + 4 nu t.
"""
function lateral_core_radius(z::Real, p::CorkscrewParams, t::Real)
    r2z = p.R2 * (1.0 + 0.5 * clamp(z / p.H, 0.0, 1.0))
    return sqrt(r2z * r2z + 4.0 * p.nu * max(t, 0.0))
end
lateral_core_radius(z::AbstractVector, p::CorkscrewParams, t::Real) =
    [lateral_core_radius(zi, p, t) for zi in z]

"""
Letter T2 (base case): R_env = max(R1, d0(z) + R_c2(z,t)).

~RU~
Буква T2 (базовый случай): R_env = max(R1, d0(z) + R_c2(z,t)).
"""
envelope_straight(z::Real, p::CorkscrewParams, t::Real=0.0) =
    max(p.R1, straight_axis_offset(z, p) + lateral_core_radius(z, p, t))
envelope_straight(z::AbstractVector, p::CorkscrewParams, t::Real=0.0) =
    [envelope_straight(zi, p, t) for zi in z]

"Envelope slope in the z-linear regime: exactly tan(alpha). ~RU~ Наклон
огибающей в z-линейном режиме: точно tan(alpha)."
envelope_slope_straight(p::CorkscrewParams) = tan_alpha(p)

# ---------------------------------------------------------------------
# letter H: the conical screw axis
# ---------------------------------------------------------------------

"""
Winding wavenumber of the corkscrew: k_h = 2/(H tan(alpha)) -- the
chiral-optimum closure (beta* = 45 deg at mid-height).

~RU~
Волновое число намотки винта: k_h = 2/(H tan(alpha)) -- хирально-оптимальное
замыкание (beta* = 45 град на середине высоты).
"""
helix_wavenumber(p::CorkscrewParams) = 2.0 / (p.H * tan_alpha(p))

"""
Helical phase transport: psi(z,t) = k_h z - sigma Omega_p t (sigma =
handedness). The vertical phase speed Omega_p/k_h is a phase speed, not a
fluid speed.

~RU~
Транспорт винтовой фазы: psi(z,t) = k_h z - sigma Omega_p t (sigma --
рукость). Вертикальная фазовая скорость Omega_p/k_h -- фазовая, а не
скорость жидкости.
"""
helix_phase(z::Real, t::Real, p::CorkscrewParams) =
    p.handedness * (helix_wavenumber(p) * z - precession_omega(p) * t)
helix_phase(z::AbstractVector, t::Real, p::CorkscrewParams) =
    [helix_phase(zi, t, p) for zi in z]

"""
Axis of the corkscrew lateral cylinder: conical helix
A2(z,t) = (rho cos psi, rho sin psi, z), rho(z) = z tan(alpha).

~RU~
Ось бокового цилиндра винта: коническая спираль
A2(z,t) = (rho cos psi, rho sin psi, z), rho(z) = z tan(alpha).
"""
function screw_axis(z::Real, t::Real, p::CorkscrewParams)
    rho = straight_axis_offset(z, p)
    psi = helix_phase(z, t, p)
    return (rho * cos(psi), rho * sin(psi), z)
end

"Local tangent of the thread pitch angle: tan(beta(z)) = H/(2z).
~RU~ Локальный тангенс угла шага резьбы: tan(beta(z)) = H/(2z)."
local_pitch_tan_beta(z::Real, p::CorkscrewParams) = p.H / (2.0 * max(z, 1e-12))
local_pitch_tan_beta(z::AbstractVector, p::CorkscrewParams) =
    [local_pitch_tan_beta(zi, p) for zi in z]

"""
Letter H: chiral coupling chi(z) = sin(beta) cos(beta) = 2Hz/(4z^2+H^2);
maximum chi_max = 1/2 at z = H/2 (beta* = 45 deg).

~RU~
Буква H: хиральная связь chi(z) = sin(beta) cos(beta) = 2Hz/(4z^2+H^2);
максимум chi_max = 1/2 при z = H/2 (beta* = 45 град).
"""
chirality(z::Real, p::CorkscrewParams) =
    2.0 * p.H * z / (4.0 * z * z + p.H * p.H)
chirality(z::AbstractVector, p::CorkscrewParams) =
    [chirality(zi, p) for zi in z]

"Mean chirality of the cone: <chi> = ln(5)/4 (exact antiderivative).
~RU~ Средняя хиральность конуса: <chi> = ln(5)/4 (точная первообразная)."
mean_chirality(p::CorkscrewParams) = log(5.0) / 4.0

"""
Induced axial thrust: |F_z^ind|/|F_theta| = cot(beta(z)) = 2z/H.

~RU~
Индуцированная осевая тяга: |F_z^ind|/|F_theta| = cot(beta(z)) = 2z/H.
"""
thrust_ratio(z::Real, p::CorkscrewParams) = 2.0 * z / p.H
thrust_ratio(z::AbstractVector, p::CorkscrewParams) =
    [thrust_ratio(zi, p) for zi in z]

"""
Axial pumping of the corkscrew: w_cs(z) = sigma chi(z) u_theta2(z,t) --
the chiral conversion of the lateral cylinder's azimuthal speed into a
vertical one (u_theta2 via the Lamb-Oseen peak of Gamma2).

~RU~
Осевая накачка винта: w_cs(z) = sigma chi(z) u_theta2(z,t) -- хиральное
преобразование азимутальной скорости бокового цилиндра в вертикальную
(u_theta2 через пик Лэмба-Озеена для Gamma2).
"""
function pumping_velocity(z::Real, p::CorkscrewParams, t::Real=0.0)
    rc = lateral_core_radius(z, p, t)
    _, u_th2 = lamb_oseen_peak(gamma2(p), rc)
    return p.handedness * chirality(z, p) * u_th2
end
pumping_velocity(z::AbstractVector, p::CorkscrewParams, t::Real=0.0) =
    [pumping_velocity(zi, p, t) for zi in z]

"""
Length of the helical axis (closed form):
L = int_0^H sqrt(1 + tan^2(alpha) (1 + k_h^2 z^2)) dz.

~RU~
Длина винтовой оси (закрытая форма):
L = int_0^H sqrt(1 + tan^2(alpha) (1 + k_h^2 z^2)) dz.
"""
function helix_length(p::CorkscrewParams)::Float64
    ta = tan_alpha(p)
    kh = helix_wavenumber(p)
    A = 1.0 + ta * ta
    B = (kh * ta)^2
    H = p.H
    return (H / 2.0) * sqrt(A + B * H * H) +
           (A / (2.0 * sqrt(B))) * asinh(H * sqrt(B / A))
end

"""
Bragg synchronism of the winding with the bending Kelvin modes:
n_res = k_h H/pi = 2/(pi tan(alpha)).

~RU~
Брэгговский синхронизм намотки с изгибными Кельвиновскими модами:
n_res = k_h H/pi = 2/(pi tan(alpha)).
"""
bragg_resonance_kelvin(p::CorkscrewParams) =
    helix_wavenumber(p) * p.H / π

# ---------------------------------------------------------------------
# SI balanced branch q*
# ---------------------------------------------------------------------

"""
Core radius r_c(z) of the SI solver (three cone modes: cylinder, linear,
smooth_tanh). Scalar or array.

~RU~
Радиус ядра r_c(z) SI-солвера (три режима конуса: cylinder, linear,
smooth_tanh). Скаляр или массив.
"""
function si_r_c_profile(z::Real, cfg::SiConfig)::Float64
    if cfg.cone_mode == "cylinder"
        return cfg.r0_m
    elseif cfg.cone_mode == "linear"
        return cfg.r0_m + cfg.alpha_c * max(z, 0.0)
    elseif cfg.cone_mode == "smooth_tanh"
        z_pos = max(z, 0.0)
        return cfg.r0_m + cfg.alpha_c * z_pos *
               (0.35 + 0.65 * tanh(z_pos / cfg.z_trans_m))
    end
    error("неизвестный cone_mode / unknown cone_mode: $(cfg.cone_mode)")
end
si_r_c_profile(z::AbstractVector, cfg::SiConfig) =
    [si_r_c_profile(zi, cfg) for zi in z]

"""
Peak tangential velocity u_max(z): circulation-conserving or constant.

~RU~
Пиковая тангенциальная скорость u_max(z): с сохранением циркуляции или
постоянная.
"""
si_u_max_profile(z::Real, cfg::SiConfig) =
    cfg.conserve_circulation ?
        gamma0(cfg) / (2.0 * π * si_r_c_profile(z, cfg)) : cfg.u_max_ref
si_u_max_profile(z::AbstractVector, cfg::SiConfig) =
    [si_u_max_profile(zi, cfg) for zi in z]

"Exact axial vorticity zeta(0, z) = 2 sqrt(e) u_max(z)/r_c(z). ~RU~ Точная
осевая завихренность zeta(0, z) = 2 sqrt(e) u_max(z)/r_c(z)."
si_zeta_axis_exact(z::Real, cfg::SiConfig) =
    2.0 * sqrt(ℯ) * si_u_max_profile(z, cfg) / si_r_c_profile(z, cfg)
si_zeta_axis_exact(z::AbstractVector, cfg::SiConfig) =
    [si_zeta_axis_exact(zi, cfg) for zi in z]

"""
Conical-trunk fields on the (r, z) grid: u_theta, u_r, u_z, Delta p.
u_theta(r, z) = u_max(z) eta exp(-(eta^2-1)/2), eta = R/r_c(z);
Delta p = -1/2 e rho_s u_max^2 exp(-eta^2) (exact cyclostrophic deficit);
meridional flow from the self-similar Stokes stream function => div u = 0.

Returns a Dict of 2D matrices shaped (nr, nz): column index = z station.

~RU~
Поля конического ствола на сетке (r, z): u_theta, u_r, u_z, Delta p.
u_theta(r, z) = u_max(z) eta exp(-(eta^2-1)/2), eta = R/r_c(z);
Delta p = -1/2 e rho_s u_max^2 exp(-eta^2) (точный циклострофический
дефицит); меридиональное течение из самоподобной функции тока Стокса =>
div u = 0. Возвращает Dict двумерных матриц размера (nr, nz):
индекс колонки -- станция z.
"""
function si_conical_state(r_1d::AbstractVector, z_1d::AbstractVector,
                          cfg::SiConfig)
    nr, nz = length(r_1d), length(z_1d)
    rc = [si_r_c_profile(zi, cfg) for zi in z_1d]
    um = [si_u_max_profile(zi, cfg) for zi in z_1d]
    u_theta = Matrix{Float64}(undef, nr, nz)
    delta_p = Matrix{Float64}(undef, nr, nz)
    u_z = Matrix{Float64}(undef, nr, nz)
    u_r = Matrix{Float64}(undef, nr, nz)
    gamma = Matrix{Float64}(undef, nr, nz)
    dp_dr = Matrix{Float64}(undef, nr, nz)
    for k in 1:nz, i in 1:nr
        eta = r_1d[i] / rc[k]
        e2 = eta * eta
        u_theta[i, k] = um[k] * eta * exp(-0.5 * (e2 - 1.0))
        delta_p[i, k] = -0.5 * ℯ * cfg.rho_s * um[k]^2 * exp(-e2)
        u_z[i, k] = cfg.w_up_peak_ms * exp(-e2)
        gamma[i, k] = TWO_PI * r_1d[i] * u_theta[i, k]
        dp_dr[i, k] = r_1d[i] > 1e-12 ?
            cfg.rho_s * u_theta[i, k]^2 / max(r_1d[i], 1e-12) : 0.0
        # stream function: psi = 0.5 w_peak r_c^2 (1 - exp(-eta^2))
        dpsi_dz = _dpsi_dz(r_1d[i], z_1d[k], rc, k, cfg, z_1d)
        u_r[i, k] = r_1d[i] > 1e-9 ? -dpsi_dz / max(r_1d[i], 1e-9) : 0.0
    end
    zeta_axis = [si_zeta_axis_exact(zi, cfg) for zi in z_1d]
    return Dict{String,Any}(
        "r_c" => rc, "u_max" => um,
        "u_theta" => u_theta, "u_r" => u_r, "u_z" => u_z,
        "delta_p" => delta_p, "dp_dr_analytic" => dp_dr,
        "gamma" => gamma, "zeta_axis" => zeta_axis)
end

function _dpsi_dz(r::Float64, z::Float64, rc::Vector{Float64},
                  k::Int, cfg::SiConfig, z_1d::AbstractVector)
    # d psi/dz via central differences of r_c(z) (matches np.gradient idea)
    eps_z = 1e-3
    rc_up = si_r_c_profile(z + eps_z, cfg)
    rc_dn = si_r_c_profile(max(z - eps_z, 0.0), cfg)
    slope = (rc_up - rc_dn) / (eps_z + min(z, eps_z))
    eta = r / rc[k]
    return cfg.w_up_peak_ms * rc[k] * slope *
           (1.0 - (1.0 + eta * eta) * exp(-eta * eta))
end

"""
Visible condensation funnel R_funnel(z) from |Delta p| >= Delta p_LCL:
R_funnel(z) = r_c(z) sqrt(-ln(delta_lcl / (1/2 e rho_s u_max(z)^2)))
where the axis deficit exceeds the LCL threshold, else 0.

~RU~
Видимая конденсационная воронка R_funnel(z) из |Delta p| >= Delta p_LCL:
R_funnel(z) = r_c(z) sqrt(-ln(delta_lcl / (1/2 e rho_s u_max(z)^2))),
если дефицит на оси превышает порог LCL, иначе 0.
"""
function si_condensation_funnel_radius(z::Real, cfg::SiConfig)::Float64
    rc = si_r_c_profile(z, cfg)
    um = si_u_max_profile(z, cfg)
    p_axis = 0.5 * ℯ * cfg.rho_s * um * um
    ratio = cfg.delta_lcl_pa / max(p_axis, 1e-12)
    return ratio < 1.0 ? rc * sqrt(-log(clamp(ratio, 1e-12, 1.0))) : 0.0
end
si_condensation_funnel_radius(z::AbstractVector, cfg::SiConfig) =
    [si_condensation_funnel_radius(zi, cfg) for zi in z]

"""
The precise SI solver of the master equation on the (r, z) grid: solves
the balanced branch q* as a field and returns the numerical diagnostics
(cyclostrophic residual, near-axis vorticity ratio, funnel radius, peak
winds). Mirrors master_equation.evaluate_si_conical_master.

~RU~
Точный SI-солвер мастер-уравнения на сетке (r, z): решает равновесную
ветвь q* как поле и возвращает численные диагностики (циклострофический
остаток, окол осевое отношение завихренности, радиус воронки, пиковые
ветра). Зеркало master_equation.evaluate_si_conical_master.
"""
function evaluate_si_conical_master(cfg::SiConfig)
    (cfg.nr < 3 || cfg.nz < 3) &&
        error("SI-солвер требует сетку не меньше 3x3 / SI solver needs >= 3x3")
    r_1d = collect(range(0.0, cfg.domain_radius_m; length=cfg.nr))
    z_1d = collect(range(0.0, cfg.z_top_m; length=cfg.nz))
    cone = si_conical_state(r_1d, z_1d, cfg)
    r_funnel = si_condensation_funnel_radius(z_1d, cfg)

    # cyclostrophic residual: numeric d(Delta p)/dr vs analytic (interior)
    dθ = r_1d[2] - r_1d[1]
    cyclo_rms = 0.0
    for k in 1:cfg.nz, i in 3:cfg.nr-2
        num = (cone["delta_p"][i+1, k] - cone["delta_p"][i-1, k]) / (2dθ)
        cyclo_rms += (num - cone["dp_dr_analytic"][i, k])^2
    end
    cyclo_rms = sqrt(cyclo_rms / max((cfg.nz) * (cfg.nr - 4), 1))

    # near-axis vorticity: grid ratio vs exact 2 sqrt(e) u_max/r_c
    dr = r_1d[2] - r_1d[1]
    zeta_num_z0 = (cone["u_theta"][2, 1] - cone["u_theta"][1, 1]) / dr * 2.0
    zeta_exact_z0 = si_zeta_axis_exact(0.0, cfg)

    # divergence RMS on interior nodes (full cylindrical operator:
    # dur/dr + ur/r + duz/dz; ur/r is the term without which the
    # cylindrical divergence is not the divergence)
    div_rms = 0.0
    for k in 2:cfg.nz-1, i in 2:cfg.nr-1
        dur = (cone["u_r"][i+1, k] - cone["u_r"][i-1, k]) / (2 * dr)
        duz = (cone["u_z"][i, k+1] - cone["u_z"][i, k-1]) /
              (2 * (z_1d[2] - z_1d[1]))
        div_rms += (dur + cone["u_r"][i, k] / max(r_1d[i], 1e-12) + duz)^2
    end
    div_rms = sqrt(div_rms / max((cfg.nz - 2) * (cfg.nr - 2), 1))

    metrics = Dict{String,Any}(
        "cone_mode" => cfg.cone_mode,
        "grid" => Any[cfg.nr, cfg.nz],
        "r_c_ground_m" => cone["r_c"][1],
        "r_c_top_m" => cone["r_c"][end],
        "u_theta_max_ms" => maximum(cone["u_theta"]),
        "delta_p_min_pa" => minimum(cone["delta_p"]),
        "r_funnel_max_m" => maximum(r_funnel),
        "r_funnel_top_m" => r_funnel[end],
        "zeta_axis_num_s1" => zeta_num_z0,
        "zeta_axis_exact_sqrt_e_s1" => zeta_exact_z0,
        "zeta_exact_rel_err" =>
            abs(zeta_num_z0 - zeta_exact_z0) / max(zeta_exact_z0, 1e-12),
        "cyclostrophic_residual_pa_per_m" => cyclo_rms,
        "divergence_rms_1_s" => div_rms,
        "gamma_ground_m2_s" => 2.0 * π * cfg.r0_m * cfg.u_max_ref)
    return Dict{String,Any}("r_1d" => r_1d, "z_1d" => z_1d,
                            "cone" => cone, "r_funnel" => r_funnel,
                            "metrics" => metrics)
end

# ---------------------------------------------------------------------
# scaling knobs (SCALABLE_FIELDS + ScalingProfile) -- mirrored
# ---------------------------------------------------------------------

"""
Scalable knobs registry -- mirrored from master_equation.SCALABLE_FIELDS:
name => (label, kind, default, cost(v) in bytes).

~RU~
Реестр ручек масштабирования -- зеркало master_equation.SCALABLE_FIELDS:
имя => (подпись, тип, значение по умолчанию, cost(v) в байтах).
"""
const SCALABLE_FIELDS = Dict{String,Any}(
    "si_grid_nr" => Dict("label" => "SI solver radial nodes nr",
                         "kind" => Int, "default" => 80,
                         "cost" => v -> v * 64 * 8 * 10),
    "si_grid_nz" => Dict("label" => "SI solver vertical nodes nz",
                         "kind" => Int, "default" => 64,
                         "cost" => v -> 80 * v * 8 * 10),
    "si_radius_m" => Dict("label" => "SI domain radius (m)",
                          "kind" => Float64, "default" => 350.0,
                          "cost" => v -> 80 * 64 * 8 * 10),
    "z_stations" => Dict("label" => "corkscrew z-resolution (points)",
                         "kind" => Int, "default" => 100001,
                         "cost" => v -> v * 8 * 6),
    "helix_quad_n" => Dict("label" => "helix quadrature points",
                           "kind" => Int, "default" => 2000001,
                           "cost" => v -> v * 8 * 3),
    "scene_segs" => Dict("label" => "3D scene angular segments",
                         "kind" => Int, "default" => 64,
                         "cost" => v -> v * 240 * 3 * 8),
    "tube_points" => Dict("label" => "3D helix tube samples",
                          "kind" => Int, "default" => 240,
                          "cost" => v -> v * 8 * 3),
    "debris_rings" => Dict("label" => "3D debris ring count",
                           "kind" => Int, "default" => 12,
                           "cost" => v -> v * 2048 * 3 * 8),
    "render_size" => Dict("label" => "3D render size (px)",
                          "kind" => Int, "default" => 1024,
                          "cost" => v -> v * v * 4),
    "reynolds" => Dict("label" => "Reynolds number Re (nu = 1/Re)",
                       "kind" => Float64, "default" => 1000.0,
                       "cost" => v -> 0),
)

"""
Overrides of the scalable knobs; everything unset keeps its default
(deliberately no upper bound: the cost model only warns).

~RU~
Переопределения ручек масштабирования; незаданное держит значение по
умолчанию (верхних пределов сознательно нет: модель стоимости только
предупреждает).
"""
Base.@kwdef mutable struct ScalingProfile
    overrides::Dict{String,Any} = Dict{String,Any}()
end

function ScalingProfile(pairs::Vector{Pair{String,Any}})
    prof = ScalingProfile(overrides=Dict{String,Any}(pairs))
    return validate_profile!(prof)
end

function validate_profile!(prof::ScalingProfile)
    for (name, value) in collect(prof.overrides)
        haskey(SCALABLE_FIELDS, name) ||
            error("unknown scalable field: $name")
        spec = SCALABLE_FIELDS[name]
        prof.overrides[name] = spec["kind"](value)
    end
    return prof
end

get_knob(prof::ScalingProfile, name::AbstractString) =
    get(prof.overrides, String(name), SCALABLE_FIELDS[String(name)]["default"])
"""
Build the SiConfig of this profile (validated overrides only).

~RU~
Собрать SiConfig профиля (только провалидированные переопределения).
"""
function si_config(prof::ScalingProfile; base::SiConfig=SiConfig())
    return SiConfig(
        rho_s=base.rho_s, u_max_ref=base.u_max_ref,
        delta_lcl_pa=base.delta_lcl_pa, cone_mode=base.cone_mode,
        r0_m=base.r0_m, alpha_c=base.alpha_c, z_top_m=base.z_top_m,
        z_trans_m=base.z_trans_m, conserve_circulation=base.conserve_circulation,
        w_up_peak_ms=base.w_up_peak_ms,
        domain_radius_m=Float64(get_knob(prof, "si_radius_m")),
        nr=Int(get_knob(prof, "si_grid_nr")),
        nz=Int(get_knob(prof, "si_grid_nz")))
end

"""
Human-readable cost estimate for one knob value (warning only, no cap).

~RU~
Человекочитаемая оценка стоимости значения ручки (только предупреждение,
без потолка).
"""
function scale_cost_estimate(name::AbstractString, value)::String
    spec = SCALABLE_FIELDS[String(name)]
    v = spec["kind"](value)  # validates the type
    mib = Float64(spec["cost"](v)) / (1024.0^2)
    mem = mib >= 1024.0 ? string(round(mib / 1024.0; digits=2), " GiB") :
                          string(round(mib; digits=1), " MiB")
    warn = mib > 4096.0 ? "  [!] > 4 GiB working set -- powerful hardware required" :
           mib > 512.0 ? "  [!] heavy run -- minutes of compute" : ""
    return "  $name = $v -> ~$mem intermediate buffers$warn"
end

# ---------------------------------------------------------------------
# tornado_state design family (used by the derived diagnostics)
# ---------------------------------------------------------------------

"""
tornado_state family: u_theta(r) = u_max (r/rc) exp(-(r^2-rc^2)/(2 rc^2));
maximum at r = rc.

~RU~
Семейство tornado_state: u_theta(r) = u_max (r/rc) exp(-(r^2-rc^2)/(2 rc^2));
максимум при r = rc.
"""
design_tangential_profile(r::Real, u_max::Real, rc::Real) =
    u_max * (r / rc) * exp(-(r * r - rc * rc) / (2.0 * rc * rc))
design_tangential_profile(r::AbstractVector, u_max::Real, rc::Real) =
    [design_tangential_profile(ri, u_max, rc) for ri in r]

"""
tornado_state family: cyclostrophic deficit
Delta p(r) = -1/2 e rho u_max^2 exp(-r^2/rc^2).

~RU~
Семейство tornado_state: циклострофический дефицит
Delta p(r) = -1/2 e rho u_max^2 exp(-r^2/rc^2).
"""
design_pressure_deficit(r::Real, rho::Real, u_max::Real, rc::Real) =
    -0.5 * ℯ * rho * u_max * u_max * exp(-r * r / (rc * rc))

"tornado_state family: exact zeta(0) = 2 sqrt(e) u_max/rc. ~RU~ Семейство
tornado_state: точная zeta(0) = 2 sqrt(e) u_max/rc."
design_core_vorticity(u_max::Real, rc::Real) = 2.0 * sqrt(ℯ) * u_max / rc

"tornado_state family: Gamma(R) = 2 pi R u_theta(R) -- Stokes identity.
~RU~ Семейство tornado_state: Gamma(R) = 2 pi R u_theta(R) -- тождество
Стокса."
design_circulation(radius::Real, u_max::Real, rc::Real) =
    2.0 * π * radius * design_tangential_profile(radius, u_max, rc)

# ---------------------------------------------------------------------
# EF scale (3-s gust proxy)
# ---------------------------------------------------------------------

"EF (Enhanced Fujita) 3-second gust boundaries, m/s. ~RU~ Границы 3-сек
порыва шкалы EF, м/с."
const EF_BOUNDS = ((29.0, "EF0"), (38.0, "EF1"), (49.0, "EF2"),
                   (60.0, "EF3"), (74.0, "EF4"), (89.0, "EF5"))

"""
Map a wind speed (m/s) onto the EF scale; below EF0 -> class -1.

~RU~
Сопоставить скорость ветра (м/с) шкале EF; ниже EF0 -> класс -1.
"""
function ef_scale_class(u_max_ms::Real)::Tuple{Int,String}
    cls = -1
    for (i, (lo, _)) in enumerate(EF_BOUNDS)
        u_max_ms >= lo && (cls = i - 1)
    end
    labels = ("EF0", "EF1", "EF2", "EF3", "EF4", "EF5")
    return cls, (cls >= 0 ? labels[cls+1] : "sub-EF0")
end

end # module physics
