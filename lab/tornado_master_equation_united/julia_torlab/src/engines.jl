# =====================================================================
# TorLab.engines -- the four standalone physics engines, Julia edition.
#
# English: the same four independent engines as tor_lab.engines_ext.py,
# re-implemented in Julia with its own radix-2 Cooley-Tukey FFT (no FFTW,
# no external packages). No borrowings from the physics core: each engine
# carries its own formulation and numerics.
#
# 1. SpectralDiffusionEngine  -- exact spectral diffusion exp(-nu k^2 dt)
#    + FFT Poisson recovery; reproduces R_c^2 = R_c0^2 + 4 nu t.
# 2. LagrangianSwirlEngine    -- kernel-coupled polar particle swarm.
# 3. VortexFilamentEngine     -- Biot-Savart ring stack + viscous growth, RK4.
# 4. BuoyantParcelEngine      -- Brunt-Vaisala moist parcel ODE core, RK4.
#
# ~RU~
# TorLab.engines -- четыре самостоятельных физических движка, издание для
# Julia. Те же четыре независимых движка, что и tor_lab.engines_ext.py,
# переписанные на Julia с собственным radix-2 FFT Кули-Тьюки (без FFTW и
# внешних пакетов). Без заимствований из физического ядра: каждый движок
# несёт свою формулировку и свою численную схему.
#
# 1. SpectralDiffusionEngine  -- точная спектральная диффузия
#    exp(-nu k^2 dt) + FFT-восстановление Пуассона; воспроизводит
#    R_c^2 = R_c0^2 + 4 nu t.
# 2. LagrangianSwirlEngine    -- полярный рой частиц с ядровой связью.
# 3. VortexFilamentEngine     -- стопка колец Био-Савара + вязкий рост, RK4.
# 4. BuoyantParcelEngine      -- ODE-ядро влажной частицы Брента-Вяйсяля, RK4.
# =====================================================================

module engines

using Printf: @printf, @sprintf
using Random: Xoshiro, randn
using ..lang: tr
using ..jsonx: jsonwrite

export SpectralDiffusionEngine, LagrangianSwirlEngine,
       VortexFilamentEngine, BuoyantParcelEngine,
       ENGINE_ORDER, run_engine_comparison, comparison_console_table,
       save_engines_json, fft1d!, fft2, ifft2, engine_run

const EPS_R = 1e-9

# ---------------------------------------------------------------------
# own radix-2 Cooley-Tukey FFT (power-of-two lengths)
# ---------------------------------------------------------------------

"""
In-place iterative radix-2 Cooley-Tukey FFT (power-of-two length);
`inverse=true` applies the conjugate twiddles and the 1/n factor.

~RU~
Итерационный radix-2 FFT Кули-Тьюки на месте (длина -- степень двойки);
`inverse=true` применяет сопряжённые поворачивающие множители и множитель
1/n.
"""
function fft1d!(a::Vector{ComplexF64}, inverse::Bool=false)
    n = length(a)
    (n & (n - 1)) == 0 || error("radix-2 FFT требует длину-степень двойки")
    j = 1
    for i in 1:n-1
        i < j && ((a[i], a[j]) = (a[j], a[i]))
        m = n >> 1
        while m >= 1 && j > m
            j -= m
            m >>= 1
        end
        j += m
    end
    len = 2
    while len <= n
        ang = (inverse ? 2π : -2π) / len
        wlen = ComplexF64(cos(ang), sin(ang))
        half = len ÷ 2
        for start in 1:len:n
            w = ComplexF64(1.0, 0.0)
            for k in start:start+half-1
                u = a[k]
                v = a[k + half] * w
                a[k] = u + v
                a[k + half] = u - v
                w *= wlen
            end
        end
        len <<= 1
    end
    if inverse
        inv_n = 1.0 / n
        for i in 1:n
            a[i] *= inv_n
        end
    end
    return a
end

"""
2D FFT of a square power-of-two matrix (rows then columns).

~RU~
2D FFT квадратной матрицы со стороной-степенью двойки (строки, затем
колонки).
"""
function fft2(A::Matrix{Float64})::Matrix{ComplexF64}
    n = size(A, 1)
    out = Matrix{ComplexF64}(A)
    buf = Vector{ComplexF64}(undef, n)
    for i in 1:n          # rows
        buf .= @view out[i, :]
        fft1d!(buf)
        out[i, :] .= buf
    end
    for k in 1:n          # columns
        buf .= @view out[:, k]
        fft1d!(buf)
        out[:, k] .= buf
    end
    return out
end

"Inverse 2D FFT (rows then columns, conjugated kernel). ~RU~ Обратный 2D
FFT (строки, затем колонки, сопряжённое ядро)."
function ifft2(A::Matrix{ComplexF64})::Matrix{ComplexF64}
    n = size(A, 1)
    out = copy(A)
    buf = Vector{ComplexF64}(undef, n)
    for i in 1:n
        buf .= @view out[i, :]
        fft1d!(buf, true)
        out[i, :] .= buf
    end
    for k in 1:n
        buf .= @view out[:, k]
        fft1d!(buf, true)
        out[:, k] .= buf
    end
    return out
end

# ---------------------------------------------------------------------
# shared helpers
# ---------------------------------------------------------------------

"Azimuthal mean of the tangential speed of a Cartesian field (own impl).
~RU~ Азимутальное среднее тангенциальной скорости декартова поля (своя
реализация)."
function _azimuthal_average(u::Matrix{Float64}, v::Matrix{Float64},
                            cx::Float64, cy::Float64,
                            r_edges::Vector{Float64}, dx::Float64)
    n = size(u, 1)
    nb = length(r_edges) - 1
    centers = [0.5 * (r_edges[b] + r_edges[b+1]) for b in 1:nb]
    sums = zeros(Float64, nb)
    counts = zeros(Int, nb)
    for j in 1:n, i in 1:n
        x = (i - 1 - cx) * dx
        y = (j - 1 - cy) * dx
        r = sqrt(x * x + y * y)
        b = clamp(searchsortedfirst(r_edges, r) - 1, 1, nb)
        ut = r > EPS_R ? (x * v[i, j] - y * u[i, j]) / r : 0.0
        sums[b] += ut
        counts[b] += 1
    end
    avg = [counts[b] > 0 ? sums[b] / counts[b] : NaN for b in 1:nb]
    return centers, avg
end

"Root x* of e^x = 1 + 2x (own bisection). ~RU~ Корень x* уравнения
e^x = 1 + 2x (своя бисекция)."
function _burgers_peak_x()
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

# ---------------------------------------------------------------------
# engine 1: pseudo-spectral NS vortex
# ---------------------------------------------------------------------

"""
Pseudo-spectral NS vortex with the exact spectral diffusion operator
(mirror of the Python SpectralDiffusionEngine): the vorticity is diffused
by `exp(-nu k^2 dt)` per step, the velocity is recovered through the FFT
Poisson solve, and the vorticity e-folding radius reproduces the viscous
core law `R_c^2 = R_c0^2 + 4 nu t`.

~RU~
Псевдоспектральный вихрь НС с точным спектральным оператором диффузии
(зеркало Python-SpectralDiffusionEngine): завихренность диффундирует
множителем `exp(-nu k^2 dt)` за шаг, скорость восстанавливается через
FFT-решение Пуассона, а э-фолдинг радиус завихренности воспроизводит
вязкий закон ядра `R_c^2 = R_c0^2 + 4 nu t`.
"""
Base.@kwdef mutable struct SpectralDiffusionEngine
    u_max::Float64 = 30.0
    rc0::Float64 = 35.0
    nu::Float64 = 1.0
    n_grid::Int = 96
    seconds::Int = 60
    seed::Int = 7
end

function _initial_field(e::SpectralDiffusionEngine; n::Int=e.n_grid)
    x_star = _burgers_peak_x()
    r_peak = sqrt(x_star) * e.rc0
    gamma = 2π * r_peak * e.u_max / (1.0 - exp(-x_star))
    side = 8.0 * e.rc0
    xs = [(i - 1) * side / n - side / 2.0 for i in 1:n]
    u = zeros(Float64, n, n)
    v = zeros(Float64, n, n)
    for j in 1:n, i in 1:n
        X, Y = xs[i], xs[j]
        R = sqrt(X * X + Y * Y)
        rr = max(R, 1e-9)
        ut = gamma / (2π * rr) * (1.0 - exp(-(rr * rr) / (e.rc0^2)))
        u[i, j] = -Y / max(R, 1e-9) * ut
        v[i, j] = X / max(R, 1e-9) * ut
    end
    return u, v, side
end

function engine_run(e::SpectralDiffusionEngine)
    t0 = time()
    # the own radix-2 FFT needs a power-of-two side; snap 96 -> 128 etc.
    n = 2^ceil(Int, log2(max(e.n_grid, 16)))
    u, v, side = _initial_field(e; n=n)
    dx = side / n
    # fftfreq-style wavenumbers for even n: 0,1,...,n/2-1, -n/2,...,-1
    kk = [(i - 1) <= n ÷ 2 ? Float64(i - 1) : Float64(i - 1 - n) for i in 1:n]
    kk .*= (2π / side)
    KX = [kk[i] for i in 1:n, _ in 1:n]
    KY = [kk[j] for _ in 1:n, j in 1:n]
    K2 = KX .* KX .+ KY .* KY
    K2[1, 1] = 1.0
    decay = exp.(-e.nu .* K2 .* 1.0)
    cx = cy = n / 2.0
    r_edges = [4.0 * e.rc0 * b / 80 for b in 0:80]

    t_s = Float64[]; u_max_ms = Float64[]; r_core_m = Float64[]
    r_env_m = Float64[]; energy = Float64[]; zeta_ax = Float64[]
    profile = Dict{String,Any}("r_m" => [], "u_theta_ms" => [])
    w_hat = Matrix{ComplexF64}(undef, n, n)
    for t in 0:e.seconds
        local u_cur, v_cur, omega_cur
        if t == 0
            u_cur, v_cur = u, v
            omega_cur = _curl(u_cur, v_cur, dx)
        else
            if t == 1
                omega = _curl(u, v, dx)
                copyto!(w_hat, fft2(omega))
            end
            w_hat .*= decay
            psi_hat = w_hat ./ K2
            u_cur = real.(ifft2(1im .* KY .* psi_hat))
            v_cur = real.(ifft2(-1im .* KX .* psi_hat))
            omega_cur = real.(ifft2(w_hat))
        end
        centers, u_theta = _azimuthal_average(u_cur, v_cur, cx, cy,
                                              r_edges, dx)
        # scalar vorticity azimuthal profile -> e-folding core radius
        o_sums = zeros(Float64, length(r_edges) - 1)
        o_counts = zeros(Int, length(r_edges) - 1)
        for j in 1:n, i in 1:n
            x = (i - 1 - cx) * dx
            y = (j - 1 - cy) * dx
            r = sqrt(x * x + y * y)
            b = clamp(searchsortedfirst(r_edges, r) - 1, 1,
                      length(r_edges) - 1)
            o_sums[b] += omega_cur[i, j]
            o_counts[b] += 1
        end
        omega_prof = [o_counts[b] > 0 ? o_sums[b] / o_counts[b] : NaN
                      for b in 1:length(r_edges)-1]
        i_peak = 1
        best = -Inf
        for b in 1:length(centers)
            if isfinite(u_theta[b]) && abs(u_theta[b]) > best
                best = abs(u_theta[b]); i_peak = b
            end
        end
        u_peak = best
        r_core = r_env = centers[i_peak]
        for b in length(centers):-1:1
            if isfinite(u_theta[b]) && abs(u_theta[b]) > exp(-1) * u_peak
                r_env = centers[b]; break
            end
        end
        axis_val = isfinite(omega_prof[1]) ? omega_prof[1] : 0.0
        for b in 1:length(centers)
            if isfinite(omega_prof[b]) && omega_prof[b] < axis_val * exp(-1)
                r_core = centers[b]; break
            end
        end
        e_proxy = π * sum(isfinite(u_theta[b]) ?
                          u_theta[b]^2 * centers[b] * (centers[2]-centers[1])
                          : 0.0 for b in 1:length(centers))
        push!(t_s, Float64(t)); push!(u_max_ms, round(u_peak; digits=4))
        push!(r_core_m, round(r_core; digits=4))
        push!(r_env_m, round(r_env; digits=4))
        push!(energy, round(e_proxy; digits=1))
        push!(zeta_ax, round(axis_val; digits=5))
        if t == e.seconds
            profile["r_m"] = [round(c; digits=3) for c in centers]
            profile["u_theta_ms"] = [round(x; digits=4) for x in u_theta]
        end
    end
    law = sqrt(e.rc0^2 + 4.0 * e.nu * e.seconds)
    metrics = Dict{String,Any}(
        "grid_n" => n, "box_side_m" => round(side; digits=2),
        "peak_x_star" => round(_burgers_peak_x(); digits=12),
        "u_max_decay_final" =>
            round(u_max_ms[end] / u_max_ms[1]; digits=6),
        "core_law_ratio_final" => round(r_core_m[end] / law; digits=6),
        "wall_s" => round(time() - t0; digits=4))
    return Dict{String,Any}(
        "engine" => "spectral",
        "title_ru" => "Псевдоспектральный вихрь НС",
        "title_en" => "Pseudo-spectral NS vortex",
        "method_ru" => "завихренность диффундирует точным спектральным " *
                       "оператором exp(-nu k^2 dt); скорость -- из FFT-решения Пуассона",
        "method_en" => "vorticity diffused by the exact spectral operator " *
                       "exp(-nu k^2 dt); velocity from the FFT Poisson solve",
        "params" => Dict{String,Any}("u_max_ms" => e.u_max,
                                     "rc0_m" => e.rc0, "nu_m2_s" => e.nu,
                                     "grid" => n, "seconds" => e.seconds,
                                     "seed" => e.seed),
        "series" => Dict{String,Any}("t_s" => t_s, "u_max_ms" => u_max_ms,
                                     "r_core_m" => r_core_m,
                                     "r_env_m" => r_env_m,
                                     "energy_proxy" => energy,
                                     "zeta_axis_1_s" => zeta_ax),
        "profile" => profile, "metrics" => metrics)
end

function _curl(u::Matrix{Float64}, v::Matrix{Float64}, dx::Float64)
    n = size(u, 1)
    w = zeros(Float64, n, n)
    for j in 2:n-1, i in 2:n-1
        w[i, j] = (v[i+1, j] - v[i-1, j] - u[i, j+1] + u[i, j-1]) / (2.0 * dx)
    end
    return w
end

# ---------------------------------------------------------------------
# engine 2: kernel-coupled Lagrangian swirl
# ---------------------------------------------------------------------

"""
Kernel-coupled polar particle swarm (mirror of the Python
LagrangianSwirlEngine): poly-6 style kernel exchanges angular momentum,
the own target profile peaks exactly at u_max on r = rc, radial
entrainment relaxes parcels toward the core.

~RU~
Лагранжев рой частиц в полярных координатах с ядровой связью (зеркало
Python-LagrangianSwirlEngine): керн poly-6 обменивает момент импульса,
собственный целевой профиль достигает ровно u_max при r = rc, радиальная
энтренировка релаксирует частицы к ядру.
"""
Base.@kwdef mutable struct LagrangianSwirlEngine
    u_max::Float64 = 30.0
    rc0::Float64 = 35.0
    nu::Float64 = 1.0
    n_particles::Int = 700
    seconds::Int = 60
    seed::Int = 11
    h_core::Float64 = 1.2
end

_target_profile(e::LagrangianSwirlEngine, r::Real) =
    2.0 * e.u_max * (r / e.rc0) / (1.0 + (r / e.rc0)^2)

function engine_run(e::LagrangianSwirlEngine)
    t0 = time()
    rng = Xoshiro(e.seed)
    n = e.n_particles
    h = e.h_core * e.rc0
    r = [e.rc0 * sqrt(rand(rng) * 8.95 + 0.05) for _ in 1:n]
    phi = [rand(rng) * 2π for _ in 1:n]
    u_r = zeros(Float64, n)
    u_t = [_target_profile(e, ri) * (1.0 + 0.02 * randn(rng)) for ri in r]

    t_s = Float64[]; u_max_ms = Float64[]; r_core_m = Float64[]
    r_env_m = Float64[]; energy = Float64[]; l_proxy_v = Float64[]
    profile = Dict{String,Any}("r_m" => [], "u_theta_ms" => [])
    nb = 60
    r_edges = [3.0 * e.rc0 * b / nb for b in 0:nb]
    centers = [0.5 * (r_edges[b] + r_edges[b+1]) for b in 1:nb]
    sub_dt = 0.25
    for t in 0:e.seconds
        for _ in 1:4
            # bin-averaged angular momentum coupling (coarse kernel bands)
            bands = Dict{Int,Vector{Int}}()
            for i in 1:n
                b = clamp(Int(floor(r[i] / (h / 3.0))), 0, 8)
                push!(get!(bands, b, Int[]), i)
            end
            for i in 1:n
                b = clamp(Int(floor(r[i] / (h / 3.0))), 0, 8)
                mean_b = mean_of(get(bands, b, Int[]), u_t)
                kw = clamp(1.0 - (r[i] / h)^2, 0.0, 1.0)^3
                du_kernel = 2.5 * kw * (mean_b - u_t[i])
                relax = 1.8 * (_target_profile(e, r[i]) - u_t[i])
                drag = -0.15 * e.nu / max(e.rc0, EPS_R) *
                       (u_t[i] - _target_profile(e, r[i]))
                u_t[i] += sub_dt * (du_kernel + relax + drag)
                u_r_target = -0.22 * e.u_max * (r[i] / e.rc0) *
                             exp(-(r[i] / e.rc0)^2)
                u_r[i] = 0.94 * u_r[i] +
                         0.06 * (u_r_target - 0.35 * (r[i] - e.rc0))
                r[i] = max(r[i] + sub_dt * u_r[i], 0.05 * e.rc0)
                phi[i] += sub_dt * u_t[i] / max(r[i], EPS_R)
            end
        end
        sums = zeros(Float64, nb); counts = zeros(Int, nb)
        for i in 1:n
            b = clamp(searchsortedfirst(r_edges, r[i]) - 1, 1, nb)
            sums[b] += u_t[i]; counts[b] += 1
        end
        u_prof = [counts[b] > 0 ? sums[b] / counts[b] : 0.0 for b in 1:nb]
        i_peak = argmax(u_prof)
        r_core = centers[i_peak]; u_peak = u_prof[i_peak]
        r_env = r_core
        for b in nb:-1:1
            if u_prof[b] > 0.05 * max(u_peak, 1e-9)
                r_env = centers[b]; break
            end
        end
        push!(t_s, Float64(t)); push!(u_max_ms, round(u_peak; digits=4))
        push!(r_core_m, round(r_core; digits=4))
        push!(r_env_m, round(r_env; digits=4))
        push!(energy, round(sum(abs2, u_t) / n; digits=3))
        push!(l_proxy_v, round(sum(r .* u_t); digits=1))
        if t == e.seconds
            profile["r_m"] = [round(c; digits=3) for c in centers]
            profile["u_theta_ms"] = [round(x; digits=4) for x in u_prof]
        end
    end
    metrics = Dict{String,Any}("n_particles" => n,
                               "kernel_h_m" => round(h; digits=2),
                               "u_max_final" => round(u_max_ms[end]; digits=4),
                               "r_core_final" => round(r_core_m[end]; digits=4),
                               "u_max_drift_final" =>
                                   round(u_max_ms[end] / max(u_max_ms[1], 1e-9); digits=6),
                               "wall_s" => round(time() - t0; digits=4))
    return Dict{String,Any}(
        "engine" => "lagrangian",
        "title_ru" => "Лагранжев рой с ядровой связью",
        "title_en" => "Lagrangian kernel-coupled swirl",
        "method_ru" => "SPH-подобный керн poly-6 обменивает момент импульса; " *
                       "полуявный шаг в полярных координатах, без сетки",
        "method_en" => "SPH-style poly-6 kernel exchanges angular momentum; " *
                       "semi-implicit polar stepping, no grid",
        "params" => Dict{String,Any}("u_max_ms" => e.u_max,
                                     "rc0_m" => e.rc0, "nu_m2_s" => e.nu,
                                     "n_particles" => n,
                                     "seconds" => e.seconds,
                                     "seed" => e.seed),
        "series" => Dict{String,Any}("t_s" => t_s, "u_max_ms" => u_max_ms,
                                     "r_core_m" => r_core_m,
                                     "r_env_m" => r_env_m,
                                     "energy_proxy" => energy,
                                     "angular_momentum_proxy" => l_proxy_v),
        "profile" => profile, "metrics" => metrics)
end

mean_of(idx::Vector{Int}, v::Vector{Float64}) =
    isempty(idx) ? 0.0 : sum(i -> v[i], idx) / length(idx)

# ---------------------------------------------------------------------
# engine 3: vortex filament (ring) stack
# ---------------------------------------------------------------------

"""
A stack of circular vortex filaments (mirror of the Python
VortexFilamentEngine): exact on-axis Biot-Savart coupling
`w = Gamma R^2 / (2 (R^2 + dz^2)^{3/2})` whose vertical gradient pumps a
convergence pulsation through the exact axial-strain kinematics
`dR/dt = -(R/2) dw/dz` (end-mirrored stack), viscous growth
`dR/dt = 2 nu / R` and weak conical relaxation; classical RK4.

~RU~
Стопка круговых вихревых нитей (зеркало Python-VortexFilamentEngine):
точная осевая связь Био-Савара `w = Gamma R^2 / (2 (R^2 + dz^2)^{3/2})`,
чей вертикальный градиент качает сжатие через точную кинематику растяжения
тонкой вихревой трубки `dR/dt = -(R/2) dw/dz` (зеркальное продолжение
стопки), вязкий рост `dR/dt = 2 nu / R` и слабая коническая релаксация;
классический RK4.
"""
Base.@kwdef mutable struct VortexFilamentEngine
    gamma0::Float64 = 2π * 35.0 * 30.0
    rc0::Float64 = 35.0
    alpha_c::Float64 = 0.08
    nu::Float64 = 1.0
    z_top::Float64 = 1200.0
    n_rings::Int = 30
    seconds::Int = 60
    seed::Int = 13
end

function _rhs(e::VortexFilamentEngine, R::Vector{Float64},
              z::Vector{Float64})
    n = length(R)
    dR = similar(R)
    for i in eachindex(R)
        target = e.rc0 + e.alpha_c * z[i]
        dR[i] = 2.0 * e.nu / max(R[i], EPS_R) + 0.15 * (target - R[i])
    end
    # exact on-axis induction of the whole stack, evaluated on the
    # end-mirrored grid: the mirror kills the artificial end-gradient of
    # the discrete truncation, and the vertical gradient of the induction
    # pumps a convergence pulsation via the exact axial-strain kinematics
    # dR/dt = -(R/2) * dw/dz (the self term Gamma/(2R) is a regular part
    # of the on-axis field and stays in the sum)
    zm = vcat(-reverse(z), z[2:end], reverse(2.0 .* e.z_top .- z[1:end-1]))
    Rm = vcat(reverse(R), R[2:end], reverse(R[1:end-1]))
    w_axis = similar(zm)
    for i in eachindex(zm)
        s = 0.0
        for j in eachindex(zm)
            dz = zm[i] - zm[j]
            s += e.gamma0 * Rm[j]^2 / (2.0 * (Rm[j]^2 + dz * dz)^1.5)
        end
        w_axis[i] = s
    end
    dzm = zm[2] - zm[1]
    for i in 1:n
        k = n - 1 + i                      # index of ring i inside zm
        dw_dz = (w_axis[k+1] - w_axis[k-1]) / (2 * dzm)
        dR[i] += -0.5 * R[i] * dw_dz
    end
    return dR
end

function engine_run(e::VortexFilamentEngine)
    t0 = time()
    z = collect(range(0.0, e.z_top; length=e.n_rings))
    R = [e.rc0 + e.alpha_c * zi for zi in z]
    t_s = Float64[]; u_max_ms = Float64[]; r_core_m = Float64[]
    r_env_m = Float64[]; energy = Float64[]
    envelope = Dict{String,Any}("z_m" => [], "r_m" => [])
    dt = 0.5
    for t in 0:e.seconds
        u_max = e.gamma0 / (2π * max(R[1], EPS_R))
        push!(t_s, Float64(t))
        push!(u_max_ms, round(u_max; digits=4))
        push!(r_core_m, round(R[1]; digits=4))
        push!(r_env_m, round(_interp(0.5 * e.z_top, z, R); digits=4))
        push!(energy, round(e.gamma0 * u_max / 4π; digits=1))
        if t == e.seconds
            envelope["z_m"] = [round(zi; digits=1) for zi in z]
            envelope["r_m"] = [round(ri; digits=3) for ri in R]
        end
        for _ in 1:2
            k1 = _rhs(e, R, z)
            k2 = _rhs(e, R .+ 0.5 .* dt .* k1, z)
            k3 = _rhs(e, R .+ 0.5 .* dt .* k2, z)
            k4 = _rhs(e, R .+ dt .* k3, z)
            R = max.(R .+ dt .* (k1 .+ 2k2 .+ 2k3 .+ k4) ./ 6.0,
                     0.2 .* e.rc0)
        end
    end
    metrics = Dict{String,Any}("n_rings" => e.n_rings,
                               "gamma0_m2_s" => round(e.gamma0; digits=2),
                               "u_max_final" => round(u_max_ms[end]; digits=4),
                               "r_core_final" => round(r_core_m[end]; digits=4),
                               "envelope_top_final" => round(R[end]; digits=3),
                               "wall_s" => round(time() - t0; digits=4))
    return Dict{String,Any}(
        "engine" => "filaments",
        "title_ru" => "Вихревые нити-кольца (стопка Био-Савара)",
        "title_en" => "Vortex filament rings (Biot-Savart stack)",
        "method_ru" => "точная осевая связь Био-Савара + вязкий рост ядра " *
                       "dR/dt = 2 nu/R, RK4",
        "method_en" => "exact on-axis Biot-Savart coupling + viscous core " *
                       "growth dR/dt = 2 nu/R, RK4",
        "params" => Dict{String,Any}("gamma0_m2_s" => e.gamma0,
                                     "rc0_m" => e.rc0,
                                     "alpha_c" => e.alpha_c,
                                     "nu_m2_s" => e.nu,
                                     "z_top_m" => e.z_top,
                                     "n_rings" => e.n_rings,
                                     "seconds" => e.seconds,
                                     "seed" => e.seed),
        "series" => Dict{String,Any}("t_s" => t_s, "u_max_ms" => u_max_ms,
                                     "r_core_m" => r_core_m,
                                     "r_env_m" => r_env_m,
                                     "energy_proxy" => energy),
        "profile" => envelope, "metrics" => metrics)
end

function _interp(x::Float64, xs::Vector{Float64}, ys::Vector{Float64})
    (x <= xs[1]) && return ys[1]
    (x >= xs[end]) && return ys[end]
    for i in 1:length(xs)-1
        if xs[i] <= x <= xs[i+1]
            f = (x - xs[i]) / (xs[i+1] - xs[i])
            return ys[i] + f * (ys[i+1] - ys[i])
        end
    end
    return ys[end]
end

# ---------------------------------------------------------------------
# engine 4: two-cell buoyant parcel ODE
# ---------------------------------------------------------------------

"""
Two-cell thermodynamic ODE core (mirror of the Python BuoyantParcelEngine):
Brunt-Vaisala buoyancy of a moist parcel, latent-heat condensation,
cyclostrophic swirl spin-up, viscous core growth; classical RK4, dt=0.25 s.

~RU~
Термодинамическое ODE-ядро двух ячеек (зеркало Python-BuoyantParcelEngine):
плавучесть Брента-Вяйсяля влажной частицы, конденсация со скрытым теплом,
циклострофическая раскрутка, вязкий рост ядра; классический RK4, dt=0.25 с.
"""
Base.@kwdef mutable struct BuoyantParcelEngine
    g::Float64 = 9.81
    t0_k::Float64 = 300.0
    h_trunk::Float64 = 1200.0
    n2::Float64 = 1.2e-4
    drag::Float64 = 8e-3
    lambda_rad::Float64 = 3e-4
    lv_cp::Float64 = 2500.0
    k_cond::Float64 = 0.25
    mu_gamma::Float64 = 0.02
    c_gamma::Float64 = 6e-3
    nu::Float64 = 1.0
    rc0::Float64 = 35.0
    rho_s::Float64 = 1.1104
    delta_lcl_pa::Float64 = 850.0
    t_anomaly0::Float64 = 4.5
    q_l0::Float64 = 0.004
    seconds::Int = 60
    seed::Int = 17
end

function _rhs(e::BuoyantParcelEngine, y::Vector{Float64})
    w, t_anom, q_l, gamma, rc = y
    u_max = gamma / (2π * max(rc, EPS_R))
    dq = -e.k_cond * q_l * (u_max / 30.0)
    dw = e.g * t_anom / e.t0_k - e.drag * w - 1.2e-4 * u_max * w
    dt_a = -e.n2 * e.t0_k * w / e.g - e.lambda_rad * t_anom +
           e.lv_cp * (-dq)
    dgamma = -e.mu_gamma * gamma + e.c_gamma * e.h_trunk * w
    drc = 2.0 * e.nu / max(rc, EPS_R)
    return [dw, dt_a, dq, dgamma, drc]
end

function engine_run(e::BuoyantParcelEngine)
    t0 = time()
    y = [0.0, e.t_anomaly0, e.q_l0, 0.0, e.rc0]
    t_s = Float64[]; u_max_ms = Float64[]; r_core_m = Float64[]
    r_env_m = Float64[]; updraft = Float64[]; dp_min = Float64[]
    dt = 0.25
    for t in 0:e.seconds
        w, t_anom, q_l, gamma, rc = y
        u_max = gamma / (2π * max(rc, EPS_R))
        p_axis = 0.5 * ℯ * e.rho_s * u_max * u_max
        ratio = e.delta_lcl_pa / max(p_axis, 1e-12)
        r_fun = ratio < 1.0 ? rc * sqrt(max(0.0, 1.0 - ratio)) : 0.0
        push!(t_s, Float64(t))
        push!(u_max_ms, round(u_max; digits=4))
        push!(r_core_m, round(rc; digits=4))
        push!(r_env_m, round(r_fun; digits=4))
        push!(updraft, round(w; digits=4))
        push!(dp_min, round(-p_axis; digits=2))
        for _ in 1:4
            k1 = _rhs(e, y)
            k2 = _rhs(e, y .+ 0.5 .* dt .* k1)
            k3 = _rhs(e, y .+ 0.5 .* dt .* k2)
            k4 = _rhs(e, y .+ dt .* k3)
            y = y .+ dt .* (k1 .+ 2k2 .+ 2k3 .+ k4) ./ 6.0
        end
    end
    metrics = Dict{String,Any}("dt_s" => dt,
                               "u_max_peak" => round(maximum(u_max_ms); digits=4),
                               "w_peak_ms" => round(maximum(updraft); digits=4),
                               "r_funnel_final" => round(r_env_m[end]; digits=4),
                               "wall_s" => round(time() - t0; digits=4))
    return Dict{String,Any}(
        "engine" => "buoyancy",
        "title_ru" => "Двухъячейковый плавучий парад (RK4 ODE)",
        "title_en" => "Two-cell buoyant parcel (RK4 ODE)",
        "method_ru" => "частица Брента-Вяйсяля + скрытое тепло + " *
                       "циклострофическая раскрутка, RK4 dt=0.25 с",
        "method_en" => "Brunt-Vaisala parcel + latent heat + cyclostrophic " *
                       "swirl spin-up, RK4 dt=0.25 s",
        "params" => Dict{String,Any}("g" => e.g, "t0_k" => e.t0_k,
                                     "h_m" => e.h_trunk, "n2" => e.n2,
                                     "nu_m2_s" => e.nu, "rc0_m" => e.rc0,
                                     "seconds" => e.seconds,
                                     "seed" => e.seed),
        "series" => Dict{String,Any}("t_s" => t_s, "u_max_ms" => u_max_ms,
                                     "r_core_m" => r_core_m,
                                     "r_env_m" => r_env_m,
                                     "updraft_ms" => updraft,
                                     "delta_p_min_pa" => dp_min),
        "profile" => Dict{String,Any}(), "metrics" => metrics)
end

# ---------------------------------------------------------------------
# registry + comparison runner
# ---------------------------------------------------------------------

"Stable engine order (menus, report, CSV). ~RU~ Стабильный порядок движков
(меню, отчёт, CSV)."
ENGINE_ORDER() = ["spectral", "lagrangian", "filaments", "buoyancy"]

function _engine_payload(name::String; seconds::Int, u_max::Float64,
                         rc0::Float64, nu::Float64, seed::Int,
                         quality::String)
    if name == "spectral"
        return engine_run(SpectralDiffusionEngine(u_max=u_max, rc0=rc0, nu=nu,
                                           seconds=seconds, seed=seed,
                                           n_grid=quality == "high" ? 128 : 96))
    elseif name == "lagrangian"
        return engine_run(LagrangianSwirlEngine(u_max=u_max, rc0=rc0, nu=nu,
                                         seconds=seconds, seed=seed,
                                         n_particles=quality == "high" ? 900 : 700))
    elseif name == "filaments"
        return engine_run(VortexFilamentEngine(gamma0=2π * rc0 * u_max, rc0=rc0,
                                        nu=nu, seconds=seconds, seed=seed))
    elseif name == "buoyancy"
        return engine_run(BuoyantParcelEngine(nu=nu, rc0=rc0, seconds=seconds,
                                       seed=seed))
    end
    error("неизвестный движок / unknown engine: $name")
end

"""
Run every engine on the same environment anchor and return the
comparison (mirror of the Python run_engine_comparison).

~RU~
Запустить все движки на одном якоре среды и вернуть сравнение (зеркало
Python run_engine_comparison).
"""
function run_engine_comparison(; seconds::Int=60, seed::Int=42,
                               u_max::Float64=30.0, rc0::Float64=35.0,
                               nu::Float64=1.0,
                               engines::Vector{String}=ENGINE_ORDER(),
                               quality::String="fast")
    seconds = clamp(seconds, 1, 600)
    payloads = [_engine_payload(n; seconds, u_max, rc0, nu, seed, quality)
                for n in engines]
    umax_final = [p["series"]["u_max_ms"][end] for p in payloads]
    rcore_final = [p["series"]["r_core_m"][end] for p in payloads]
    law = sqrt(rc0^2 + 4.0 * nu * seconds)
    spec_idx = findfirst(p -> p["engine"] == "spectral", payloads)
    consensus = Dict{String,Any}(
        "u_max_final_ms" => [round(Float64(x); digits=4) for x in umax_final],
        "u_max_spread" => round(maximum(umax_final) - minimum(umax_final); digits=4),
        "r_core_final_m" => [round(Float64(x); digits=4) for x in rcore_final],
        "core_law_rc_m" => round(law; digits=4),
        "spectral_core_law_ratio" => spec_idx === nothing ? nothing :
            round(rcore_final[spec_idx] / law; digits=6),
        "seconds" => seconds, "seed" => seed)
    return Dict{String,Any}(
        "meta" => Dict{String,Any}("u_max_ms" => u_max, "rc0_m" => rc0,
                                   "nu_m2_s" => nu, "seconds" => seconds,
                                   "seed" => seed, "engines" => engines),
        "engines" => payloads, "consensus" => consensus)
end

"Compact bilingual console table of a comparison. ~RU~ Компактная
двуязычная консольная таблица сравнения."
function comparison_console_table(result::Dict{String,Any})
    cons = result["consensus"]
    rows = [
        "  движок        u_max(финал)   r_core(финал)   метод",
        "  engine        u_max(final)   r_core(final)   method"]
    for (p, um, rc) in zip(result["engines"], cons["u_max_final_ms"],
                           cons["r_core_final_m"])
        push!(rows, @sprintf("  %-12s  %12.3f  %13.3f   %s",
                             p["engine"], um, rc,
                             first(p["method_en"], 44)))
    end
    push!(rows, @sprintf("  core law R_c^2=R_c0^2+4nu t -> %.3f m; spectral ratio = %s",
                         cons["core_law_rc_m"],
                         string(cons["spectral_core_law_ratio"])))
    return rows
end

"Persist a comparison result as JSON. ~RU~ Сохранить результат сравнения
в JSON."
function save_engines_json(result::Dict{String,Any}, path::AbstractString)
    mkpath(dirname(abspath(path)))
    write(path, jsonwrite(result))
    return path
end

end # module engines
