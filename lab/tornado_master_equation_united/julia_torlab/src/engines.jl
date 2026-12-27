
# =========================================================================
# SECTION 3. The four standalone physics engines.
#
# This section does NOT reuse the core: every engine below carries its own
# formulation and its own numerics, so the balanced-branch solutions of the
# master equation can be cross-examined by independent physics:
#   1. SpectralDiffusionEngine  -- pseudo-spectral NS vortex: vorticity
#      diffused by the EXACT spectral operator exp(-nu k^2 dt), velocity
#      recovered through an FFT Poisson solve (+omega_hat/K^2).
#   2. LagrangianSwirlEngine    -- kernel-coupled particle swarm in polar
#      coordinates (SPH poly-6 kernel), radial entrainment by relaxation.
#   3. VortexFilamentEngine     -- a stack of circular vortex rings coupled
#      by the exact on-axis Biot-Savart induction + viscous core growth, RK4.
#   4. BuoyantParcelEngine      -- two-cell thermodynamic ODE core:
#      Brunt-Vaisala buoyancy, latent heat, cyclostrophic swirl spin-up.
#
# ~RU~
# Четыре самостоятельных физических движка (без заимствований из ядра):
# псевдоспектральный вихрь НС, лагранжев рой частиц, стопка вихревых
# колец с индукцией Био-Савара и термодинамическое ODE-ядро плавучей
# частицы. Каждый детерминирован и возвращает одну плоскую схему серий.
# =========================================================================

const _EPS_R = 1e-9

# ---------------------------------------------------------------------------
# shared helpers (own implementations, deliberately minimal)
# ---------------------------------------------------------------------------

"Azimuthally average the tangential speed of a Cartesian field.
~RU~ Азимутальное среднее тангенциальной скорости декартова поля."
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
        b = digitize_bin(r, r_edges, nb)
        ut = r > _EPS_R ? (x * v[i, j] - y * u[i, j]) / max(r, _EPS_R) : 0.0
        sums[b] += ut
        counts[b] += 1
    end
    avg = [counts[b] > 0 ? sums[b] / counts[b] : NaN for b in 1:nb]
    return centers, avg
end

"Root x* of e^x = 1 + 2x by 200 bisection steps (own copy).
~RU~ Корень x* уравнения e^x = 1 + 2x за 200 шагов бисекции (своя копия)."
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

# ---------------------------------------------------------------------------
# engine 1: pseudo-spectral Navier-Stokes vortex
# ---------------------------------------------------------------------------

"""
    SpectralDiffusionEngine

Pseudo-spectral NS vortex with the exact spectral diffusion operator.
The tangential field of a Lamb-Oseen-type vortex (peak speed ``u_max``
at the Burgers-Rott peak radius) is embedded into a periodic 2D box,
transformed to vorticity and evolved by
``omega_hat(k) -> omega_hat(k) * exp(-nu k^2 dt)`` each step -- the exact
solution of the diffusion equation in Fourier space, no CFL restriction,
no splitting error. The velocity is recovered from the vorticity through
the FFT Poisson solve ``psi_hat = +omega_hat / k^2`` (curl convention
``omega = dv/dx - du/dy``). The engine independently reproduces the
viscous core-diffusion law ``R_c^2(t) = R_c0^2 + 4 nu t`` and the
peak-wind decay ``u_max(t) = u_max(0) sqrt(R_c0^2 / R_c^2(t))``.

~RU~
Псевдоспектральный вихрь НС с точным спектральным оператором диффузии.
Поле переводится в завихренность и диффундирует точным оператором
``exp(-nu k^2 dt)``; скорость восстанавливается FFT-решением Пуассона
``psi_hat = +omega_hat / k^2``. Движок независимо воспроизводит закон
роста ядра ``R_c^2(t) = R_c0^2 + 4 nu t`` и спад пикового ветра.
"""
Base.@kwdef mutable struct SpectralDiffusionEngine
    u_max::Float64 = 30.0
    rc0::Float64 = 35.0
    nu::Float64 = 1.0
    n_grid::Int = 96
    seconds::Int = 60
    seed::Int = 7
end

function _spectral_initial_field(e::SpectralDiffusionEngine, n::Int)
    x_star = _burgers_peak_x()
    r_peak = sqrt(x_star) * e.rc0
    gamma = 2.0 * pi * r_peak * e.u_max / (1.0 - exp(-x_star))
    side = 8.0 * e.rc0
    xs = [(i - 1) * side / n - side / 2.0 for i in 1:n]
    u = zeros(Float64, n, n)
    v = zeros(Float64, n, n)
    for j in 1:n, i in 1:n
        X, Y = xs[i], xs[j]
        R = sqrt(X * X + Y * Y)
        rr = max(R, 1e-9)
        ut = gamma / (2.0 * pi * rr) * (1.0 - exp(-(rr * rr) / (e.rc0^2)))
        u[i, j] = -Y / max(R, 1e-9) * ut
        v[i, j] = X / max(R, 1e-9) * ut
    end
    return u, v, side
end

# numpy.gradient(curl): omega = dv/dx - du/dy, edge_order=1
function _curl_np(u::Matrix{Float64}, v::Matrix{Float64}, dx::Float64)
    n = size(u, 1)
    dvdx = npgradient_axis(v, dx, 1)  # x varies along the first index
    dudy = npgradient_axis(u, dx, 2)  # y varies along the second index
    return dvdx .- dudy
end

function engine_run(e::SpectralDiffusionEngine)
    t0 = time()
    n = e.n_grid
    u, v, side = _spectral_initial_field(e, n)
    dx = side / n
    kk = fftfreq(n, dx) .* 2.0 * pi
    KX = [kk[i] for i in 1:n, _ in 1:n]
    KY = [kk[j] for _ in 1:n, j in 1:n]
    K2 = KX .* KX .+ KY .* KY
    K2[1, 1] = 1.0  # avoid /0; the k=0 mode carries no vorticity here
    cx = cy = n / 2.0  # the vortex sits at the box center
    r_edges = collect(linspace(0.0, 4.0 * e.rc0, 81))
    nb = length(r_edges) - 1

    t_s = Float64[]; u_max_ms = Float64[]; r_core_m = Float64[]
    r_env_m = Float64[]; energy = Float64[]; zeta_ax = Float64[]
    profile = Dict{String,Any}("r_m" => Float64[], "u_theta_ms" => Float64[])
    w_hat = Matrix{ComplexF64}(undef, n, n)
    zeta0_sq = 0.0
    for t in 0:e.seconds
        local u_cur::Matrix{Float64}, v_cur::Matrix{Float64}, omega_cur::Matrix{Float64}
        if t == 0
            u_cur, v_cur = u, v
            omega_cur = _curl_np(u_cur, v_cur, dx)
        else
            # exact spectral diffusion over 1 second, then FFT Poisson
            if t == 1
                omega = _curl_np(u, v, dx)
                copyto!(w_hat, fft2(omega))
                zeta0_sq = sum(omega .* omega)
            end
            w_hat .*= exp.(-e.nu .* K2 .* 1.0)
            psi_hat = w_hat ./ K2
            u_cur = real.(ifft2(1im .* KY .* psi_hat))
            v_cur = real.(ifft2(-1im .* KX .* psi_hat))
            omega_cur = real.(ifft2(w_hat))
        end
        centers, u_theta = _azimuthal_average(u_cur, v_cur, cx, cy, r_edges, dx)
        # azimuthal mean of the SCALAR vorticity: its e-folding radius is
        # the true diffusing core (Gaussian width rc0^2 + 4 nu t)
        o_sums = zeros(Float64, nb)
        o_counts = zeros(Int, nb)
        for j in 1:n, i in 1:n
            x = (i - 1 - cx) * dx
            y = (j - 1 - cy) * dx
            r = sqrt(x * x + y * y)
            b = digitize_bin(r, r_edges, nb)
            o_sums[b] += omega_cur[i, j]
            o_counts[b] += 1
        end
        omega_prof = [o_counts[b] > 0 ? o_sums[b] / o_counts[b] : NaN
                      for b in 1:nb]
        finite = [b for b in 1:nb if isfinite(u_theta[b])]
        local r_core::Float64, u_peak::Float64, r_env::Float64
        local zeta_axis::Float64, e_proxy::Float64
        local c_f::Vector{Float64}, u_f::Vector{Float64}
        if !isempty(finite)
            c_f = [centers[b] for b in finite]
            u_f = [u_theta[b] for b in finite]
            i_peak = finite[argmax(abs.(u_f))]
            u_peak = abs(u_theta[i_peak])
            env_b = [b for b in finite if abs(u_theta[b]) > exp(-1.0) * u_peak]
            r_env = isempty(env_b) ? centers[i_peak] :
                    maximum([centers[b] for b in env_b])
            # core radius from the vorticity e-folding point
            of = [omega_prof[b] for b in finite]
            axis_val = isempty(of) ? 0.0 : of[1]
            below = [b for b in finite
                     if isfinite(omega_prof[b]) &&
                     omega_prof[b] < axis_val * exp(-1.0)]
            r_core = isempty(below) ? c_f[end] : centers[below[1]]
            zeta_axis = axis_val
            dc = c_f[2] - c_f[1]
            e_proxy = pi * sum([isfinite(u_f[k]) ? u_f[k]^2 * c_f[k] : 0.0
                                for k in 1:length(c_f)]) * dc
        else
            r_core = u_peak = r_env = zeta_axis = e_proxy = 0.0
            c_f = Float64[0.0]; u_f = Float64[0.0]
        end
        push!(t_s, Float64(t))
        push!(u_max_ms, round(u_peak; digits=4))
        push!(r_core_m, round(r_core; digits=4))
        push!(r_env_m, round(r_env; digits=4))
        push!(energy, round(e_proxy; digits=1))
        push!(zeta_ax, round(zeta_axis; digits=5))
        if t == e.seconds
            profile["r_m"] = [round(Float64(x); digits=3) for x in c_f]
            profile["u_theta_ms"] = [round(Float64(x); digits=4) for x in u_f]
        end
    end
    law = sqrt(e.rc0^2 + 4.0 * e.nu * e.seconds)
    metrics = Dict{String,Any}(
        "grid_n" => n, "box_side_m" => round(side; digits=2),
        "peak_x_star" => round(_burgers_peak_x(); digits=12),
        "u_max_decay_final" => round(u_max_ms[end] / u_max_ms[1]; digits=6),
        "core_law_ratio_final" => round(r_core_m[end] / law; digits=6),
        "enstrophy_final_over_initial" =>
            (zeta0_sq != 0.0 ?
             round(sum(abs2, w_hat) / n^2 / zeta0_sq; digits=6) : nothing),
        "wall_s" => round(time() - t0; digits=4))
    return Dict{String,Any}(
        "engine" => "spectral",
        "title_ru" => "Псевдоспектральный вихрь НС",
        "title_en" => "Pseudo-spectral NS vortex",
        "method_ru" => "завихренность диффундирует точным спектральным " *
                       "оператором exp(-nu k^2 dt); скорость -- из FFT-решения Пуассона",
        "method_en" => "vorticity diffused by the exact spectral operator " *
                       "exp(-nu k^2 dt); velocity from the FFT Poisson solve",
        "params" => Dict{String,Any}("u_max_ms" => e.u_max, "rc0_m" => e.rc0,
                                     "nu_m2_s" => e.nu, "grid" => n,
                                     "seconds" => e.seconds, "seed" => e.seed),
        "series" => Dict{String,Any}("t_s" => t_s, "u_max_ms" => u_max_ms,
                                     "r_core_m" => r_core_m, "r_env_m" => r_env_m,
                                     "energy_proxy" => energy,
                                     "zeta_axis_1_s" => zeta_ax),
        "profile" => profile, "metrics" => metrics)
end

# ---------------------------------------------------------------------------
# engine 2: kernel-coupled Lagrangian swirl
# ---------------------------------------------------------------------------

"""
    LagrangianSwirlEngine

Kernel-coupled particle swarm in polar coordinates (no grid at all).
``N`` parcels carry (r, phi, u_r, u_theta). Angular momentum is exchanged
between neighbours through a poly-6 style SPH kernel K(s) = (1 - s^2)^3
(support h), the tangential target profile
u_target(r) = 2 u_max (r/rc) / (1 + (r/rc)^2) peaks exactly at u_max on
r = rc, and radial entrainment relaxes parcels toward the core. Stepping
is semi-implicit (velocity first, positions after) with 4 sub-steps per
model second.

~RU~
Лагранжев рой частиц в полярных координатах (без какой-либо сетки).
Момент импульса обменивается между соседями через SPH-подобный керн
poly-6, целевой профиль достигает ровно u_max на r = rc, а радиальная
энтренировка релаксирует частицы к ядру. Шаг -- полуявный, 4 подшага в
модельную секунду.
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

_lagr_target(e::LagrangianSwirlEngine, r::Real) =
    2.0 * e.u_max * (r / e.rc0) / (1.0 + (r / e.rc0)^2)

function engine_run(e::LagrangianSwirlEngine)
    t0 = time()
    rng = Xoshiro(e.seed)
    n = e.n_particles
    h = e.h_core * e.rc0
    r = [e.rc0 * sqrt(rand(rng) * (9.0 - 0.05) + 0.05) for _ in 1:n]
    phi = [rand(rng) * 2.0 * pi for _ in 1:n]
    u_r = zeros(Float64, n)
    u_t = [_lagr_target(e, ri) * (1.0 + 0.02 * randn(rng)) for ri in r]

    t_s = Float64[]; u_max_ms = Float64[]; r_core_m = Float64[]
    r_env_m = Float64[]; energy = Float64[]; l_proxy_v = Float64[]
    profile = Dict{String,Any}("r_m" => Float64[], "u_theta_ms" => Float64[])
    nb = 60
    r_edges = collect(linspace(0.0, 3.0 * e.rc0, nb + 1))
    centers = [0.5 * (r_edges[b] + r_edges[b+1]) for b in 1:nb]
    sub_dt = 0.25
    for t in 0:e.seconds
        for _sub in 1:4  # 4 sub-steps of 0.25 s per model second
            # pairwise kernel coupling of angular momentum (sparse bins)
            bands = Dict{Int,Vector{Int}}()
            b_of = zeros(Int, n)
            for i in 1:n
                b = clamp(Int(floor(r[i] / (h / 3.0))), 0, 8)
                b_of[i] = b
                push!(get!(bands, b, Int[]), i)
            end
            for i in 1:n
                ids = get(bands, b_of[i], Int[])
                mean_b = isempty(ids) ? 0.0 : sum(k -> u_t[k], ids) / length(ids)
                kw = clamp(1.0 - (r[i] / h)^2, 0.0, 1.0)^3
                du_kernel = 2.5 * kw * (mean_b - u_t[i])
                relax = 1.8 * (_lagr_target(e, r[i]) - u_t[i])
                drag = -0.15 * e.nu / max(e.rc0, _EPS_R) *
                       (u_t[i] - _lagr_target(e, r[i]))
                u_t[i] += sub_dt * (du_kernel + relax + drag)
                # radial entrainment: convergence toward the core, damped
                u_r_target = -0.22 * e.u_max * (r[i] / e.rc0) *
                             exp(-(r[i] / e.rc0)^2) / max(e.rc0, _EPS_R) * e.rc0
                u_r[i] = 0.94 * u_r[i] +
                         0.06 * (u_r_target - 0.35 * (r[i] - e.rc0))
                r[i] = max(r[i] + sub_dt * u_r[i], 0.05 * e.rc0)
                phi[i] += sub_dt * u_t[i] / max(r[i], _EPS_R)
            end
        end
        # diagnostics: binned tangential speed of the cloud
        sums = zeros(Float64, nb)
        counts = zeros(Int, nb)
        for i in 1:n
            b = digitize_bin(r[i], r_edges, nb)
            sums[b] += u_t[i]
            counts[b] += 1
        end
        u_prof = [counts[b] > 0 ? sums[b] / counts[b] : 0.0 for b in 1:nb]
        i_peak = argmax(u_prof)
        r_core = centers[i_peak]
        u_peak = u_prof[i_peak]
        env_b = [b for b in 1:nb if u_prof[b] > 0.05 * max(u_peak, 1e-9)]
        r_env = isempty(env_b) ? r_core : maximum([centers[b] for b in env_b])
        l_proxy = sum(r .* u_t)
        e_proxy = sum(u_t .^ 2) / n
        push!(t_s, Float64(t))
        push!(u_max_ms, round(u_peak; digits=4))
        push!(r_core_m, round(r_core; digits=4))
        push!(r_env_m, round(r_env; digits=4))
        push!(energy, round(e_proxy; digits=3))
        push!(l_proxy_v, round(l_proxy; digits=1))
        if t == e.seconds
            profile["r_m"] = [round(Float64(x); digits=3) for x in centers]
            profile["u_theta_ms"] = [round(Float64(x); digits=4) for x in u_prof]
        end
    end
    metrics = Dict{String,Any}("n_particles" => n,
                               "kernel_h_m" => round(h; digits=2),
                               "u_max_final" => round(u_max_ms[end]; digits=4),
                               "r_core_final" => round(r_core_m[end]; digits=4),
                               "u_max_drift_final" => round(u_max_ms[end] / max(u_max_ms[1], 1e-9); digits=6),
                               "wall_s" => round(time() - t0; digits=4))
    return Dict{String,Any}(
        "engine" => "lagrangian",
        "title_ru" => "Лагранжев рой с ядровой связью",
        "title_en" => "Lagrangian kernel-coupled swirl",
        "method_ru" => "SPH-подобный керн poly-6 обменивает момент импульса; " *
                       "полуявный шаг в полярных координатах, без сетки",
        "method_en" => "SPH-style poly-6 kernel exchanges angular momentum; " *
                       "semi-implicit polar stepping, no grid",
        "params" => Dict{String,Any}("u_max_ms" => e.u_max, "rc0_m" => e.rc0,
                                     "nu_m2_s" => e.nu, "n_particles" => n,
                                     "seconds" => e.seconds, "seed" => e.seed),
        "series" => Dict{String,Any}("t_s" => t_s, "u_max_ms" => u_max_ms,
                                     "r_core_m" => r_core_m, "r_env_m" => r_env_m,
                                     "energy_proxy" => energy,
                                     "angular_momentum_proxy" => l_proxy_v),
        "profile" => profile, "metrics" => metrics)
end

# ---------------------------------------------------------------------------
# engine 3: vortex filament (ring) stack
# ---------------------------------------------------------------------------

"""
    VortexFilamentEngine

A stack of circular vortex filaments coupled by Biot-Savart induction.
``K`` rings at heights ``z_k`` carry radii ``R_k`` and a common
circulation ``Gamma0`` (conserved along the trunk). Two independent
mechanisms drive the radii: the exact on-axis induction of the whole
stack ``w(dz) = Gamma0 R^2 / (2 (R^2 + dz^2)^{3/2})`` whose vertical
gradient pumps a convergence pulsation through the exact axial-strain
kinematics ``dR/dt = -(R/2) dw/dz`` (the gradient is taken on the
end-mirrored stack), and the viscous core growth ``dR/dt = 2 nu / R``.
A weak relaxation toward the conical target keeps the stack stable.
Integration is classical RK4.

~RU~
Стопка круговых вихревых нитей (колец), связанных индукцией Био-Савара.
Радиусы ведут два независимых механизма: точная осевая индукция всей
стопки, чей вертикальный градиент качает сжатие через точную кинематику
растяжения тонкой вихревой трубки ``dR/dt = -(R/2) dw/dz`` (градиент
берётся на зеркально продолженной стопке), и вязкий рост ядра
``dR/dt = 2 nu / R``. Слабая релаксация к конической цели держит стопку
устойчивой. Интегратор -- классический RK4.
"""
Base.@kwdef mutable struct VortexFilamentEngine
    gamma0::Float64 = 2.0 * pi * 35.0 * 30.0
    rc0::Float64 = 35.0
    alpha_c::Float64 = 0.08
    nu::Float64 = 1.0
    z_top::Float64 = 1200.0
    n_rings::Int = 30
    seconds::Int = 60
    seed::Int = 13
end

function _filament_rhs(e::VortexFilamentEngine, R::Vector{Float64},
                       z::Vector{Float64})
    target = e.rc0 .+ e.alpha_c .* z
    dR_dt = 2.0 * e.nu ./ max.(R, _EPS_R) .+ 0.15 .* (target .- R)
    zm = vcat(-z[end:-1:1], z[2:end], (2.0 * e.z_top .- z[1:end-1])[end:-1:1])
    Rm = vcat(R[end:-1:1], R[2:end], R[1:end-1][end:-1:1])
    w_axis = zeros(Float64, length(zm))
    for i in 1:length(zm)
        acc = 0.0
        for j in 1:length(zm)
            dz = zm[i] - zm[j]
            acc += e.gamma0 * Rm[j] * Rm[j] / (2.0 * (Rm[j]^2 + dz * dz)^1.5)
        end
        w_axis[i] = acc
    end
    gw = npgradient(w_axis, zm[2] - zm[1])
    interior = gw[length(R):2 * length(R) - 1]
    dR_dt .+= -0.5 .* R .* interior
    return dR_dt
end

function engine_run(e::VortexFilamentEngine)
    t0 = time()
    z = collect(linspace(0.0, e.z_top, e.n_rings))
    R = e.rc0 .+ e.alpha_c .* z
    t_s = Float64[]; u_max_ms = Float64[]; r_core_m = Float64[]
    r_env_m = Float64[]; energy = Float64[]
    envelope = Dict{String,Any}("z_m" => Float64[], "r_m" => Float64[])
    dt = 0.5
    for t in 0:e.seconds
        u_max = e.gamma0 / (2.0 * pi * max(R[1], _EPS_R))
        push!(t_s, Float64(t))
        push!(u_max_ms, round(Float64(u_max); digits=4))
        push!(r_core_m, round(Float64(R[1]); digits=4))
        push!(r_env_m, round(Float64(_interp_linear(z, R, 0.5 * e.z_top)); digits=4))
        push!(energy, round(Float64(e.gamma0 * u_max / 4.0 / pi); digits=1))
        if t == e.seconds
            envelope["z_m"] = [round(Float64(x); digits=1) for x in z]
            envelope["r_m"] = [round(Float64(x); digits=3) for x in R]
        end
        for _sub in 1:2  # 2 RK4 steps of 0.5 s per model second
            k1 = _filament_rhs(e, R, z)
            k2 = _filament_rhs(e, R .+ 0.5 * dt .* k1, z)
            k3 = _filament_rhs(e, R .+ 0.5 * dt .* k2, z)
            k4 = _filament_rhs(e, R .+ dt .* k3, z)
            R = max.(R .+ dt .* (k1 .+ 2 .* k2 .+ 2 .* k3 .+ k4) ./ 6.0,
                     0.2 * e.rc0)
        end
    end
    metrics = Dict{String,Any}("n_rings" => e.n_rings,
                               "gamma0_m2_s" => round(e.gamma0; digits=2),
                               "u_max_final" => round(u_max_ms[end]; digits=4),
                               "r_core_final" => round(r_core_m[end]; digits=4),
                               "envelope_top_final" => round(Float64(R[end]); digits=3),
                               "wall_s" => round(time() - t0; digits=4))
    return Dict{String,Any}(
        "engine" => "filaments",
        "title_ru" => "Вихревые нити-кольца (стопка Био-Савара)",
        "title_en" => "Vortex filament rings (Biot-Savart stack)",
        "method_ru" => "точная осевая связь Био-Савара + вязкий рост ядра " *
                       "dR/dt = 2 nu/R, RK4",
        "method_en" => "exact on-axis Biot-Savart coupling + viscous core growth " *
                       "dR/dt = 2 nu/R, RK4",
        "params" => Dict{String,Any}("gamma0_m2_s" => e.gamma0, "rc0_m" => e.rc0,
                                     "alpha_c" => e.alpha_c, "nu_m2_s" => e.nu,
                                     "z_top_m" => e.z_top, "n_rings" => e.n_rings,
                                     "seconds" => e.seconds, "seed" => e.seed),
        "series" => Dict{String,Any}("t_s" => t_s, "u_max_ms" => u_max_ms,
                                     "r_core_m" => r_core_m, "r_env_m" => r_env_m,
                                     "energy_proxy" => energy),
        "profile" => envelope, "metrics" => metrics)
end

"Linear interpolation on an increasing abscissa grid (np.interp).
~RU~ Линейная интерполяция на возрастающей сетке (np.interp)."
function _interp_linear(xs::Vector{Float64}, ys::Vector{Float64}, x::Float64)
    n = length(xs)
    x <= xs[1] && return ys[1]
    x >= xs[n] && return ys[n]
    j = searchsortedfirst(xs, x) - 1
    j = clamp(j, 1, n - 1)
    u = (x - xs[j]) / (xs[j+1] - xs[j])
    return ys[j] * (1.0 - u) + ys[j+1] * u
end

# ---------------------------------------------------------------------------
# engine 4: two-cell buoyant parcel ODE
# ---------------------------------------------------------------------------

"""
    BuoyantParcelEngine

Two-cell thermodynamic ODE core with a Brunt-Vaisala swirl oscillator.
State ``[w, T', q_l, Gamma, R_c]`` -- updraft, temperature anomaly,
liquid moisture, circulation and viscous core radius. The closed system:
  * dw/dt = g T'/T0 - D w -- buoyant acceleration vs entrainment drag;
  * dT'/dt = -N^2 T0 w / g - lambda T' + (L_v/cp) dq/dt -- Brunt-Vaisala
    restoring (T0, not H: the term must have the K/s dimension) plus
    latent-heat release from condensation;
  * dq/dt = -k_cond q (u_max/u_ref) -- moisture consumed by the swirl;
  * dGamma/dt = -mu Gamma + c_G H w -- swirl spun by the rotating updraft;
  * dR_c/dt = 2 nu / R_c -- viscous core growth.
Integration: classical RK4 with dt = 0.25 s.

~RU~
Термодинамическое ODE-ядро двух ячеек с осциллятором Брента-Вяйсяля.
Замкнутая пятиуравненная система: плавучесть против сопротивления,
возврат Брента-Вяйсяля (T0, не H: размерность слагаемого -- К/с) плюс
скрытое тепло конденсации, расход влаги закруткой, раскрутка циркуляции
восходящим потоком и вязкий рост ядра. Интегратор -- классический RK4,
dt = 0.25 с.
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

function _buoy_rhs(e::BuoyantParcelEngine, y::Vector{Float64})
    w, t_anom, q_l, gamma, rc = y
    u_max = gamma / (2.0 * pi * max(rc, _EPS_R))
    dq = -e.k_cond * q_l * (u_max / 30.0)
    dw = e.g * t_anom / e.t0_k - e.drag * w - 1.2e-4 * u_max * w
    dt_a = -e.n2 * e.t0_k * w / e.g - e.lambda_rad * t_anom + e.lv_cp * (-dq)
    dgamma = -e.mu_gamma * gamma + e.c_gamma * e.h_trunk * w
    drc = 2.0 * e.nu / max(rc, _EPS_R)
    return [dw, dt_a, dq, dgamma, drc]
end

function engine_run(e::BuoyantParcelEngine)
    t0 = time()
    y = [0.0, e.t_anomaly0, e.q_l0, 0.0, e.rc0]
    t_s = Float64[]; u_max_ms = Float64[]; r_core_m = Float64[]
    r_env_m = Float64[]; updraft_ms = Float64[]; delta_p_min = Float64[]
    dt = 0.25
    for t in 0:e.seconds
        w, t_anom, q_l, gamma, rc = y
        u_max = gamma / (2.0 * pi * max(rc, _EPS_R))
        p_axis = 0.5 * ℯ * e.rho_s * u_max * u_max
        ratio = e.delta_lcl_pa / max(p_axis, 1e-12)
        r_fun = ratio < 1.0 ? rc * sqrt(max(0.0, 1.0 - ratio)) : 0.0
        push!(t_s, Float64(t))
        push!(u_max_ms, round(Float64(u_max); digits=4))
        push!(r_core_m, round(Float64(rc); digits=4))
        push!(r_env_m, round(Float64(r_fun); digits=4))
        push!(updraft_ms, round(Float64(w); digits=4))
        push!(delta_p_min, round(Float64(-p_axis); digits=2))
        for _sub in 1:4  # 4 RK4 steps of 0.25 s per model second
            k1 = _buoy_rhs(e, y)
            k2 = _buoy_rhs(e, y .+ 0.5 * dt .* k1)
            k3 = _buoy_rhs(e, y .+ 0.5 * dt .* k2)
            k4 = _buoy_rhs(e, y .+ dt .* k3)
            y = y .+ dt .* (k1 .+ 2 .* k2 .+ 2 .* k3 .+ k4) ./ 6.0
        end
    end
    metrics = Dict{String,Any}("dt_s" => dt,
                               "u_max_peak" => round(maximum(u_max_ms); digits=4),
                               "w_peak_ms" => round(maximum(updraft_ms); digits=4),
                               "r_funnel_final" => round(r_env_m[end]; digits=4),
                               "wall_s" => round(time() - t0; digits=4))
    return Dict{String,Any}(
        "engine" => "buoyancy",
        "title_ru" => "Двухъячейковый плавучий парад (RK4 ODE)",
        "title_en" => "Two-cell buoyant parcel (RK4 ODE)",
        "method_ru" => "частица Брента-Вяйсяля + скрытое тепло + циклострофическая " *
                       "раскрутка, RK4 dt=0.25 с",
        "method_en" => "Brunt-Vaisala parcel + latent heat + cyclostrophic swirl " *
                       "spin-up, RK4 dt=0.25 s",
        "params" => Dict{String,Any}("g" => e.g, "t0_k" => e.t0_k, "h_m" => e.h_trunk,
                                     "n2" => e.n2, "nu_m2_s" => e.nu,
                                     "rc0_m" => e.rc0, "seconds" => e.seconds,
                                     "seed" => e.seed),
        "series" => Dict{String,Any}("t_s" => t_s, "u_max_ms" => u_max_ms,
                                     "r_core_m" => r_core_m, "r_env_m" => r_env_m,
                                     "updraft_ms" => updraft_ms,
                                     "delta_p_min_pa" => delta_p_min),
        "profile" => Dict{String,Any}(), "metrics" => metrics)
end

# ---------------------------------------------------------------------------
# registry + comparison runner
# ---------------------------------------------------------------------------

const ENGINE_REGISTRY = Dict{String,Any}(
    "spectral" => :spectral,
    "lagrangian" => :lagrangian,
    "filaments" => :filaments,
    "buoyancy" => :buoyancy,
)

"Stable engine order used everywhere (menus, report, CSV).
~RU~ Стабильный порядок движков для меню, отчёта и CSV."
engine_order() = ["spectral", "lagrangian", "filaments", "buoyancy"]

function _make_engine(name::String; seconds::Int, seed::Int, u_max::Float64=30.0,
                      rc0::Float64=35.0, nu::Float64=1.0, quality::String="fast")
    if name == "spectral"
        return SpectralDiffusionEngine(u_max=u_max, rc0=rc0, nu=nu,
                                       seconds=seconds, seed=seed,
                                       n_grid=(quality == "high" ? 192 : 96))
    elseif name == "lagrangian"
        return LagrangianSwirlEngine(u_max=u_max, rc0=rc0, nu=nu,
                                     seconds=seconds, seed=seed,
                                     n_particles=(quality == "high" ? 1400 : 700))
    elseif name == "filaments"
        return VortexFilamentEngine(gamma0=2.0 * pi * rc0 * u_max, rc0=rc0, nu=nu,
                                    seconds=seconds, seed=seed)
    elseif name == "buoyancy"
        return BuoyantParcelEngine(nu=nu, rc0=rc0, seconds=seconds, seed=seed)
    else
        error("unknown engine: '$name' (known: $(join(engine_order(), ", ")))")
    end
end

"""
    run_engine_comparison(; seconds=60, seed=42, u_max=30.0, rc0=35.0, nu=1.0,
                          engines=nothing, quality="fast")

Run every engine on the same environment and return the comparison. All
engines receive the identical environmental anchor triple (u_max, rc0,
nu); each converts it through its own formulation. The result dict
carries the per-engine payloads, a shared ``meta`` block and the
cross-engine ``consensus`` metrics.

~RU~
Запустить все движки на одной окружающей среде и вернуть сравнение.
Каждому движку передаётся одинаковая якорная тройка (u_max, rc0, nu);
каждый переводит её своей формулировкой. Результат несёт payloads
движков, общий блок meta и кросс-метрики consensus.
"""
function run_engine_comparison(; seconds::Int=60, seed::Int=42,
                               u_max::Float64=30.0, rc0::Float64=35.0,
                               nu::Float64=1.0, engines=nothing,
                               quality::String="fast")
    seconds = clamp(seconds, 1, 600)
    names = engines === nothing ? engine_order() : String.(engines)
    payloads = Dict{String,Any}[]
    for name in names
        eng = _make_engine(name; seconds=seconds, seed=seed, u_max=u_max,
                           rc0=rc0, nu=nu, quality=quality)
        push!(payloads, engine_run(eng))
    end

    umax_final = [Float64(p["series"]["u_max_ms"][end]) for p in payloads]
    rcore_final = [Float64(p["series"]["r_core_m"][end]) for p in payloads]
    law = sqrt(rc0 * rc0 + 4.0 * nu * seconds)
    spec_idx = findfirst(p -> p["engine"] == "spectral", payloads)
    consensus = Dict{String,Any}(
        "u_max_final_ms" => [round(x; digits=4) for x in umax_final],
        "u_max_spread" => round(maximum(umax_final) - minimum(umax_final); digits=4),
        "r_core_final_m" => [round(x; digits=4) for x in rcore_final],
        "core_law_rc_m" => round(law; digits=4),
        "spectral_core_law_ratio" => (spec_idx === nothing ? nothing :
            round(rcore_final[spec_idx] / law; digits=6)),
        "seconds" => seconds, "seed" => Int(seed))
    return Dict{String,Any}(
        "meta" => Dict{String,Any}("u_max_ms" => u_max, "rc0_m" => rc0,
                                   "nu_m2_s" => nu, "seconds" => seconds,
                                   "seed" => Int(seed), "engines" => names),
        "engines" => payloads, "consensus" => consensus)
end

"Compact themed console table of an engine comparison.
~RU~ Компактная тематическая консольная таблица сравнения движков."
function comparison_console_table(result)
    cons = result["consensus"]
    rows = String[
        "  движок        u_max(финал)   r_core(финал)   метод",
        "  engine        u_max(final)   r_core(final)   method",
    ]
    for (p, um, rc) in zip(result["engines"], cons["u_max_final_ms"],
                           cons["r_core_final_m"])
        push!(rows, @sprintf("  %-12s  %12.3f  %13.3f   %s", p["engine"], um, rc,
                             p["method_en"][1:min(end, 44)]))
    end
    push!(rows, @sprintf("  core law R_c^2=R_c0^2+4nu t -> %.3f m; spectral ratio = %s",
                         cons["core_law_rc_m"], string(cons["spectral_core_law_ratio"])))
    return rows
end

"Persist an engine-comparison result as pretty JSON.
~RU~ Сохранить результат сравнения движков в красивый JSON."
function save_engines_json(result, path::AbstractString)
    mkpath(dirname(String(path)))
    open(String(path), "w") do fh
        write(fh, jsonwrite(result; indent=1))
    end
    return path
end
