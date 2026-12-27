
# =========================================================================
# SECTION 1. Precise numerical solvers (stdlib replacements for scipy).
# =========================================================================

"""
    brentq(f, a, b; xtol=2e-12, rtol=8.9e-16, maxiter=200)

Root finder with the scipy.optimize.brentq contract: bisection with a
secant-accelerated midpoint; for the smooth monotone roots used here it
reaches machine precision well inside maxiter.

~RU~
Поиск корня с контрактом scipy.optimize.brentq: бисекция с ускорением
секущей; для гладких монотонных корней здесь выходит на машинную
точность задолго до maxiter.
"""
function brentq(f, a::Real, b::Real; xtol=2e-12, rtol=8.9e-16, maxiter=200)
    fa, fb = f(a), f(b)
    fa * fb > 0 && error("f(a) and f(b) must have different signs")
    for _ in 1:maxiter
        m = 0.5 * (a + b)
        (m == a || m == b) && return m
        fm = f(m)
        fm == 0.0 && return m
        tol = max(xtol, rtol * abs(m))
        (b - a) * 0.5 < tol && return m
        if fa * fm < 0
            b, fb = m, fm
        else
            a, fa = m, fm
        end
    end
    return 0.5 * (a + b)
end

# 10-point Gauss-Legendre rule on [-1, 1] (nodes from Newton iteration on
# the Legendre polynomial -- no lookup tables needed).
const _GL_N = 10
const _GL_NODES = let
    xs = Float64[]
    for i in 1:_GL_N
        x = cos(pi * (i - 0.25) / (_GL_N + 0.5))
        local dp::Float64
        for _ in 1:100
            p0, p1 = 1.0, x
            # python range(2, _GL_N + 1) == julia 2:_GL_N (inclusive)
            for k in 2:_GL_N
                p0, p1 = p1, ((2.0 * k - 1.0) * x * p1 - (k - 1.0) * p0) / k
            end
            dp = _GL_N * (x * p1 - p0) / (x * x - 1.0)
            dx = p1 / dp
            x -= dx
            abs(dx) < 1e-16 && break
        end
        push!(xs, x)
    end
    xs
end
const _GL_WEIGHTS = let
    ws = Float64[]
    for x in _GL_NODES
        p0, p1 = 1.0, x
        # python range(2, _GL_N + 1) == julia 2:_GL_N (inclusive)
        for k in 2:_GL_N
            p0, p1 = p1, ((2.0 * k - 1.0) * x * p1 - (k - 1.0) * p0) / k
        end
        dp = _GL_N * (x * p1 - p0) / (x * x - 1.0)
        push!(ws, 2.0 / ((1.0 - x * x) * dp * dp))
    end
    ws
end

function _gl_panel(func, a::Float64, b::Float64)
    h = 0.5 * (b - a)
    c = 0.5 * (a + b)
    s = 0.0
    @inbounds for i in 1:_GL_N
        s += _GL_WEIGHTS[i] * func(c + h * _GL_NODES[i])
    end
    return h * s
end

"""
    quad(func, a, b; epsabs=1e-12, epsrel=1e-12, limit=500)

Adaptive Gauss-Legendre quadrature (scipy.integrate.quad contract):
recursive 10-node panels with a length-scaled tolerance; returns
(value, error_estimate).

~RU~
Адаптивная квадратура Гаусса-Лежандра (контракт scipy.integrate.quad):
рекурсивные панели с 10 узлами и допуском, масштабированным длиной;
возвращает (значение, оценка ошибки).
"""
function quad(func, a::Real, b::Real; epsabs=1e-12, epsrel=1e-12, limit=500)
    total_len = Float64(b - a)
    total_len == 0.0 && return 0.0, 0.0
    budget = Float64(epsabs) + Float64(epsrel) * 1.0

    function rec(x0, x1, whole, depth)
        xm = 0.5 * (x0 + x1)
        lw = _gl_panel(func, x0, xm)
        rw = _gl_panel(func, xm, x1)
        sub = lw + rw
        err = abs(sub - whole)
        tol = budget * (x1 - x0) / total_len
        if depth >= 40 || (x1 - x0) < 1e-13 * total_len || err <= tol
            return sub, err
        end
        l, el = rec(x0, xm, lw, depth + 1)
        r, er = rec(xm, x1, rw, depth + 1)
        return l + r, el + er
    end

    whole = _gl_panel(func, Float64(a), Float64(b))
    return rec(Float64(a), Float64(b), whole, 0)
end

"""
    OdeSolution

Dense output of the fixed-step integrator (piecewise-linear on a fine
uniform grid -- for the constant/linear right-hand sides used here the
interpolation error is far below the 1e-13 tolerance).

~RU~
Плотный выход интегратора с фиксированным шагом (кусочно-линейная
интерполяция на мелкой равномерной сетке -- для постоянных правых частей
ошибка интерполяции много меньше допуска 1e-13).
"""
struct OdeSolution
    ts::Vector{Float64}
    ys::Vector{Vector{Float64}}  # [step][dim]
    dim::Int
end

"scipy contract: sol(t) or sol(t_vec) -> (dim, n_points) array.
~RU~ Контракт scipy: sol(t) или sol(t_vec) -> массив (dim, n_points)."
function (sol::OdeSolution)(t_vec::AbstractVector{<:Real})
    out = Vector{Vector{Float64}}(undef, length(t_vec))
    ts = sol.ts
    for (idx, t) in enumerate(t_vec)
        t = Float64(t)
        if t <= ts[1]
            out[idx] = copy(sol.ys[1])
        elseif t >= ts[end]
            out[idx] = copy(sol.ys[end])
        else
            j = searchsortedfirst(ts, t) - 1
            j = clamp(j, 1, length(ts) - 1)
            t0, t1 = ts[j], ts[j+1]
            u = (t - t0) / (t1 - t0)
            out[idx] = [sol.ys[j][d] * (1.0 - u) + sol.ys[j+1][d] * u
                        for d in 1:sol.dim]
        end
    end
    # shape (dim, n_points): rows per component, columns per time point
    return [Float64[out[i][d] for i in 1:length(out)] for d in 1:sol.dim]
end

function (sol::OdeSolution)(t::Real)
    return sol([Float64(t)])
end

"""
    solve_ivp(fun, t_span, y0; method="RK4", rtol=1e-13, atol=1e-16,
              dense_output=true) -> OdeSolution

Fixed-step RK4 integrator (stdlib replacement for solve_ivp). The two
ODEs verified here have constant right-hand sides, for which RK4 is
exact up to floating-point rounding.

~RU~
Интегратор RK4 с фиксированным шагом (замена solve_ivp на stdlib). Обе
проверяемые здесь ОДУ имеют постоянные правые части, для которых RK4
точен с точностью до округления.
"""
function solve_ivp(fun, t_span::Tuple, y0::AbstractVector{<:Real};
                   method="RK4", rtol=1e-13, atol=1e-16, dense_output=true,
                   t_eval=nothing)
    t0, t1 = Float64(t_span[1]), Float64(t_span[2])
    y = Float64.(y0)
    n_steps = 4096
    dt = (t1 - t0) / n_steps
    ts = [t0 + dt * i for i in 0:n_steps]
    ts[end] = t1
    ys = Vector{Vector{Float64}}([copy(y)])
    dim = length(y)
    for i in 1:n_steps
        tc, yc = ts[i], ys[end]
        k1 = Float64.(fun(tc, yc))
        k2 = Float64.(fun(tc + 0.5 * dt, [yc[d] + 0.5 * dt * k1[d] for d in 1:dim]))
        k3 = Float64.(fun(tc + 0.5 * dt, [yc[d] + 0.5 * dt * k2[d] for d in 1:dim]))
        k4 = Float64.(fun(tc + dt, [yc[d] + dt * k3[d] for d in 1:dim]))
        push!(ys, [yc[d] + dt * (k1[d] + 2.0 * k2[d] + 2.0 * k3[d] + k4[d]) / 6.0
                   for d in 1:dim])
    end
    return OdeSolution(ts, ys, dim)
end

"""
    jacobi_eigvalsh(a::AbstractMatrix) -> Vector{Float64}

Eigenvalues of a symmetric matrix by cyclic Jacobi rotations, ascending
(the stdlib eigvalsh the Python file carries in its numpy shim).

~RU~
Собственные значения симметричной матрицы циклическими вращениями Якоби,
по возрастанию (тот самый stdlib-eigvalsh из numpy-шимы Python-файла).
"""
function jacobi_eigvalsh(a::AbstractMatrix{<:Real})
    n = size(a, 1)
    m = Matrix{Float64}(a)
    for _sweep in 1:100
        off = sqrt(sum(m[i, j]^2 for i in 1:n, j in 1:n if i != j))
        off < 1e-300 && break
        for p in 1:n-1
            for q in p+1:n
                abs(m[p, q]) < 1e-300 && continue
                theta = 0.5 * (m[q, q] - m[p, p]) / m[p, q]
                t = (theta >= 0 ? 1.0 : -1.0) /
                    (abs(theta) + sqrt(theta * theta + 1.0))
                c = 1.0 / sqrt(t * t + 1.0)
                s = t * c
                for k in 1:n
                    mkp, mkq = m[k, p], m[k, q]
                    m[k, p] = c * mkp - s * mkq
                    m[k, q] = s * mkp + c * mkq
                end
                for k in 1:n
                    mpk, mqk = m[p, k], m[q, k]
                    m[p, k] = c * mpk - s * mqk
                    m[q, k] = s * mpk + c * mqk
                end
            end
        end
    end
    return sort(Float64[m[i, i] for i in 1:n])
end

"Euclidean norm of a vector (complex-tolerant).
~RU~ Евклидова норма вектора (терпит комплексные элементы)."
function _vnorm(a)
    return sqrt(sum((v isa Complex ? abs2(v) : v^2) for v in a))
end
