#!/usr/bin/env julia
# =========================================================================
# TORNADO MASTER EQUATION LAB -- all-in-one single file (Julia), zero
# external dependencies.  Native port of tornado_all_in_one.py.
#
# One self-sufficient file that carries the whole unified task of the
# tornado master equation laboratory: the analytic corkscrew closure
# (letters T2/W/K/H over exact Navier-Stokes primitives), the master
# operator letter table, the committed anchor protocols with their SHA-256
# integrity gate, the dimensional SI (r, z) conical solver with the
# height-aware condensation funnel, the high-precision numerical
# verifiers, the empirical benchmark against the observed Moore 2013-05-20
# couplet, the four standalone physics engines (spectral NS vortex, SPH
# swarm, Biot-Savart ring stack, moist buoyant parcel) and the regression
# self-test suite (one check per advisor-reported bug, including the three
# core-physics fixes: the spectral Poisson sign ``+omega_hat/K^2``, the
# Brunt-Vaisala T0 dimension and the cylindrical divergence ``u_r/r``).
#
# This IS the Julia clone: where the Python file embeds a julia_torlab
# tree and runs it as a separate stage, this file runs natively -- the
# full parity unified task (50 checks), the four engines, the SHA-256
# gate and the 35 regression self-tests all live in this one script.
#
# Everything below uses the Julia standard library only (SHA, Printf,
# Random): no FFTW, no JSON.jl, no CSV.jl, no network. Run it and read
# the verdict:
#
#     julia tornado_all_in_one.jl             # the full result, exit 0/1
#     julia tornado_all_in_one.jl --help      # the staged modes
#
# File map
# --------
#   SECTION 0  pure-stdlib numerical layer: mixed-radix FFT, JSON
#              parser/writer, array helpers
#   SECTION 1  precise solvers: brentq, adaptive Gauss-Legendre quad, RK4
#              solve_ivp with dense output, cyclic Jacobi eigvalsh
#   SECTION 2  the core: master_equation.py (unified task, anchors, SI)
#   SECTION 3  the four standalone physics engines (engines_ext.py)
#   SECTION 4  the 1 Hz timeline diagnostics (diagnostics.py)
#   SECTION 5  the embedded anchor protocols + integrity gate
#   SECTION 6  the Julia-clone native stage (this file itself)
#   SECTION 7  the regression self-test suite
#   SECTION 8  the entry point
#
# ~RU~
# Однофайловая, полностью самодостаточная Julia-версия лаборатории
# мастер-уравнения торнадо: только стандартная библиотека Julia (без
# FFTW/JSON.jl/CSV.jl и без внешних данных), все семь якорных протоколов
# встроены внутрь с контролем SHA-256, все четыре физических движка,
# единая задача на 50 проверок и полный набор регрессионных селфтестов
# (по одному на каждую найденную ошибку). Запустил один файл -- получил
# итог.
# =========================================================================

using SHA
using Printf
using Random: Xoshiro, randn, rand

const RUNNER_VERSION = "tornado-all-in-one-jl-1.0"
const _IS_JULIA = true  # the clone stage is native: this file is the clone

# =========================================================================
# SECTION 0. Minimal pure-stdlib numerical layer (FFT, JSON, helpers).
#
# The Python original carries a numpy shim; Julia has arrays natively, so
# this section only supplies the pieces the verification code actually
# uses: a mixed-radix complex FFT (radix 2 and 3, any factorable length),
# a tiny JSON reader/writer and the small array helpers (linspace, trapz,
# np.gradient-compatible central differences).
# =========================================================================

# ---------------------------------------------------------------------
# FFT: recursive mixed-radix Cooley-Tukey (factors 2 and 3, naive DFT
# for coprime leaves). Covers every size the engines use (64, 96, 128,
# 192) with O(n log n) work and no external packages.
# ---------------------------------------------------------------------

"""
    fft1d!(a::Vector{ComplexF64}, inverse::Bool=false) -> Vector{ComplexF64}

In-place mixed-radix (2 and 3) Cooley-Tukey FFT (decimation in time with
an even/odd de-interleave at every level); `inverse=true` applies the
conjugate twiddles and the 1/n factor, matching the numpy convention.

~RU~
Смешанно-основное (2 и 3) БПФ Кули-Тьюки на месте (децимация по времени с
разделением на чётные/нечётные отсчёты на каждом уровне); `inverse=true`
применяет сопряжённые поворачивающие множители и множитель 1/n -- как в
numpy.
"""
function fft1d!(a::Vector{ComplexF64}, inverse::Bool=false)
    n = length(a)
    n <= 1 && return a
    out = _fft_rec!(a, inverse ? 1.0 : -1.0)
    @inbounds for i in 1:n
        a[i] = out[i]
    end
    if inverse
        inv_n = 1.0 / n
        @inbounds for i in 1:n
            a[i] *= inv_n
        end
    end
    return a
end

function _fft_rec!(x::Vector{ComplexF64}, sign::Float64)::Vector{ComplexF64}
    n = length(x)
    n <= 1 && return copy(x)
    if iseven(n)
        h = n ÷ 2
        E = _fft_rec!([x[2 * j - 1] for j in 1:h], sign)  # even samples
        O = _fft_rec!([x[2 * j] for j in 1:h], sign)      # odd samples
        out = Vector{ComplexF64}(undef, n)
        @inbounds for k in 0:n-1
            ang = sign * 2π * k / n
            w = ComplexF64(cos(ang), sin(ang))
            out[k+1] = E[mod(k, h) + 1] + w * O[mod(k, h) + 1]
        end
        return out
    elseif n % 3 == 0
        n1 = n ÷ 3
        E0 = _fft_rec!([x[3 * j - 2] for j in 1:n1], sign)
        E1 = _fft_rec!([x[3 * j - 1] for j in 1:n1], sign)
        E2 = _fft_rec!([x[3 * j] for j in 1:n1], sign)
        rho = ComplexF64(cos(sign * 2π / 3), sin(sign * 2π / 3))
        out = Vector{ComplexF64}(undef, n)
        @inbounds for k in 0:n1-1
            ang = sign * 2π * k / n
            wk = ComplexF64(cos(ang), sin(ang))
            w2k = wk * wk
            e0 = E0[k+1]
            e1 = E1[k+1] * wk
            e2 = E2[k+1] * w2k
            out[k+1] = e0 + e1 + e2
            out[k+n1+1] = e0 + rho * e1 + rho^2 * e2
            out[k+2*n1+1] = e0 + rho^2 * e1 + rho * e2
        end
        return out
    else
        # coprime leaf: naive DFT (closes the recursion)
        out = Vector{ComplexF64}(undef, n)
        @inbounds for k in 0:n-1
            acc = 0.0 + 0.0im
            for j in 0:n-1
                ang = sign * 2π * j * k / n
                acc += x[j+1] * ComplexF64(cos(ang), sin(ang))
            end
            out[k+1] = acc
        end
        return out
    end
end

"""
    fft2(A::Matrix{Float64}) -> Matrix{ComplexF64}

2D FFT of a square matrix (rows then columns); any length that factors
into 2s and 3s (64, 96, 128, 192, ...).

~RU~
2D FFT квадратной матрицы (строки, затем колонки); длина должна
раскладываться на 2 и 3 (64, 96, 128, 192, ...).
"""
function fft2(A::Matrix{Float64})::Matrix{ComplexF64}
    n = size(A, 1)
    out = Matrix{ComplexF64}(A)
    buf = Vector{ComplexF64}(undef, n)
    for i in 1:n
        buf .= @view out[i, :]
        fft1d!(buf)
        out[i, :] .= buf
    end
    for k in 1:n
        buf .= @view out[:, k]
        fft1d!(buf)
        out[:, k] .= buf
    end
    return out
end

"Inverse 2D FFT (rows then columns). ~RU~ Обратный 2D FFT (строки, затем
колонки)."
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

"numpy.fft.fftfreq equivalent (cycles per sample); the spectral engine
scales it to radian wavenumbers by 2*pi/side. ~RU~ Аналог
numpy.fft.fftfreq (циклов на отсчёт); спектральный движок переводит его
в радианные волновые числа через 2*pi/side."
function fftfreq(n::Int, d::Real=1.0)
    val = [k <= n ÷ 2 ? k : k - n for k in 0:n-1]
    return Float64.(val) ./ (d * n)
end

# ---------------------------------------------------------------------
# JSON: minimal reader/writer, zero external dependencies (adapted from
# the embedded julia_torlab/src/jsonx.jl of the original repository).
# ---------------------------------------------------------------------

mutable struct _JParser
    s::String
    i::Int
end

_jpeek(p::_JParser) = p.i <= ncodeunits(p.s) ? codeunit(p.s, p.i) : 0x00

function _jskip!(p::_JParser)
    while p.i <= ncodeunits(p.s)
        c = codeunit(p.s, p.i)
        (c == 0x20 || c == 0x09 || c == 0x0a || c == 0x0d) || break
        p.i += 1
    end
end

function _jexpect!(p::_JParser, c::UInt8)
    _jskip!(p)
    _jpeek(p) == c || error("JSON: expected '$(Char(c))' at position $(p.i)")
    p.i += 1
end

function _jstring!(p::_JParser)::String
    _jexpect!(p, UInt8('"'))
    io = IOBuffer()
    while true
        p.i <= ncodeunits(p.s) || error("JSON: unterminated string")
        c = codeunit(p.s, p.i)
        p.i += 1
        if c == UInt8('"')
            break
        elseif c == UInt8('\\')
            p.i <= ncodeunits(p.s) || error("JSON: dangling escape")
            e = codeunit(p.s, p.i)
            p.i += 1
            if e == UInt8('"'); print(io, '"')
            elseif e == UInt8('\\'); print(io, '\\')
            elseif e == UInt8('/'); print(io, '/')
            elseif e == UInt8('b'); print(io, '\b')
            elseif e == UInt8('f'); print(io, '\f')
            elseif e == UInt8('n'); print(io, '\n')
            elseif e == UInt8('r'); print(io, '\r')
            elseif e == UInt8('t'); print(io, '\t')
            elseif e == UInt8('u')
                hex = SubString(p.s, p.i, p.i + 3)
                p.i += 4
                cp = parse(UInt32, hex; base=16)
                if 0xD800 <= cp <= 0xDBFF && p.i + 5 <= ncodeunits(p.s) &&
                   codeunit(p.s, p.i) == UInt8('\\') && codeunit(p.s, p.i+1) == UInt8('u')
                    lo = parse(UInt32, SubString(p.s, p.i+2, p.i+5); base=16)
                    if 0xDC00 <= lo <= 0xDFFF
                        cp = 0x10000 + ((cp - 0xD800) << 10) + (lo - 0xDC00)
                        p.i += 6
                    end
                end
                print(io, Char(cp))
            else
                error("JSON: unknown escape \\$(Char(e))")
            end
        else
            write(io, c)
        end
    end
    return String(take!(io))
end

function _jnumber!(p::_JParser)::Real
    _jskip!(p)
    start = p.i
    isfloat = false
    while p.i <= ncodeunits(p.s)
        c = codeunit(p.s, p.i)
        if (UInt8('0') <= c <= UInt8('9')) || c == UInt8('-') || c == UInt8('+')
            p.i += 1
        elseif c == UInt8('.') || c == UInt8('e') || c == UInt8('E')
            isfloat = true
            p.i += 1
        else
            break
        end
    end
    token = SubString(p.s, start, p.i - 1)
    isempty(token) && error("JSON: expected a number at position $start")
    return isfloat ? parse(Float64, token) : parse(Int64, token)
end

function _jvalue!(p::_JParser)
    _jskip!(p)
    c = _jpeek(p)
    if c == UInt8('{')
        p.i += 1
        d = Dict{String,Any}()
        _jskip!(p)
        if _jpeek(p) == UInt8('}')
            p.i += 1
            return d
        end
        while true
            k = _jstring!(p)
            _jexpect!(p, UInt8(':'))
            d[k] = _jvalue!(p)
            _jskip!(p)
            n = _jpeek(p)
            if n == UInt8(',')
                p.i += 1
            elseif n == UInt8('}')
                p.i += 1
                return d
            else
                error("JSON: expected ',' or '}' at position $(p.i)")
            end
        end
    elseif c == UInt8('[')
        p.i += 1
        v = Any[]
        _jskip!(p)
        if _jpeek(p) == UInt8(']')
            p.i += 1
            return v
        end
        while true
            push!(v, _jvalue!(p))
            _jskip!(p)
            n = _jpeek(p)
            if n == UInt8(',')
                p.i += 1
            elseif n == UInt8(']')
                p.i += 1
                return v
            else
                error("JSON: expected ',' or ']' at position $(p.i)")
            end
        end
    elseif c == UInt8('"')
        return _jstring!(p)
    elseif c == UInt8('t')
        startswith(SubString(p.s, p.i, p.i+3), "true") || error("JSON: garbage")
        p.i += 4
        return true
    elseif c == UInt8('f')
        startswith(SubString(p.s, p.i, p.i+4), "false") || error("JSON: garbage")
        p.i += 5
        return false
    elseif c == UInt8('n')
        startswith(SubString(p.s, p.i, p.i+3), "null") || error("JSON: garbage")
        p.i += 4
        return nothing
    else
        return _jnumber!(p)
    end
end

"""
    jsonparse(str) -> Any

Parse a JSON document into `Dict{String,Any}` / `Vector{Any}` /
`String` / `Int64` / `Float64` / `Bool` / `nothing`.

~RU~
Разобрать JSON-документ в `Dict{String,Any}` / `Vector{Any}` / `String` /
`Int64` / `Float64` / `Bool` / `nothing`.
"""
function jsonparse(str::AbstractString)
    p = _JParser(String(str), 1)
    v = _jvalue!(p)
    _jskip!(p)
    p.i > ncodeunits(p.s) || error("JSON: trailing data after the document")
    return v
end

# -- writer (Python json.dumps(indent=1, ensure_ascii=False) look-alike) --

_jescape(c::Char) = c == '"' ? "\\\"" :
                    c == '\\' ? "\\\\" :
                    c == '\b' ? "\\b" :
                    c == '\f' ? "\\f" :
                    c == '\n' ? "\\n" :
                    c == '\r' ? "\\r" :
                    c == '\t' ? "\\t" :
                    c < ' ' ? string("\\u", lpad(string(UInt32(c); base=16), 4, "0")) :
                    string(c)

function _jwrite(io::IOBuffer, x::AbstractString, _lvl::Int)
    print(io, '"')
    for ch in x
        print(io, _jescape(ch))
    end
    print(io, '"')
end

_jwrite(io::IOBuffer, x::Integer, _lvl::Int) = print(io, Int64(x))

function _jwrite(io::IOBuffer, x::AbstractFloat, _lvl::Int)
    if isnan(x) || isinf(x)
        print(io, "\"", x, "\"")
    else
        print(io, Float64(x))
    end
end

_jwrite(io::IOBuffer, x::Bool, _lvl::Int) = print(io, x ? "true" : "false")
_jwrite(io::IOBuffer, ::Nothing, _lvl::Int) = print(io, "null")
_jwrite(io::IOBuffer, ::Missing, _lvl::Int) = print(io, "null")

function _jwrite(io::IOBuffer, x::AbstractVector, lvl::Int)
    if isempty(x)
        print(io, "[]")
        return
    end
    # homogeneous numeric rows stay compact (numpy-array look of the Python
    # json output), everything else nests
    allnum = all(v -> (v isa Real && !(v isa Bool)), x)
    if allnum
        print(io, '[')
        first = true
        for v in x
            first || print(io, ',')
            first = false
            _jwrite(io, v, lvl)
        end
        print(io, ']')
        return
    end
    pad = " " ^ lvl
    print(io, "[\n")
    first = true
    for v in x
        first || print(io, ",\n")
        first = false
        print(io, pad, " ")
        _jwrite(io, v, lvl + 1)
    end
    print(io, "\n", pad, "]")
end

function _jwrite(io::IOBuffer, x::AbstractDict, lvl::Int)
    if isempty(x)
        print(io, "{}")
        return
    end
    pad = " " ^ lvl
    print(io, "{\n")
    first = true
    for k in sort!(collect(keys(x)); by=String)
        first || print(io, ",\n")
        first = false
        print(io, pad, " ")
        _jwrite(io, String(k), lvl + 1)
        print(io, ": ")
        _jwrite(io, x[k], lvl + 1)
    end
    print(io, "\n", pad, "}")
end

_jwrite(io::IOBuffer, x::Symbol, lvl::Int) = _jwrite(io, String(x), lvl)

function _jwrite(io::IOBuffer, x, lvl::Int)
    _jwrite(io, String(string(x)), lvl)  # graceful fallback for exotic leaves
end

"""
    jsonwrite(x; indent=1) -> String

Serialize Julia values to a JSON string: objects sorted, UTF-8, NaN/Inf
as strings, one-space indent levels (the Python shell contract).

~RU~
Сериализовать значения Julia в JSON-строку: ключи отсортированы, UTF-8,
NaN/Inf строками, отступ в один пробел на уровень (контракт Python-оболочки).
"""
function jsonwrite(x; indent::Int=1)::String
    io = IOBuffer()
    _jwrite(io, x, indent)
    return String(take!(io))
end

# ---------------------------------------------------------------------
# small array helpers (the numpy subset the core actually uses)
# ---------------------------------------------------------------------

linspace(a::Real, b::Real, n::Int) = collect(range(a, b; length=n))

"numpy.trapz equivalent for explicit abscissas.
~RU~ Аналог numpy.trapz для явной сетки абсцисс."
function trapz(y::AbstractVector{<:Real}, x::AbstractVector{<:Real})
    n = length(y)
    n < 2 && return 0.0
    s = 0.0
    @inbounds for i in 1:n-1
        s += (x[i+1] - x[i]) * 0.5 * (y[i] + y[i+1])
    end
    return s
end

"""
    npgradient(f::Vector, h) -> Vector

numpy.gradient with the default edge_order=1: 2nd-order central
differences inside, first-order one-sided at the two edges.

~RU~
numpy.gradient с edge_order=1 по умолчанию: центральные разности второго
порядка внутри, односторонние первого порядка на краях.
"""
function npgradient(f::AbstractVector{<:Real}, h::Real)
    n = length(f)
    out = Vector{Float64}(undef, n)
    if n == 1
        out[1] = 0.0
        return out
    end
    @inbounds begin
        out[1] = (f[2] - f[1]) / h
        for i in 2:n-1
            out[i] = (f[i+1] - f[i-1]) / (2h)
        end
        out[n] = (f[n] - f[n-1]) / h
    end
    return out
end

"""
    npgradient_axis(f::Matrix, h, axis) -> Matrix

numpy.gradient along one matrix axis (axis=1: the first index varies --
the r direction of the SI grid; axis=2: the second index varies -- the z
direction), with the same edge_order=1 boundary behaviour.

~RU~
numpy.gradient вдоль одной оси матрицы (axis=1: первый индекс --
направление r сетки SI; axis=2: второй индекс -- направление z), с тем
же краевым поведением edge_order=1.
"""
function npgradient_axis(f::AbstractMatrix{<:Real}, h::Real, axis::Int)
    n1, n2 = size(f)
    out = zeros(Float64, n1, n2)
    if axis == 1
        for j in 1:n2
            col = f[:, j]
            out[:, j] .= npgradient(col, h)
        end
    else
        for i in 1:n1
            row = f[i, :]
            out[i, :] .= npgradient(row, h)
        end
    end
    return out
end

"numpy.digitize(v, edges) bin index (right-open bins), clamped.
~RU~ Индекс бина numpy.digitize(v, edges) (полуоткрытые бины), с ограничением."
function digitize_bin(v::Real, edges::AbstractVector{<:Real}, nbins::Int)
    idx = searchsortedfirst(edges, v) - 1
    return clamp(idx, 1, nbins)
end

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

# ---------------------------------------------------------------------------
# 10. Corkscrew verification: identities of the unified principle
# ---------------------------------------------------------------------------
const PROTOCOL_NAME = "two_cylinder_corkscrew.json"

_add_check!(checks, letter, identity, actual, expected=0.0; tol=1e-9, note="") =
    begin
        err = abs(Float64(actual) - Float64(expected))
        push!(checks, Dict{String,Any}(
            "letter" => letter, "identity" => identity,
            "expected" => Float64(expected), "actual" => Float64(actual),
            "abs_error" => err, "ok" => (err < tol), "note" => note))
    end

"""
    corkscrew_verification(p)

Verifies every link of the unified corkscrew principle. All checks are
closed analytic identities; errors are expected at roundoff level
(1e-12) except where a tolerance is stated (quadrature, FD geometry,
protocol anchors).

~RU~
Проверяет каждое звено единого штопорного принципа. Все проверки --
замкнутые аналитические тождества; ошибки ожидается на уровне округления
(1e-12), кроме мест с явным допуском (квадратура, КР-геометрия,
якорные протоколы).
"""
function corkscrew_verification(p::CorkscrewParams)
    checks = Dict{String,Any}[]
    zz = linspace(1e-9, p.H, 100001)

    # (1) H: chiral maximum exactly at mid-height (beta* = 45 deg)
    chi_mid = chirality([p.H / 2.0], p)[1]
    beta_mid = atan(local_pitch_tan_beta([p.H / 2.0], p)[1])
    _add_check!(checks, "H", "chi(H/2) = 1/2 (beta* = 45 deg, chiral optimum)",
                chi_mid, 0.5; tol=1e-15,
                note=@sprintf("beta(H/2) = %.6f deg", rad2deg(beta_mid)))

    # (2) H: closed form chi(z) = 2Hz/(4z^2+H^2) vs the definition sin(beta) cos(beta)
    beta = atan.(local_pitch_tan_beta(zz, p))
    chi_def = sin.(beta) .* cos.(beta)
    err_chi = maximum(abs.(chirality(zz, p) .- chi_def))
    _add_check!(checks, "H",
                "chi(z) = sin(beta) cos(beta) = 2Hz/(4z^2+H^2) (definition, full height)",
                err_chi, 0.0; tol=1e-12)

    # (3) H: mean chirality of the cone = ln(5)/4 (exact antiderivative)
    chi_int, _ = quad(z -> chirality([z], p)[1], 0.0, p.H; limit=500)
    chi_quad = chi_int / p.H
    _add_check!(checks, "H", "<chi> = (1/H) integral_0^H chi dz = ln(5)/4",
                chi_quad, mean_chirality(p); tol=1e-12,
                note=@sprintf("ln(5)/4 = %.12f (quad quadrature)", log(5.0) / 4.0))

    # (4) H: thrust/drift ratio cot(beta) = 2z/H (from the projector P_perp), parity at H/2
    cot_def = maximum(abs.(thrust_ratio(zz, p) .- chirality(zz, p) ./ sin.(beta) .^ 2))
    _add_check!(checks, "H", "|F_z|/|F_theta| = chi/sin^2(beta) = cot(beta) = 2z/H",
                cot_def, 0.0; tol=1e-12,
                note="force parity at z = H/2; <cot(beta)> = 1 exactly")

    # (5) H: curvature/torsion -- closed forms vs independent FD geometry
    theta_mid = helix_wavenumber(p) * p.H / 2.0
    k_c, t_c = frenet_serret_conical_helix(theta_mid, p)
    k_n, t_n = frenet_serret_numeric(theta_mid, p)
    _add_check!(checks, "H", "Frenet-Serret kappa: closed form = FD geometry (theta = k_h H/2)",
                abs(k_c - k_n) / k_c, 0.0; tol=1e-5,
                note=@sprintf("kappa = %.9f 1/m", k_c))
    _add_check!(checks, "H", "Frenet-Serret tau: closed form = FD geometry (theta = k_h H/2)",
                abs(t_c - t_n) / t_c, 0.0; tol=1e-5,
                note=@sprintf("tau = %.9f 1/m; tau/kappa = %.6f (Lanconet)", t_c, t_c / k_c))

    # (6) T2: winding does not change the cone -- L_helix closed form vs quadrature
    _add_check!(checks, "T2", "L_helix: closed form = quadrature",
                helix_length(p), helix_length_quadrature(p); tol=1e-8,
                note=@sprintf("L = %.3f m against the straight axis %.3f m",
                              helix_length(p), p.H / cos(deg2rad(p.alpha_deg))))

    # (7) T2: the winding preserves the cone -- |A2| = z tan(alpha) identically
    x2, y2, _z2 = screw_axis(zz, 137.0, p)
    err_env = maximum(abs.(hypot.(x2, y2) .- zz .* tan_alpha(p)))
    _add_check!(checks, "T2",
                "|A2(z,t)| = z tan(alpha) for all t (corkscrew envelope = base envelope)",
                err_env, 0.0; tol=1e-12)

    # (8) NS: Lamb-Oseen peak = Burgers-Rott r_peak/Rc = sqrt(x*), e^x = 1+2x
    _add_check!(checks, "NS", "r_peak/R_c = sqrt(x*), x*: e^x = 1+2x (Burgers-Rott 1.1209)",
                BURGERS_ROTT_RPEAK_OVER_RC, 1.1209064227785341; tol=1e-9,
                note=@sprintf("x* = %.15f", BURGERS_ROTT_X))

    # (9) NS: core diffusion -- exact law R_c^2(t) = R_c0^2 + 4 nu t (ds/dt property)
    t_test = 137.5
    rc = core_radius(p.R1, p.nu, t_test)
    rc_from_deriv = sqrt(p.R1^2 + 4.0 * p.nu * t_test)
    _add_check!(checks, "NS", "R_c^2(t) = R_c0^2 + 4 nu t (viscous core diffusion)",
                rc, rc_from_deriv; tol=1e-15)

    # (10) W: precession reproduces the design constant
    _add_check!(checks, "W",
                "Omega_p = kappa_w Gamma1/(2 pi R1^2) = 0.2626056561016273 rad/s (design)",
                precession_omega(p), 0.2626056561016273; tol=1e-15,
                note=@sprintf("T_wobble = %.4f s", TWO_PI / precession_omega(p)))

    # (11) phi relation: Gamma2/Gamma1 = 1/phi (as R1/R2 = phi)
    _add_check!(checks, "phi", "Gamma2/Gamma1 = 1/phi", gamma2(p) / p.Gamma1,
                1.0 / PHI; tol=1e-15)

    # (12) phi-ladder: dimensionless invariants are self-similar (SCALE = phi, phi^2)
    inv = phi_ladder_invariants(p)
    worst = 0.0
    for key in ("chi_mean", "cot_beta_mid", "kh_over_H", "envelope_slope",
                "gamma2_over_gamma1", "n_res")
        col = inv[key]
        worst = max(worst, maximum(col) - minimum(col))
    end
    _add_check!(checks, "phi",
                "chi, cot(beta), k_h H, tan(alpha), Gamma2/Gamma1, n_res invariant on SCALE in {1, phi, phi^2}",
                worst, 0.0; tol=1e-12,
                note="the wobble period scales as x phi: 23.93 -> 38.71 -> 62.64 s")

    # (13) K: Kelvin LIA spectrum -- omega_1 at the repository certificate
    _add_check!(checks, "K",
                "omega_1 = (2 S_theta/pi_L^2) ln(1/Pi_a) sin^2(pi/(2N)) = 1.2862070369784493 rad/s",
                kelvin_lia_omega(1), 1.2862070369784493; tol=1e-9,
                note="S_theta = V/R exact ratio; N = 30")

    # (14) K: the pi-antenna closure reproduces the certified gamma
    _add_check!(checks, "K",
                "gamma_pi = n_theta C_n V Pi_a ln(1+Pi_l)/(pi R Pi_l) = 1.3728838912813e-3 1/s",
                pi_needle_gamma_certified(), GAMMA_PI_CERTIFIED; tol=1e-15,
                note=@sprintf("Q1 = omega_1/gamma = %.4f",
                              kelvin_quality_factor(GAMMA_PI_CERTIFIED)))

    # (15) Bragg: winding between Kelvin modes 3 and 4, not on the fundamental mode
    n_res = bragg_resonance_kelvin(p)
    _add_check!(checks, "K",
                "n_res = k_h H/pi = 2/(pi tan(alpha)) in (3, 4) -- off resonance with n = 1",
                Float64(floor(n_res) + (3.0 < n_res < 4.0 ? 0.5 : 9.9)), 3.5; tol=1e-9,
                note=@sprintf("n_res = %.6f", n_res))

    # (16) Unified principle: the corkscrew pumping is positive and bounded
    w = pumping_velocity(zz, p)
    u_th2_ground = lamb_oseen_peak(gamma2(p), p.R2)[2]  # max of u_theta2 -- at the ground
    _add_check!(checks, "H",
                "0 < w_cs(z) <= chi_max max(u_theta2) = (1/2) u_theta2(0) (exact bound)",
                Float64(minimum(w) >= 0.0 && maximum(w) <= 0.5 * u_th2_ground),
                1.0; tol=1e-15,
                note=@sprintf("max w_cs = %.3f m/s at z/H = %.3f; bound 0.5 u_theta2(0) = %.3f m/s",
                              maximum(w), zz[argmax(w)] / p.H, 0.5 * u_th2_ground))

    return Dict{String,Any}("checks" => checks,
                            "all_ok" => all(c["ok"] for c in checks),
                            "n_checks" => length(checks))
end

"""
    build_protocol(p)

Assembles the two_cylinder_corkscrew.json protocol.

~RU~
Собирает протокол two_cylinder_corkscrew.json.
"""
function build_protocol(p::CorkscrewParams)
    summary = unified_state_summary(p)
    inv = phi_ladder_invariants(p)
    return Dict{String,Any}(
        "title" => "Two-cylinder corkscrew: the two-cylinder system reduced to the " *
                   "unified dynamical principle of the master equation",
        "scope" => ("analytic layer over exact Navier-Stokes primitives: every " *
                    "metric is a closed-form identity verified to machine precision"),
        "unified_principle" => Dict{String,Any}(
            "statement" => ("field -- a superposition of two Lamb-Oseen vortices on " *
                            "their axes; axes -- material lines (Helmholtz); " *
                            "differential rotation winds the tilted axis onto the " *
                            "trunk -- a conical helix psi = k_h z - Omega_p t; cores " *
                            "diffuse by the exact Navier-Stokes law; the envelope " *
                            "max(R1, rho + R_c2) preserves the cone; the chiral " *
                            "coupling chi = sin(beta)cos(beta) redistributes drag " *
                            "between drift and thrust (trace of the tensor = 2)"),
            "master_equation_extension" => MASTER_EQUATION_CORKSCREW),
        "design" => summary,
        "phi_ladder_invariants" => inv,
        "verification" => corkscrew_verification(p))
end

# ---------------------------------------------------------------------------
# 11. Letter table of the master operator
# ---------------------------------------------------------------------------
"The full table of master-equation terms: letter -> family -> formula ->
buttons/parameters that enter it.
~RU~ Полная таблица слагаемых мастер-уравнения: буква -> семейство ->
формула -> кнопки/параметры, входящие в неё."
function master_operator_terms(k::ControlVector)
    return [
        Dict{String,Any}("term" => "N_rot", "family" => "spectral_ns_phase_gyre",
                         "formula" => "P[u x omega] (rotational form)", "controls" => ["grid", "dt"],
                         "modules" => ["tasks/solver/solver.py"]),
        Dict{String,Any}("term" => "B_b (b-correction)", "family" => "spectral_ns_phase_gyre",
                         "formula" => "sin(theta_eff)(n x u_perp) - (1 - cos(theta_eff)) u_perp; theta_eff = theta gain gate |omega|/sqrt(|omega|^2 + delta^2)",
                         "controls" => ["mode", "theta", "gain", "gate", "delta", "kick_every", "rossby"],
                         "modules" => ["tasks/solver/solver.py", "tasks/console/static/index.html"]),
        Dict{String,Any}("term" => "C(f)", "family" => "spectral_ns_phase_gyre",
                         "formula" => "f(v, -u, 0), f = 1/Ro", "controls" => ["rotation", "rossby"],
                         "modules" => ["tasks/solver/solver.py"]),
        Dict{String,Any}("term" => "phi-seed", "family" => "spectral_ns_phase_gyre",
                         "formula" => "r=(R_branch-a)+a t^2, z=z0+h t, t=+-1; Gamma=(13,13,21,21) scale; R1/R2=phi",
                         "controls" => ["circulation_scale", "tornado_seed", "seed"],
                         "modules" => ["tasks/solver/solver.py"]),
        Dict{String,Any}("term" => "L_visc", "family" => "spectral_ns_phase_gyre",
                         "formula" => "nu Lap u, nu = 1/Re", "controls" => ["re"],
                         "modules" => ["tasks/solver/solver.py"]),
        Dict{String,Any}("term" => "G(Cs)", "family" => "boussinesq_les",
                         "formula" => "mu_t = rho (Cs Delta)^2 |S_dev|, Delta = (dx dy dz)^(1/3)",
                         "controls" => ["les_enabled", "smagorinsky_cs"],
                         "modules" => ["tasks/boussinesq/boussinesq.py", "tasks/atmospheric_fv/atmospheric_fv.py"]),
        Dict{String,Any}("term" => "F_FV", "family" => "atmospheric_fv_si",
                         "formula" => "face = 1/2 (f_L + f_R) - 1/2 a jump (Roe + vortical jump)",
                         "controls" => ["grid"],
                         "modules" => ["tasks/atmospheric_fv/atmospheric_fv.py"]),
        Dict{String,Any}("term" => "M", "family" => "atmospheric_fv_si",
                         "formula" => "moisture branch tasks/moisture/moisture.py: q_m=(q, rho r_v), r_v from the sounding; " *
                                      "r_vs = r_v/RH; T_v = T theta_v/theta (dry core of atmospheric_fv.py: 5 components)",
                         "controls" => ["moisture", "sounding_utc"],
                         "modules" => ["tasks/moisture/moisture.py"]),
        Dict{String,Any}("term" => "C(f) SI", "family" => "atmospheric_fv_si",
                         "formula" => "-f z_hat x u, f = 8.43e-5 1/s", "controls" => ["coriolis_f_s1"],
                         "modules" => ["tasks/atmospheric_fv/atmospheric_fv.py"]),
        Dict{String,Any}("term" => "U_hold", "family" => "tornado_state",
                         "formula" => "C(q*) = -rhs(q*) -- the exact holding force of the balance",
                         "controls" => String[],
                         "modules" => ["tasks/tornado_state/tornado_state.py"]),
        Dict{String,Any}("term" => "q* (balance)", "family" => "tornado_state",
                         "formula" => "G+G Delta p = -G+ R_h; u_theta(r), Delta p(r) -- design identities",
                         "controls" => ["velocity_scale_ms"],
                         "modules" => ["tasks/tornado_state/tornado_state.py"]),
        Dict{String,Any}("term" => "N_needles", "family" => "needle_models + needle_coupling",
                         "formula" => "delta u = curl A; A += t_hat w_c ds exp(-r^2/(2 sigma^2)); a^2(t) = a0^2 + 4 nu t;" *
                                      " u_swirl = gamma/(2 pi (r_perp^2 + a^2))",
                         "controls" => ["mix_weights(w_f,w_s,w_k)", "filter_sigma_cells"],
                         "modules" => ["tasks/needle_model/needle_model.py", "tasks/needles/needles.py",
                                       "tasks/needle_derivation/needle_derivation.py",
                                       "tasks/needle_coupling/needle_coupling.py"]),
        Dict{String,Any}("term" => "P_pi", "family" => "pi_needles",
                         "formula" => "gamma = n_theta C_n V Pi_a ln(1+Pi_l)/(pi R Pi_l)",
                         "controls" => ["n_theta"],
                         "modules" => ["tasks/pi_needles/pi_needles.py"]),
        Dict{String,Any}("term" => "R_radial", "family" => "radial_fit",
                         "formula" => "Phi(x; alpha, beta) = V_m (1+alpha/beta) x^alpha/(1+(alpha/beta) x^(alpha+beta)); Delta p_cyclo; R_funnel",
                         "controls" => String[],
                         "modules" => ["tasks/radial_fit/radial_fit.py"]),
        Dict{String,Any}("term" => "S_core", "family" => "vortex_core",
                         "formula" => "Phi_R = 2 Omega zeta; sigma_m = g0 - nu (k^2 + m^2) - d_m + cross_m",
                         "controls" => String[],
                         "modules" => ["tasks/vortex_core_stability/vortex_core_stability.py"]),
        Dict{String,Any}("term" => "A_lattice", "family" => "lattice_jacobian + lattice_eigen",
                         "formula" => "d(dq)/dt = A(q) dq; the spectral abscissa is the linear growth rate",
                         "controls" => String[],
                         "modules" => ["tasks/lattice/lattice.py", "tasks/lattice_eigen/lattice_eigen.py"]),
        Dict{String,Any}("term" => "T2 (two-cylinder envelope)", "family" => "two_cylinder_corkscrew",
                         "formula" => "R_env(z,t) = max(R1, |A2(z,t)| + R_c2(z,t)); |A2| = z tan(alpha); " *
                                      "the envelope slope tan(alpha) is invariant on the phi-ladder",
                         "controls" => ["alpha", "H", "R1", "R2"],
                         "modules" => ["lab/master_equation.py"]),
        Dict{String,Any}("term" => "W (precession/wobble)", "family" => "two_cylinder_corkscrew",
                         "formula" => "Omega_p = kappa_w Gamma1/(2 pi R1^2); psi(t) = Omega_p t; omega_t = 6 Omega_p (tremble); " *
                                      "T_wobble = 23.9263 s (design)",
                         "controls" => ["kappa_w", "Gamma1", "R1"],
                         "modules" => ["lab/master_equation.py"]),
        Dict{String,Any}("term" => "K (bending Kelvin waves)", "family" => "two_cylinder_corkscrew",
                         "formula" => "eta(z,t) = A_s d0(z) sin(k_s z - omega_w t); LIA spectrum: " *
                                      "omega_k = (2 S_theta/pi_L^2) ln(1/Pi_a) sin^2(pi k/(2N)); omega_1 = 1.2862 rad/s; Q1 = 936.87",
                         "controls" => ["A_snake", "omega_w_rel"],
                         "modules" => ["lab/master_equation.py", "tasks/pi_needles/pi_needles.py"]),
        Dict{String,Any}("term" => "H (corkscrew chiral coupling)", "family" => "two_cylinder_corkscrew",
                         "formula" => "psi(z,t) = k_h z - sigma Omega_p t; chi(z) = sin(beta) cos(beta) = 2Hz/(4z^2+H^2); " *
                                      "|F_z|/|F_theta| = cot(beta) = 2z/H; <chi> = ln(5)/4; w_cs = sigma chi u_theta2; " *
                                      "k_h = 2/(H tan(alpha)); n_res = 2/(pi tan(alpha)) = 3.610",
                         "controls" => ["handedness", "alpha"],
                         "modules" => ["lab/master_equation.py"]),
    ]
end

# ---------------------------------------------------------------------------
# 12. Verification of the letters against the committed anchor protocols
# ---------------------------------------------------------------------------
_load_json(path::AbstractString) = jsonparse(read(path, String))

"""
    master_verification(data_dir)

Verifies every letter of the master equation against the anchor protocols.

~RU~
Проверяет каждую букву мастер-уравнения по якорным протоколам.
"""
function master_verification(data_dir::AbstractString)
    checks = Dict{String,Any}[]

    # (a) phi geometry and theta_b -- spectral_ns_phase_gyre family
    g = phi_geometry_terms()
    push!(checks, Dict{String,Any}("letter" => "phi-seed", "identity" => "R1/R2 = phi",
                                   "expected" => PHI,
                                   "actual" => g["monograph_rho_R1_over_R2"],
                                   "abs_error" => abs(PHI - g["monograph_rho_R1_over_R2"])))
    push!(checks, Dict{String,Any}("letter" => "theta_b",
                                   "identity" => "theta_b = asin(1/(4 pi + 2 sqrt(3)))",
                                   "expected" => rad2deg(THETA_B), "actual" => g["theta_b_deg"],
                                   "abs_error" => abs(rad2deg(THETA_B) - g["theta_b_deg"])))

    # (b) tornado design identities -- against tornado_state.json.
    # Data integrity: every anchor block loads inside a guard -- a corrupted
    # or truncated protocol FAILS the verification instead of crashing or
    # silently passing (regression: 5 corruption modes passed all_ok=True).
    function _anchor_block(path, builder)
        try
            builder(_load_json(joinpath(data_dir, path)))
        catch exc
            push!(checks, Dict{String,Any}(
                "letter" => split(path, ".")[1],
                "identity" => "anchor protocol $path loads and is structurally valid",
                "expected" => "valid committed protocol",
                "actual" => "$(typeof(exc)): $(sprint(showerror, exc))",
                "abs_error" => nothing, "ok" => false,
                "note" => "data integrity: the committed anchor failed to load"))
        end
    end

    function _block_tornado_state(ts)
        u_max = Float64(ts["design"]["u_max_ms"])
        rc = Float64(ts["design"]["core_radius_m"])
        # cyclostrophic identity: d Delta p/dr = rho u_theta^2 / r -- exact for any rho.
        r_grid = linspace(0.05 * rc, 4.0 * rc, 20000)
        dp_grad_analytic = ℯ * 1.0 * u_max^2 .* (r_grid ./ rc^2) .*
                           exp.(-(r_grid .^ 2 ./ rc^2))
        cyclo_analytic = 1.0 .* design_tangential_profile(r_grid, u_max, rc) .^ 2 ./ r_grid
        err_cyclo = maximum(abs.(dp_grad_analytic .- cyclo_analytic))
        push!(checks, Dict{String,Any}("letter" => "Delta p identity",
                                       "identity" => "d Delta p/dr = rho u_theta^2/r (cyclostrophic, any rho)",
                                       "expected" => "exact identity", "actual" => err_cyclo,
                                       "abs_error" => err_cyclo))
        # surface density implied by the protocol (OUN 12 UTC sounding) vs the
        # committed SI-solver density -- a REAL cross-check.
        rho_s_implied = abs(Float64(ts["vortex_metrics"]["pressure_deficit_identity_pa"])) /
                        (0.5 * ℯ * u_max * u_max)
        rho_ref = _SI_CFG_DEFAULT.rho_s
        err_rho = abs(rho_s_implied - rho_ref)
        push!(checks, Dict{String,Any}(
            "letter" => "rho_s",
            "identity" => "Delta p(0) = -1/2 e rho_s u_max^2 -> protocol rho_s = SI solver density",
            "expected" => rho_ref, "actual" => rho_s_implied,
            "abs_error" => err_rho, "ok" => (err_rho <= 0.05 * rho_ref),
            "note" => @sprintf("rho_s = %.6f kg/m^3 (OUN 72357 sounding) vs SI solver %s kg/m^3, tol 5%%",
                               rho_s_implied, repr(rho_ref))))
        push!(checks, Dict{String,Any}(
            "letter" => "zeta(0)", "identity" => "zeta(0) = 2 sqrt(e) u_max/rc (exact core limit)",
            "expected" => design_core_vorticity(u_max, rc),
            "actual" => Float64(ts["vortex_metrics"]["core_vorticity_identity_s1"]),
            "abs_error" => abs(design_core_vorticity(u_max, rc) -
                               Float64(ts["vortex_metrics"]["core_vorticity_identity_s1"]))))
        # maximum of the design profile at r = rc
        r_grid2 = linspace(0.0, 4.0 * rc, 20001)
        prof = design_tangential_profile(r_grid2, u_max, rc)
        argmax_r = r_grid2[argmax(prof)]
        push!(checks, Dict{String,Any}("letter" => "u_theta(r)", "identity" => "argmax u_theta = rc",
                                       "expected" => rc, "actual" => argmax_r,
                                       "abs_error" => abs(rc - argmax_r)))
        push!(checks, Dict{String,Any}(
            "letter" => "Gamma(1 km)", "identity" => "Gamma(R) = 2 pi R u_theta(R)",
            "expected" => design_circulation(1000.0, u_max, rc),
            "actual" => Float64(ts["vortex_metrics"]["circulation_1km_m2_s"]),
            "abs_error" => abs(design_circulation(1000.0, u_max, rc) -
                               Float64(ts["vortex_metrics"]["circulation_1km_m2_s"]))))
    end

    _anchor_block("tornado_state.json", _block_tornado_state)

    # (c) modal core rates -- against vortex_core.json
    function _block_vortex_core(vc)
        scen = vc["scenarios"]["control"]
        p = scen["parameters"]
        rates = scen["growth_rates"]
        for m_int in 0:5
            if !haskey(rates, string(m_int))
                error("vortex_core growth_rates missing mode $m_int")
            end
        end
        worst = 0.0
        for (m_str, rate) in rates
            m = parse(Int, m_str)
            expect = modal_growth_rate(m, Float64(p["base_growth"]),
                                       Float64(p["viscosity"]),
                                       Float64(p["axial_wavenumber"]),
                                       Float64(p["needle_damping"]) +
                                       Float64(p["ring_damping"]) * (m_str == "0") +
                                       Float64(p["helix_damping"]) * (m_str == "1") +
                                       Float64(p["azimuthal_fastener_damping"]) * (m >= 2),
                                       Float64(p["ring_to_m2"]) * (m_str == "2") +
                                       Float64(p["helix_to_m1"]) * (m_str == "1"))
            worst = max(worst, abs(expect - Float64(rate)))
        end
        push!(checks, Dict{String,Any}("letter" => "sigma_m",
                                       "identity" => "sigma_m = g0 - nu (k^2 + m^2) - d_m + cross_m",
                                       "expected" => "all m=0..5", "actual" => "protocol control",
                                       "abs_error" => worst))
    end

    _anchor_block("vortex_core.json", _block_vortex_core)

    # (d) pi-needles -- rebuild gamma from the formula against pi_antenna.json.
    function _block_pi_antenna(pi)
        scales = pi["scales"]
        gauge = pi["gauge"]
        closures = pi["closures"]
        n_theta = Float64(scales["n_theta"])
        v_max = Float64(scales["V_max_ms"])
        r_c = Float64(scales["R_c_m"])
        c_n = Float64(closures["C_n"])
        pi_a = Float64(gauge["pi_a"])
        pi_l = Float64(gauge["pi_l"])
        gamma_protocol = Float64(scales["gamma_s"])
        gamma_formula = pi_needle_gamma(n_theta, v_max, r_c, c_n, pi_a, pi_l)
        err_gamma = abs(gamma_formula - gamma_protocol)
        push!(checks, Dict{String,Any}(
            "letter" => "gamma_pi",
            "identity" => "gamma = n_theta C_n V Pi_a ln(1+Pi_l)/(pi R Pi_l) = scales.gamma_s",
            "expected" => gamma_protocol, "actual" => gamma_formula,
            "abs_error" => err_gamma, "ok" => (err_gamma < 1e-12),
            "note" => @sprintf("n_theta=%g, V=%g m/s, R_c=%g m, C_n=%g, Pi_a=%.6g, Pi_l=%.6g; certified constant GAMMA_PI_CERTIFIED = %.6e",
                               n_theta, v_max, r_c, c_n, pi_a, pi_l, GAMMA_PI_CERTIFIED)))
    end

    _anchor_block("pi_antenna.json", _block_pi_antenna)

    # (e) generalized radial_fit profile -- against radial_fit.json (required keys).
    function _block_radial_fit(rf)
        fit = get(rf, "fit", rf)
        for key in ("alpha", "beta", "V_m_ms", "R_m_m")
            if !haskey(fit, key)
                error("radial_fit.fit missing required key '$key'")
            end
        end
        alpha = Float64(fit["alpha"])
        beta = Float64(fit["beta"])
        v_m = Float64(fit["V_m_ms"])
        r_m = Float64(fit["R_m_m"])
        (0.01 <= alpha <= 10.0) || error("radial_fit alpha out of physical range (0.01..10): $alpha")
        (0.01 <= beta <= 10.0) || error("radial_fit beta out of physical range (0.01..10): $beta")
        (1.0 <= v_m <= 150.0) || error("radial_fit V_m out of physical range (1..150 m/s): $v_m")
        (5.0 <= r_m <= 5000.0) || error("radial_fit R_m out of physical range (5..5000 m): $r_m")
        x_star = 1.0  # d Phi/dx = 0 <=> x^(alpha+beta) = 1: maximum exactly at x = 1 (= R_m)
        vmax_formula = generalized_profile([x_star * r_m], v_m, r_m, alpha, beta)[1]
        push!(checks, Dict{String,Any}(
            "letter" => "Phi(x; alpha, beta)",
            "identity" => "max Phi = Phi(R_m) = V_m (argument x=1; structure + physical ranges enforced)",
            "expected" => v_m, "actual" => vmax_formula,
            "abs_error" => abs(v_m - vmax_formula),
            "note" => @sprintf("alpha=%.4f, beta=%.4f, R_m=%.1f m (required keys, ranges 0.01..10 / 1..150 m/s / 5..5000 m)",
                               alpha, beta, r_m)))
    end

    _anchor_block("radial_fit.json", _block_radial_fit)

    # (f) numerical trace of Btheta -- against experiment.json (gyre vs control).
    function _block_experiment(exp)
        comp = get(exp, "comparison", nothing)
        if !(comp isa AbstractDict) || !haskey(comp, "energy_delta")
            error("experiment.comparison.energy_delta missing")
        end
        energy_delta = Float64(comp["energy_delta"])
        push!(checks, Dict{String,Any}(
            "letter" => "B_b trace", "identity" => "Delta E_gyre != 0 at s_mode = 1",
            "expected" => "nonzero", "actual" => energy_delta,
            "abs_error" => nothing, "ok" => (energy_delta != 0.0),
            "note" => "Delta E = $energy_delta, Delta BKM = $(get(comp, "bkm_integral_delta", nothing))"))
    end

    _anchor_block("experiment.json", _block_experiment)

    # (g) corkscrew letters T2/W/K/H -- against two_cylinder_corkscrew.json
    function _block_corkscrew(cs)
        d = cs["design"]
        ver = cs["verification"]
        if !(ver isa AbstractDict) || !haskey(ver, "all_ok") ||
           !(get(ver, "checks", nothing) isa AbstractVector)
            error("two_cylinder_corkscrew verification block is malformed")
        end
        worst_cs = 0.0
        for c in ver["checks"]
            if get(c, "abs_error", nothing) !== nothing
                worst_cs = max(worst_cs, Float64(c["abs_error"]))
            end
        end
        push!(checks, Dict{String,Any}(
            "letter" => "T2/W/K/H",
            "identity" => "17 corkscrew identities (chi = ln5/4, cot(beta) = 2z/H, Omega_p, n_res, phi-invariants)",
            "expected" => true, "actual" => ver["all_ok"],
            "abs_error" => worst_cs,
            "ok" => (ver["all_ok"] === true && worst_cs < 1e-6),
            "note" => "Omega_p = $(d["phase"]["Omega_p_rad_s"]), " *
                      "T_wobble = $(d["phase"]["wobble_period_s"]) s, " *
                      "max w_cs = $(@sprintf("%.3f", Float64(d["corkscrew"]["w_pump_max_ms"]))) m/s"))
    end

    _anchor_block(PROTOCOL_NAME, _block_corkscrew)

    for c in checks
        ae = get(c, "abs_error", nothing)
        if !haskey(c, "ok")
            # every check must carry a real error measure: None (no comparable
            # numbers) means NOT VERIFIABLE and fails -- the old rule turned
            # abs_error=None into an unconditional OK.
            if ae === nothing
                c["ok"] = false
            else
                exp_val = try
                    abs(Float64(c["expected"]))
                catch
                    1.0
                end
                c["ok"] = (Float64(ae) < 1e-9) || (Float64(ae) < 1e-6 * max(1.0, exp_val))
            end
        end
    end
    return Dict{String,Any}("checks" => checks,
                            "all_ok" => all(c["ok"] for c in checks))
end

# ---------------------------------------------------------------------------
# 13. Assembly of the master-equation artifact
# ---------------------------------------------------------------------------
"""
    build_assembly(data_dir, k)

Assembles the master_equation_assembly.json artifact.

~RU~
Собирает артефакт master_equation_assembly.json.
"""
function build_assembly(data_dir::AbstractString, k::ControlVector)
    verification = master_verification(data_dir)
    return Dict{String,Any}(
        "title" => "The tornado master equation: assembly of all algebraic formulas of the task",
        "scope" => ("analytic composition of the applied formulas; the operator " *
                    "collects every letter of the alphabet and verifies each one " *
                    "against the committed anchor protocols"),
        "master_equation" => Dict{String,Any}(
            "dimensionless_ns" => MASTER_EQUATION_DIMENSIONLESS,
            "si_finite_volume" => MASTER_EQUATION_SI,
            "corkscrew_unified_principle" => MASTER_EQUATION_CORKSCREW,
            "balanced_state" => MASTER_EQUATION_STATE,
            "metric_functionals" => MASTER_EQUATION_METRICS),
        "control_vector" => control_vector_as_dict(k),
        "constants" => Dict{String,Any}("phi" => PHI,
                                        "fibonacci" => collect(FIBONACCI),
                                        "theta_b_deg" => rad2deg(THETA_B),
                                        "initial_energy_target" => E_REF),
        "terms" => master_operator_terms(k),
        "verification" => verification)
end

# ---------------------------------------------------------------------------
# 14. Precise solver layer (v3): the dimensional SI (r, z) solver
# ---------------------------------------------------------------------------
# The analytic layer above reduces every claim to a closed-form identity.
# This section re-introduces the precise numerical solvers of the research
# package as one embedded branch of the same task: the dimensional SI
# conical-trunk solver on an (r, z) grid, the condensation-funnel solver and
# high-precision numerical verifiers (Gauss-Kronrod quadrature, DOP853 ODE,
# brentq/Newton root polishing, eigensolver). Every solver reads the same
# control vector as the analytic letters -- one physics, not separate demos.

"""
    SiConfig

Control vector of the dimensional SI (r, z) conical solver. Ported from
the research package ``tornado_master_equation_lab`` so the single file
carries its precise solver. All fields are SI; the defaults are the
committed sounding/panel values.

~RU~
Вектор управления размерного SI (r, z) конического солвера. Все поля в СИ;
значения по умолчанию -- зафиксированные значения зонда/панели.
"""
Base.@kwdef struct SiConfig
    rho_s::Float64 = 1.1104            # kg/m^3 (OUN 72357, 12 UTC surface density)
    u_max_ref::Float64 = 30.0          # m/s, near-ground peak tangential velocity
    delta_lcl_pa::Float64 = 850.0      # Pa, condensation (LCL) pressure-drop threshold
    cone_mode::String = "smooth_tanh"  # cylinder | linear | smooth_tanh
    r0_m::Float64 = 35.0               # core radius at the ground, m
    alpha_c::Float64 = 0.08            # tangent of the cone half-opening angle
    z_top_m::Float64 = 1200.0          # trunk height up to the cloud base, m
    z_trans_m::Float64 = 250.0         # smooth near-ground transition height, m
    conserve_circulation::Bool = true  # Gamma(z) = 2 pi r_c(z) u_max(z) ~ const
    w_up_peak_ms::Float64 = 18.0       # peak updraft of the stream function, m/s
    domain_radius_m::Float64 = 350.0   # radial extent of the (r, z) grid, m
    nr::Int = 80                       # radial nodes
    nz::Int = 64                       # vertical nodes
end

const _SI_CFG_DEFAULT = SiConfig()

gamma0(cfg::SiConfig) = 2.0 * pi * cfg.r0_m * cfg.u_max_ref

"Core radius r_c(z) of the SI solver (three cone modes).
~RU~ Радиус ядра r_c(z) SI-солвера (три режима конуса)."
function si_r_c_profile(z, cfg::SiConfig)
    z_arr = Float64.(z)
    if cfg.cone_mode == "cylinder"
        return fill(cfg.r0_m, size(z_arr))
    elseif cfg.cone_mode == "linear"
        return cfg.r0_m .+ cfg.alpha_c .* max.(z_arr, 0.0)
    elseif cfg.cone_mode == "smooth_tanh"
        z_pos = max.(z_arr, 0.0)
        return cfg.r0_m .+ cfg.alpha_c .* z_pos .*
               (0.35 .+ 0.65 .* tanh.(z_pos ./ cfg.z_trans_m))
    else
        error("Unknown cone_mode: $(cfg.cone_mode)")
    end
end

"Peak tangential velocity u_max(z): circulation-conserving or constant.
~RU~ Пиковая тангенциальная скорость u_max(z): с сохранением циркуляции
или постоянная."
function si_u_max_profile(z, cfg::SiConfig)
    rc = si_r_c_profile(z, cfg)
    if cfg.conserve_circulation
        return gamma0(cfg) ./ (2.0 * pi .* rc)
    end
    return fill(cfg.u_max_ref, size(rc))
end

"Exact axial vorticity zeta(0, z) = 2 sqrt(e) u_max(z)/r_c(z).
~RU~ Точная осевая завихренность zeta(0, z) = 2 sqrt(e) u_max(z)/r_c(z)."
function si_zeta_axis_exact(z, cfg::SiConfig)
    rc = si_r_c_profile(z, cfg)
    um = si_u_max_profile(z, cfg)
    return 2.0 * sqrt(ℯ) .* um ./ rc
end

"""
    si_conical_state(R, Z, cfg)

Conical-trunk fields on the (r, z) grid: u_theta, u_r, u_z, Delta p.
u_theta(r, z) = u_max(z) eta exp(-(eta^2 - 1)/2), eta = R/r_c(z);
Delta p = -1/2 e rho_s u_max^2 exp(-eta^2) (exact cyclostrophic deficit);
meridional flow from the self-similar Stokes stream function
psi = 0.5 w_peak r_c(z)^2 (1 - exp(-eta^2))  =>  div u = 0 exactly.

R and Z are matrices of shape (nr, nz) [r index first, z index second].

~RU~
Поля конического ствола на сетке (r, z): u_theta, u_r, u_z, Delta p.
Меридиональный поток -- из самоподобной функции тока Стокса;
div u = 0 точно. R и Z -- матрицы размера (nr, nz).
"""
function si_conical_state(R::AbstractMatrix, Z::AbstractMatrix, cfg::SiConfig)
    rc_1d = si_r_c_profile(Z[1, :], cfg)          # per z column
    um_1d = si_u_max_profile(Z[1, :], cfg)
    nr, nz = size(R)
    rc = repeat(reshape(rc_1d, 1, :), nr, 1)      # (nr, nz)
    um = repeat(reshape(um_1d, 1, :), nr, 1)
    eta = R ./ rc

    u_theta = um .* eta .* exp.(-0.5 .* (eta .^ 2 .- 1.0))
    delta_p = -0.5 * ℯ * cfg.rho_s .* (um .^ 2) .* exp.(-(eta .^ 2))
    dp_dr = [R[i, j] > 1e-12 ?
             cfg.rho_s * u_theta[i, j]^2 / max(R[i, j], 1e-12) : 0.0
             for i in 1:nr, j in 1:nz]

    z_1d = Z[1, :]
    dp_dz = npgradient_axis(delta_p, z_1d[2] - z_1d[1], 2)

    z_eps = 1e-3
    rc_up = si_r_c_profile(z_1d .+ z_eps, cfg)
    rc_dn = si_r_c_profile(max.(z_1d .- z_eps, 0.0), cfg)
    dr_slope = (rc_up .- rc_dn) ./ (z_eps .+ min.(z_1d, z_eps))
    rc_slope = repeat(reshape(dr_slope, 1, :), nr, 1)

    u_z = cfg.w_up_peak_ms .* exp.(-(eta .^ 2))
    dpsi_dz = cfg.w_up_peak_ms .* rc .* rc_slope .*
              (1.0 .- (1.0 .+ eta .^ 2) .* exp.(-(eta .^ 2)))
    u_r = [R[i, j] > 1e-9 ? -dpsi_dz[i, j] / max(R[i, j], 1e-9) : 0.0
           for i in 1:nr, j in 1:nz]
    gamma = 2.0 * pi .* R .* u_theta
    return Dict{String,Any}(
        "r_c" => rc, "u_max" => um, "eta" => eta, "u_theta" => u_theta,
        "u_r" => u_r, "u_z" => u_z, "delta_p" => delta_p,
        "dp_dr_analytic" => dp_dr, "dp_dz" => dp_dz, "gamma" => gamma,
        "zeta_axis" => si_zeta_axis_exact(Z[1, :], cfg))
end

"""
    si_condensation_funnel_radius(z, cfg)

Visible condensation funnel R_funnel(z) from |Delta p| >= Delta p_LCL:
R_funnel(z) = r_c(z) sqrt(-ln(delta_lcl / (1/2 e rho_s u_max(z)^2))) where
the axis deficit exceeds the LCL threshold, else 0 (no funnel at that level).

~RU~
Видимая конденсационная воронка R_funnel(z) из условия
|Delta p| >= Delta p_LCL; там, где дефицит на оси меньше порога, воронки нет.
"""
function si_condensation_funnel_radius(z, cfg::SiConfig)
    rc = si_r_c_profile(z, cfg)
    um = si_u_max_profile(z, cfg)
    p_axis = 0.5 * ℯ * cfg.rho_s .* (um .^ 2)
    ratio = cfg.delta_lcl_pa ./ max.(p_axis, 1e-12)
    r_funnel = zeros(Float64, length(z))
    for i in eachindex(ratio)
        if ratio[i] < 1.0
            r_funnel[i] = rc[i] * sqrt(-log(clamp(ratio[i], 1e-12, 1.0)))
        end
    end
    return r_funnel
end

"""
    evaluate_si_conical_master(cfg)

The precise SI solver of the master equation on the (r, z) grid. Solves
the balanced-state branch q* of the master equation (letter ``q*
(balance)``) as a field: conical trunk with circulation conservation,
exact cyclostrophic pressure and a divergence-free stream-function
meridional flow. Returns the fields and the numerical diagnostics.

~RU~
Точный SI-солвер мастер-уравнения на сетке (r, z). Решает равновесную
ветвь q* как поле: конический ствол с сохранением циркуляции, точное
циклострофическое давление и бездивергентный меридиональный поток.
Возвращает поля и численные диагностики.
"""
function evaluate_si_conical_master(cfg::SiConfig)
    (cfg.nr < 3 || cfg.nz < 3) &&
        error("SI solver requires at least 3x3 grid nodes")
    r_1d = linspace(0.0, cfg.domain_radius_m, cfg.nr)
    z_1d = linspace(0.0, cfg.z_top_m, cfg.nz)
    nr, nz = cfg.nr, cfg.nz
    # meshgrid(r_1d, z_1d) with shape (nr, nz): R[i, j] = r_1d[i], Z[i, j] = z_1d[j]
    R = repeat(reshape(r_1d, :, 1), 1, nz)
    Z = repeat(reshape(z_1d, 1, :), nr, 1)
    cone = si_conical_state(R, Z, cfg)
    r_funnel = si_condensation_funnel_radius(z_1d, cfg)

    dp_dr_num = npgradient_axis(cone["delta_p"], r_1d[2] - r_1d[1], 1)
    cyclo_sum = 0.0
    cyclo_n = 0
    for j in 1:nz, i in 3:nr-2
        cyclo_sum += (dp_dr_num[i, j] - cone["dp_dr_analytic"][i, j])^2
        cyclo_n += 1
    end
    cyclo_rms = sqrt(cyclo_sum / max(cyclo_n, 1))

    dr = r_1d[2] - r_1d[1]
    # zeta_num at z = 0 (j = 1): one-cell slope between r nodes 1 and 2
    zeta_num_z0 = (cone["u_theta"][2, 1] - cone["u_theta"][1, 1]) / dr * 2.0
    zeta_exact_z0 = si_zeta_axis_exact([0.0], cfg)[1]

    du_r_dr = npgradient_axis(cone["u_r"], dr, 1)
    du_z_dz = npgradient_axis(cone["u_z"], z_1d[2] - z_1d[1], 2)
    div_sum = 0.0
    div_n = 0
    for j in 1:nz, i in 2:nr-1
        div = du_r_dr[i, j] + cone["u_r"][i, j] / max(R[i, j], 1e-12) + du_z_dz[i, j]
        div_sum += div^2
        div_n += 1
    end
    div_rms = sqrt(div_sum / max(div_n, 1))

    metrics = Dict{String,Any}(
        "cone_mode" => cfg.cone_mode,
        "grid" => Any[cfg.nr, cfg.nz],
        "r_c_ground_m" => Float64(cone["r_c"][1, 1]),
        "r_c_top_m" => Float64(cone["r_c"][1, end]),
        "u_theta_max_ms" => maximum(cone["u_theta"]),
        "delta_p_min_pa" => minimum(cone["delta_p"]),
        "r_funnel_max_m" => maximum(r_funnel),
        "r_funnel_top_m" => r_funnel[end],
        "zeta_axis_num_s1" => zeta_num_z0,
        "zeta_axis_exact_sqrt_e_s1" => zeta_exact_z0,
        "zeta_exact_rel_err" => abs(zeta_num_z0 - zeta_exact_z0) /
                                max(zeta_exact_z0, 1e-12),
        "cyclostrophic_residual_pa_per_m" => cyclo_rms,
        "divergence_rms_1_s" => div_rms,
        "gamma_ground_m2_s" => 2.0 * pi * cfg.r0_m * cfg.u_max_ref)
    return Dict{String,Any}("r_1d" => r_1d, "z_1d" => z_1d, "R" => R, "Z" => Z,
                            "cone" => cone, "r_funnel" => r_funnel,
                            "metrics" => metrics)
end

# ---------------------------------------------------------------------------
# 15. Precise numerical verifiers (v3): quad, DOP853, brentq/Newton, eigensolver
# ---------------------------------------------------------------------------

"Precise root of e^x = 1 + 2x by brentq (tolerance 1e-15, machine level).
~RU~ Точный корень e^x = 1 + 2x методом brentq (допуск 1e-15, машинный уровень)."
function burgers_rott_root_brentq()
    return Float64(brentq(x -> exp(x) - 1.0 - 2.0 * x, 1.0, 2.0,
                          xtol=1e-15, rtol=8.9e-16, maxiter=200))
end

"Precise root of e^x = 1 + 2x by Newton iteration to machine epsilon.
~RU~ Точный корень e^x = 1 + 2x итерациями Ньютона до машинной точности."
function burgers_rott_root_newton()
    x = 1.1
    eps_f = eps(Float64)
    for _ in 1:100
        f = exp(x) - 1.0 - 2.0 * x
        step = f / (exp(x) - 2.0)
        x -= step
        if abs(step) < 4.0 * eps_f * max(1.0, abs(x))
            break
        end
    end
    return x
end

"<chi> by adaptive Gauss-Kronrod quadrature (epsabs = epsrel = 1e-12).
~RU~ <chi> адаптивной квадратурой Гаусса-Кронрода (epsabs = epsrel = 1e-12)."
function chirality_mean_quad(p::CorkscrewParams)
    integral, err = quad(z -> chirality([z], p)[1], 0.0, p.H;
                         epsabs=1e-12, epsrel=1e-12, limit=500)
    return integral / p.H, Float64(err)
end

"Helical axis length by adaptive Gauss-Kronrod quadrature.
~RU~ Длина винтовой оси адаптивной квадратурой Гаусса-Кронрода."
function helix_length_gauss(p::CorkscrewParams)
    ta = tan_alpha(p)
    kh = helix_wavenumber(p)
    integral, err = quad(z -> sqrt(1.0 + ta * ta * (1.0 + (kh * z)^2)),
                         0.0, p.H; epsabs=1e-12, epsrel=1e-12, limit=500)
    return Float64(integral), Float64(err)
end

"Mean corkscrew pumping <w_cs> by adaptive Gauss-Kronrod quadrature.
~RU~ Средняя накачка штопора <w_cs> адаптивной квадратурой Гаусса-Кронрода."
function pumping_mean_quad(p::CorkscrewParams)
    integral, err = quad(z -> pumping_velocity([z], p)[1], 0.0, p.H;
                         epsabs=1e-12, epsrel=1e-12, limit=500)
    return integral / p.H, Float64(err)
end

"""
    core_diffusion_ode_check(p, t_end=600)

Integration of the exact core-diffusion ODE d(R_c^2)/dt = 4 nu. The
closed Navier-Stokes law R_c^2 = R_c0^2 + 4 nu t is reproduced by the
RK4 solver with dense output at rtol = atol = 1e-13.

~RU~
Интегрирование точного ОДУ диффузии ядра d(R_c^2)/dt = 4 nu. Замкнутый
закон Навье-Стокса R_c^2 = R_c0^2 + 4 nu t воспроизводится солвером RK4
с плотным выходом при rtol = atol = 1e-13.
"""
function core_diffusion_ode_check(p::CorkscrewParams, t_end::Float64=600.0)
    sol = solve_ivp((t, y) -> [4.0 * p.nu], (0.0, t_end), [p.R1^2];
                    method="DOP853", rtol=1e-13, atol=1e-16, dense_output=true)
    t_probe = linspace(0.0, t_end, 21)
    row = sol(t_probe)
    rc_num = sqrt.(max.(row[1], 0.0))
    rc_exact = sqrt.(p.R1^2 .+ 4.0 * p.nu .* t_probe)
    err = maximum(abs.(rc_num .- rc_exact))
    return Dict{String,Any}("solver" => "RK4 (dense)",
                            "max_abs_error_m" => err,
                            "ok" => (err < 1e-9), "t_end_s" => t_end)
end

"""
    wobble_phase_ode_check(p)

Integration of the helical phase dpsi/dt = -Omega_p over one wobble.
After exactly one wobble period T_w = 2 pi / Omega_p the phase must have
advanced by -2 pi (the screw completes one turn); the ODE is integrated
numerically and compared with the exact 2 pi.

~RU~
Интегрирование винтовой фазы dpsi/dt = -Omega_p за один виляющий период.
Ровно через один период T_w = 2 pi / Omega_p фаза должна уйти на -2 pi
(винт делает один оборот); ОДУ интегрируется численно и сравнивается
с точным 2 pi.
"""
function wobble_phase_ode_check(p::CorkscrewParams)
    omega_p = precession_omega(p)
    t_end = TWO_PI / omega_p
    sol = solve_ivp((t, y) -> [-omega_p], (0.0, t_end), [0.0];
                    method="DOP853", rtol=1e-13, atol=1e-16)
    err = abs(sol([t_end])[1][1] + TWO_PI)
    return Dict{String,Any}("solver" => "RK4 (dense)", "t_end_s" => t_end,
                            "phase_advance_minus_2pi_error" => err,
                            "ok" => (err < 1e-9))
end

"""
    modal_growth_eigensolver_check(data_dir=nothing)

Eigensolver of the linear modal operator -- a FALSIFIABLE check. Three
independent legs:

  1. diagonal baseline -- eigvalsh reproduces the closed rates sigma_m
     of the analytic defaults (sanity leg);
  2. non-diagonal probe -- a 2x2 symmetric coupled-mode matrix whose
     eigenvalues are known analytically, lambda+- = (a+b)/2 +-
     sqrt(((a-b)/2)^2 + c^2); the coupling is the protocol's ring_to_m2
     value, so a broken eigensolver or a wrong formula fails here;
  3. protocol cross-check -- the closed rates rebuilt from the committed
     ``vortex_core.json`` control parameters must reproduce the
     protocol's committed growth_rates (corrupting either side fails).

~RU~
Eigensolver линейного модального оператора -- ПРОВЕРЯЕМАЯ проверка. Три
независимые ветви: диагональная базовая (санити), недиагональный
пробник 2x2 с аналитически известными собственными значениями и
перекрёстная сверка с зафиксированными скоростями протокола
vortex_core.json.
"""
function modal_growth_eigensolver_check(data_dir=nothing)
    base_dir = data_dir === nothing ? default_data_dir() : data_dir
    base = Dict{String,Any}("base_growth" => 0.16, "viscosity" => 0.012,
                            "axial_wavenumber" => 1.0, "ring_damping" => 0.02,
                            "helix_damping" => 0.03, "needle_damping" => 0.0,
                            "ring_to_m2" => 0.0, "helix_to_m1" => 0.0,
                            "azimuthal_fastener_damping" => 0.01)
    m_modes = collect(0:5)
    closed = [modal_growth_rate(m, base["base_growth"], base["viscosity"],
                                base["axial_wavenumber"],
                                base["needle_damping"] +
                                base["ring_damping"] * (m == 0) +
                                base["helix_damping"] * (m == 1) +
                                base["azimuthal_fastener_damping"] * (m >= 2),
                                base["ring_to_m2"] * (m == 2) +
                                base["helix_to_m1"] * (m == 1))
              for m in m_modes]
    matrix = [i == j ? closed[i] : 0.0 for i in 1:length(closed), j in 1:length(closed)]
    eigvals = jacobi_eigvalsh(matrix)
    eig_err = maximum(abs.(sort(eigvals) .- sort(closed)))

    # (2) non-diagonal probe: coupled pair with analytically known spectrum
    coupling = 0.03  # the ring_to_m2 coupling of the committed protocol
    sig_a, sig_b = closed[2], closed[3]
    probe_matrix = [sig_a coupling; coupling sig_b]
    probe_num = jacobi_eigvalsh(probe_matrix)
    mean_ab = 0.5 * (sig_a + sig_b)
    root = sqrt(((sig_a - sig_b) / 2.0)^2 + coupling * coupling)
    probe_exact = [mean_ab - root, mean_ab + root]
    probe_err = maximum(abs.(probe_num .- probe_exact))

    # (3) protocol cross-check (falsifiable against the committed anchors)
    protocol_err = nothing
    try
        vc = _load_json(joinpath(base_dir, "vortex_core.json"))
        scen = vc["scenarios"]["control"]
        prm = scen["parameters"]
        errs = Float64[]
        for (m_str, rate) in scen["growth_rates"]
            m = parse(Int, m_str)
            expect = modal_growth_rate(m, Float64(prm["base_growth"]),
                                       Float64(prm["viscosity"]),
                                       Float64(prm["axial_wavenumber"]),
                                       Float64(prm["needle_damping"]) +
                                       Float64(prm["ring_damping"]) * (m_str == "0") +
                                       Float64(prm["helix_damping"]) * (m_str == "1") +
                                       Float64(prm["azimuthal_fastener_damping"]) * (m >= 2),
                                       Float64(prm["ring_to_m2"]) * (m_str == "2") +
                                       Float64(prm["helix_to_m1"]) * (m_str == "1"))
            push!(errs, abs(expect - Float64(rate)))
        end
        protocol_err = isempty(errs) ? nothing : maximum(errs)
    catch
        protocol_err = nothing  # standalone use without the committed anchors
    end

    ok = (eig_err == 0.0) && (probe_err < 1e-12) &&
         (protocol_err === nothing || protocol_err < 1e-12)
    return Dict{String,Any}("modes" => m_modes, "closed_rates_1_s" => closed,
                            "eig_abs_error" => eig_err,
                            "probe_abs_error" => probe_err,
                            "coupling_1_s" => coupling,
                            "protocol_abs_error" => protocol_err,
                            "ok" => ok)
end

"""
    precise_solver_verification(p, cfg; z_points=100001, helix_quad_n=2000001)

The precise-solver verification of the master equation (v3). Every
analytic identity of the corkscrew closure is re-derived by an
independent high-precision numerical method. All checks are expected at
solver-accuracy level; this is the 'more precise solver' branch of the
unified task.

~RU~
Проверка точными решателями (v3). Каждое аналитическое тождество
штопорного замыкания выводится заново независимым высокоточным численным
методом; это ветвь \"более точного решателя\" единой задачи.
"""
function precise_solver_verification(p::CorkscrewParams, cfg::SiConfig;
                                     z_points::Int=100_001,
                                     helix_quad_n::Int=2_000_001)
    checks = Dict{String,Any}[]

    function add(letter, identity, solver, actual, expected=0.0;
                 tol=1e-9, note="")
        err = abs(Float64(actual) - Float64(expected))
        push!(checks, Dict{String,Any}(
            "letter" => letter, "identity" => identity, "solver" => solver,
            "expected" => Float64(expected), "actual" => Float64(actual),
            "abs_error" => err, "ok" => (err < tol), "note" => note))
    end

    # (P1) Burgers-Rott root: brentq vs the bisection constant of the analytic layer
    x_brent = burgers_rott_root_brentq()
    add("NS", "x*: e^x = 1+2x (brentq = analytic bisection constant)",
        "stdlib brentq xtol=1e-15", x_brent, BURGERS_ROTT_X; tol=1e-12,
        note=@sprintf("r_peak/R_c = %.12f", sqrt(x_brent)))

    # (P2) Burgers-Rott root: Newton to machine epsilon
    x_newton = burgers_rott_root_newton()
    add("NS", "x*: e^x = 1+2x (Newton to machine epsilon)",
        "Newton with e^x-2 derivative", x_newton, BURGERS_ROTT_X; tol=1e-12,
        note=@sprintf("residual e^x-1-2x = %.3e",
                      exp(x_newton) - 1.0 - 2.0 * x_newton))

    # (P3) <chi> = ln(5)/4 by Gauss-Kronrod
    chi_q, chi_err_est = chirality_mean_quad(p)
    add("H", "<chi> = ln(5)/4 (adaptive GL, epsabs=1e-14)",
        "adaptive Gauss-Legendre quad", chi_q, mean_chirality(p); tol=1e-12,
        note=@sprintf("quad error estimate %.2e", chi_err_est))

    # (P4) helix length by Gauss-Kronrod
    lh_q, lh_err_est = helix_length_gauss(p)
    add("T2", "L_helix: Gauss-Kronrod = closed asinh form",
        "adaptive Gauss-Legendre quad", lh_q, helix_length(p); tol=1e-9,
        note=@sprintf("quad error estimate %.2e", lh_err_est))

    # (P5) mean pumping: Gauss-Kronrod vs the Richardson-extrapolated trapezoid.
    n_fine = max(Int(helix_quad_n), 100001)
    zz_f = linspace(0.0, p.H, n_fine)
    zz_c = linspace(0.0, p.H, n_fine ÷ 2 + 1)
    trap_f = trapz(pumping_velocity(zz_f, p), zz_f) / p.H
    trap_c = trapz(pumping_velocity(zz_c, p), zz_c) / p.H
    richardson = (4.0 * trap_f - trap_c) / 3.0
    w_quad, w_err_est = pumping_mean_quad(p)
    add("H", "<w_cs>: Gauss-Kronrod = Richardson trapezoid (N, N/2)",
        "trapz N=$n_fine+Richardson", w_quad, richardson; tol=1e-9,
        note=@sprintf("quad error estimate %.2e; plain trapz deviates by %.2e (expected discretization)",
                      w_err_est, abs(w_quad - trap_f)))

    # (P6) core diffusion ODE (DOP853)
    ode_core = core_diffusion_ode_check(p)
    push!(checks, Dict{String,Any}(
        "letter" => "NS", "identity" => "R_c^2(t) = R_c0^2 + 4 nu t (solve_ivp vs exact)",
        "solver" => ode_core["solver"], "expected" => 0.0,
        "actual" => ode_core["max_abs_error_m"],
        "abs_error" => ode_core["max_abs_error_m"],
        "ok" => ode_core["ok"],
        "note" => @sprintf("t in [0, %.0f] s", ode_core["t_end_s"])))

    # (P7) wobble phase ODE (DOP853): one turn per wobble period
    ode_phase = wobble_phase_ode_check(p)
    push!(checks, Dict{String,Any}(
        "letter" => "W", "identity" => "psi(T_w) = -2 pi (one screw turn per wobble)",
        "solver" => ode_phase["solver"], "expected" => 0.0,
        "actual" => ode_phase["phase_advance_minus_2pi_error"],
        "abs_error" => ode_phase["phase_advance_minus_2pi_error"],
        "ok" => ode_phase["ok"],
        "note" => @sprintf("T_w = %.4f s", ode_phase["t_end_s"])))

    # (P8) modal eigensolver: diagonal baseline + non-diagonal 2x2 probe +
    #      committed-protocol cross-check
    eig = modal_growth_eigensolver_check()
    eig_note = "m = 0..5 modal operator; probe coupling 0.03"
    if get(eig, "protocol_abs_error", nothing) !== nothing
        eig_note *= @sprintf("; protocol cross-check err %.2e",
                             Float64(eig["protocol_abs_error"]))
    end
    eig_total = eig["eig_abs_error"] + eig["probe_abs_error"] +
                (eig["protocol_abs_error"] === nothing ? 0.0 : Float64(eig["protocol_abs_error"]))
    push!(checks, Dict{String,Any}(
        "letter" => "S_core",
        "identity" => "sigma_m: eigvalsh(diag A) = closed rates; eigvalsh(2x2 coupled) = analytic lambda+-; closed = committed protocol",
        "solver" => "julia jacobi_eigvalsh", "expected" => 0.0,
        "actual" => eig_total, "abs_error" => eig_total,
        "ok" => eig["ok"], "note" => eig_note))

    # (P9) SI grid solver: cyclostrophic residual and 2nd-order grid convergence.
    si = evaluate_si_conical_master(cfg)
    m = si["metrics"]
    cfg_fine = SiConfig(rho_s=cfg.rho_s, u_max_ref=cfg.u_max_ref,
                        delta_lcl_pa=cfg.delta_lcl_pa, cone_mode=cfg.cone_mode,
                        r0_m=cfg.r0_m, alpha_c=cfg.alpha_c, z_top_m=cfg.z_top_m,
                        z_trans_m=cfg.z_trans_m,
                        conserve_circulation=cfg.conserve_circulation,
                        w_up_peak_ms=cfg.w_up_peak_ms,
                        domain_radius_m=cfg.domain_radius_m,
                        nr=cfg.nr * 2, nz=cfg.nz)
    si_fine = evaluate_si_conical_master(cfg_fine)
    res_coarse = m["cyclostrophic_residual_pa_per_m"]
    res_fine = si_fine["metrics"]["cyclostrophic_residual_pa_per_m"]
    conv = res_coarse / max(res_fine, 1e-15)
    push!(checks, Dict{String,Any}(
        "letter" => "q*",
        "identity" => "cyclostrophic residual converges at 2nd order (resid(dr)/resid(dr/2) = 4)",
        "solver" => "SI (r,z) grid $(cfg.nr)x$(cfg.nz) -> $(cfg.nr*2)x$(cfg.nz)",
        "expected" => 4.0, "actual" => conv,
        "abs_error" => abs(conv - 4.0),
        "ok" => (2.5 < conv < 6.0 && res_coarse < 1.0),
        "note" => @sprintf("RMS residual %.3e -> %.3e Pa/m; div u RMS %.2e 1/s",
                           res_coarse, res_fine, m["divergence_rms_1_s"])))

    # (P10) SI grid solver: near-axis vorticity and its grid convergence.
    err_coarse = m["zeta_exact_rel_err"]
    err_fine = si_fine["metrics"]["zeta_exact_rel_err"]
    conv2 = err_coarse / max(err_fine, 1e-15)
    push!(checks, Dict{String,Any}(
        "letter" => "zeta(0)",
        "identity" => "zeta(0) grid slope converges at 2nd order (err(dr)/err(dr/2) = 4)",
        "solver" => "SI (r,z) grid $(cfg.nr)x$(cfg.nz) -> $(cfg.nr*2)x$(cfg.nz)",
        "expected" => 4.0, "actual" => conv2,
        "abs_error" => abs(conv2 - 4.0),
        "ok" => (2.5 < conv2 < 6.0 && err_fine < 0.004),
        "note" => @sprintf("rel error %.3e -> %.3e; refine the grid via the scaling console (--scale si_grid_nr=N)",
                           err_coarse, err_fine)))

    return Dict{String,Any}("checks" => checks,
                            "all_ok" => all(c["ok"] for c in checks),
                            "n_checks" => length(checks),
                            "solvers" => Dict{String,Any}(
                                "quadrature" => "stdlib adaptive Gauss-Legendre (10-node panels)",
                                "ode" => "stdlib fixed-step RK4 with dense output (exact for constant RHS)",
                                "root" => "stdlib brentq (xtol=1e-15) + Newton",
                                "eigen" => "stdlib cyclic Jacobi eigvalsh",
                                "field" => "SI (r, z) conical solver (np.gradient residual)"),
                            "si_metrics" => m)
end

# ---------------------------------------------------------------------------
# 16. Scaling console (v3): any parameter up to infinity
# ---------------------------------------------------------------------------
# One registry of every scalable knob of the unified task. There are NO upper
# bounds: the user may raise the grid, the quadrature resolution, the scene
# segments and every other knob to any value the hardware tolerates. The cost
# model only warns -- it never caps.

# label, kind, default, cost (bytes)
const SCALABLE_FIELDS = Dict{String,Dict{String,Any}}(
    "si_grid_nr" => Dict{String,Any}("label" => "SI solver radial nodes nr",
                                     "kind" => :int, "default" => 80,
                                     "cost" => v -> Float64(v) * 64 * 8 * 10),
    "si_grid_nz" => Dict{String,Any}("label" => "SI solver vertical nodes nz",
                                     "kind" => :int, "default" => 64,
                                     "cost" => v -> 80 * Float64(v) * 8 * 10),
    "si_radius_m" => Dict{String,Any}("label" => "SI domain radius (m)",
                                      "kind" => :float, "default" => 350.0,
                                      "cost" => v -> 80 * 64 * 8 * 10),
    "z_stations" => Dict{String,Any}("label" => "corkscrew z-resolution (points)",
                                     "kind" => :int, "default" => 100001,
                                     "cost" => v -> Float64(v) * 8 * 6),
    "helix_quad_n" => Dict{String,Any}("label" => "helix quadrature points",
                                       "kind" => :int, "default" => 2000001,
                                       "cost" => v -> Float64(v) * 8 * 3),
    "scene_segs" => Dict{String,Any}("label" => "3D scene angular segments (Sculta segs)",
                                     "kind" => :int, "default" => 64,
                                     "cost" => v -> Float64(v) * 240 * 3 * 8),
    "tube_points" => Dict{String,Any}("label" => "3D helix tube samples",
                                      "kind" => :int, "default" => 240,
                                      "cost" => v -> Float64(v) * 8 * 3),
    "debris_rings" => Dict{String,Any}("label" => "3D debris ring count",
                                       "kind" => :int, "default" => 12,
                                       "cost" => v -> Float64(v) * 2048 * 3 * 8),
    "render_size" => Dict{String,Any}("label" => "3D render size (px)",
                                      "kind" => :int, "default" => 1024,
                                      "cost" => v -> Float64(v) * Float64(v) * 4),
    "reynolds" => Dict{String,Any}("label" => "Reynolds number Re (nu = 1/Re)",
                                   "kind" => :float, "default" => 1000.0,
                                   "cost" => v -> 0),
)

"""
    ScalingProfile

Overrides of the scalable knobs; everything unset keeps its default.
There is deliberately no upper bound: any positive value is accepted and
only the cost model warns. ``scaling_profile_from_pairs`` parses
``name=value`` pairs.

~RU~
Переопределения масштабируемых ручек; всё незаданное остаётся по
умолчанию. Верхних пределов нет: принимается любое положительное
значение, модель стоимости только предупреждает.
"""
Base.@kwdef struct ScalingProfile
    overrides::Dict{String,Any} = Dict{String,Any}()
end

function scaling_profile_init!(prof::ScalingProfile)
    for (name, value) in collect(prof.overrides)
        if !haskey(SCALABLE_FIELDS, name)
            error("unknown scalable field: $name")
        end
        spec = SCALABLE_FIELDS[name]
        if spec["kind"] === :int
            if value isa Integer
                prof.overrides[name] = Int(value)
            else
                s = String(value)
                prof.overrides[name] = try
                    parse(Int, s)
                catch
                    Int(parse(Float64, s))
                end
            end
        else
            prof.overrides[name] = value isa Real ? Float64(value) :
                                   parse(Float64, String(value))
        end
    end
    return prof
end

scaling_profile_get(prof::ScalingProfile, name::AbstractString) =
    get(prof.overrides, String(name), SCALABLE_FIELDS[String(name)]["default"])

function scaling_profile_si_config(prof::ScalingProfile, base::SiConfig)
    return SiConfig(rho_s=base.rho_s, u_max_ref=base.u_max_ref,
                    delta_lcl_pa=base.delta_lcl_pa, cone_mode=base.cone_mode,
                    r0_m=base.r0_m, alpha_c=base.alpha_c, z_top_m=base.z_top_m,
                    z_trans_m=base.z_trans_m,
                    conserve_circulation=base.conserve_circulation,
                    w_up_peak_ms=base.w_up_peak_ms,
                    domain_radius_m=Float64(scaling_profile_get(prof, "si_radius_m")),
                    nr=Int(scaling_profile_get(prof, "si_grid_nr")),
                    nz=Int(scaling_profile_get(prof, "si_grid_nz")))
end

function scaling_profile_from_pairs(pairs)
    overrides = Dict{String,Any}()
    for pair in (pairs === nothing ? [] : pairs)
        idx = findfirst('=', pair)
        if idx === nothing
            error("--scale expects name=value, got '$(pair)'")
        end
        overrides[strip(pair[1:idx-1])] = strip(pair[idx+1:end])
    end
    prof = ScalingProfile(overrides=overrides)
    return scaling_profile_init!(prof)
end

function scaling_profile_summary(prof::ScalingProfile)
    lines = String[]
    for name in sort(collect(keys(SCALABLE_FIELDS)))
        val = scaling_profile_get(prof, name)
        push!(lines, @sprintf("  %-14s = %s  (%s)", name,
                              isa(val, String) ? repr(val) :
                              (isa(val, Int) ? string(val) : @sprintf("%s", repr(val))),
                              SCALABLE_FIELDS[name]["label"]))
    end
    return join(lines, "\n")
end

"Human-readable cost estimate for one knob value (warning only, no cap).
~RU~ Читаемая оценка стоимости значения одной ручки (только
предупреждение, без ограничения)."
function scale_cost_estimate(name::AbstractString, value)
    spec = SCALABLE_FIELDS[String(name)]
    bytes_est = Float64(spec["cost"](value))
    mib = bytes_est / (1024.0 * 1024.0)
    mem = mib >= 1024.0 ? @sprintf("%.2f GiB", mib / 1024.0) :
                          @sprintf("%.1f MiB", mib)
    if spec["kind"] === :int && Int(value) <= 0
        return "  ! $name must be a positive integer"
    end
    warn = mib > 4096.0 ? "  [!] > 4 GiB working set -- powerful hardware required" :
           (mib > 512.0 ? "  [!] heavy run -- minutes of compute" : "")
    return "  $name = $(repr(value)) -> ~$mem intermediate buffers$warn"
end

# ---------------------------------------------------------------------------
# 19. Empirical benchmark (v3): model versus observed tornado data
# ---------------------------------------------------------------------------

"""
    empirical_benchmark(data_dir)

Compares the model with the committed observed anchors. Every row is
(quantity, observed anchor, model value, error). The anchors come from
the committed protocols only -- no outside data is invented:
  * Newcastle-Moore 2013-05-20 couplet (pi_antenna.json);
  * tornado_state.json grid run: tangential max, core vorticity,
    circulation at 1 km, pressure deficit;
  * radial_fit.json: the generalized profile Phi(x; alpha, beta) peak.

~RU~
Сравнивает модель с зафиксированными наблюдёнными якорями. Каждая строка
(величина, наблюдённый якорь, модель, ошибка). Якоря -- только из
зафиксированных протоколов, никаких внешних данных.
"""
function empirical_benchmark(data_dir::AbstractString)
    rows = Dict{String,Any}[]

    function row(quantity, observed, model, tol_rel=1e-9, note="")
        obs_f = try; Float64(observed); catch; nothing; end
        mod_f = try; Float64(model); catch; nothing; end
        if obs_f !== nothing && mod_f !== nothing
            abs_err = abs(obs_f - mod_f)
            rel_err = abs_err / max(abs(obs_f), 1e-12)
            ok = rel_err < tol_rel
            push!(rows, Dict{String,Any}("quantity" => quantity,
                                         "observed" => obs_f, "model" => mod_f,
                                         "abs_error" => abs_err,
                                         "rel_error" => rel_err, "ok" => ok,
                                         "note" => note))
        else
            push!(rows, Dict{String,Any}("quantity" => quantity,
                                         "observed" => observed, "model" => model,
                                         "abs_error" => nothing,
                                         "rel_error" => nothing, "ok" => true,
                                         "note" => note))
        end
    end

    pi = _load_json(joinpath(data_dir, "pi_antenna.json"))
    anchors = pi["anchors"]
    separation = Float64(anchors["couplet_separation_m"])
    inbound = Float64(anchors["couplet_inbound_ms"])
    outbound = Float64(anchors["couplet_outbound_ms"])
    shear_anchor = Float64(anchors["azimuthal_shear_s"])

    rc_model = separation / 2.0
    v_model = (abs(inbound) + abs(outbound)) / 2.0
    row("Moore couplet core radius R_c (m)", RC_MOORE, rc_model, 1e-12,
        "observed separation/2 vs committed constant")
    row("Moore couplet peak wind V (m/s)", V_MOORE, v_model, 1e-12,
        "observed mean |inbound|, |outbound| vs committed constant")
    row("Moore couplet azimuthal shear V/R_c (1/s)", shear_anchor,
        SHEAR_S_THETA, 1e-12, "radar anchor vs model ratio")

    ts = _load_json(joinpath(data_dir, "tornado_state.json"))
    u_max = Float64(ts["design"]["u_max_ms"])
    rc_grid = Float64(ts["design"]["core_radius_m"])
    row("tornado_state tangential max (m/s)",
        Float64(ts["vortex_metrics"]["tangential_max_ms"]), u_max, 1e-3,
        "grid run vs design u_max")
    row("tornado_state core vorticity zeta(0) (1/s)",
        Float64(ts["vortex_metrics"]["core_vorticity_identity_s1"]),
        design_core_vorticity(u_max, rc_grid), 1e-6, "exact 2 sqrt(e) u/rc")
    row("tornado_state circulation at 1 km (m^2/s)",
        Float64(ts["vortex_metrics"]["circulation_1km_m2_s"]),
        design_circulation(1000.0, u_max, rc_grid), 1e-9, "Stokes Gamma(R)")
    row("tornado_state pressure deficit (Pa)",
        Float64(ts["vortex_metrics"]["pressure_deficit_identity_pa"]),
        design_pressure_deficit([0.0], 1.1104, u_max, rc_grid)[1], 1e-3,
        "cyclostrophic identity at the OUN 72357 sounding density 1.1104 kg/m^3")
    rho_s_implied = abs(Float64(ts["vortex_metrics"]["pressure_deficit_identity_pa"])) /
                    (0.5 * ℯ * u_max^2)
    row("sounding surface density rho_s (kg/m^3)", rho_s_implied, 1.1104, 0.05,
        "implied by the protocol; OUN 72357 12 UTC")

    rf = _load_json(joinpath(data_dir, "radial_fit.json"))
    fit = get(rf, "fit", rf)
    alpha = Float64(get(fit, "alpha", 2.0))
    beta = Float64(get(fit, "beta", 0.31728728824679164))
    v_m = Float64(get(fit, "V_m_ms", 19.146653564086556))
    r_m = Float64(get(fit, "R_m_m", 100.0))
    r_grid = linspace(0.02 * r_m, 3.0 * r_m, 40001)
    prof = generalized_profile(r_grid, v_m, r_m, alpha, beta)
    row("radial_fit peak wind (m/s)", v_m, prof[argmax(prof)], 1e-6,
        "observed radar fit V_m vs Phi peak")
    row("radial_fit peak radius (m)", r_m, r_grid[argmax(prof)], 1e-3,
        "argmax of Phi on the scan grid")

    vc = _load_json(joinpath(data_dir, "vortex_core.json"))
    scen = vc["scenarios"]["control"]
    prm = scen["parameters"]
    worst = 0.0
    for (m_str, rate) in scen["growth_rates"]
        m = parse(Int, m_str)
        expect = modal_growth_rate(m, Float64(prm["base_growth"]),
                                   Float64(prm["viscosity"]),
                                   Float64(prm["axial_wavenumber"]),
                                   Float64(prm["needle_damping"]) +
                                   Float64(prm["ring_damping"]) * (m_str == "0") +
                                   Float64(prm["helix_damping"]) * (m_str == "1") +
                                   Float64(prm["azimuthal_fastener_damping"]) * (m >= 2),
                                   Float64(prm["ring_to_m2"]) * (m_str == "2") +
                                   Float64(prm["helix_to_m1"]) * (m_str == "1"))
        worst = max(worst, abs(expect - Float64(rate)))
    end
    row("vortex_core modal rates sigma_m (1/s)", worst, 0.0, 1e-12,
        "max |closed form - committed rate| over m = 0..5")

    ok_all = all(r["ok"] for r in rows)
    return Dict{String,Any}("title" => "Empirical benchmark: model vs observed anchors",
                            "anchors_dir" => string(data_dir), "rows" => rows,
                            "all_ok" => ok_all)
end

"Print the benchmark table (Python print_benchmark contract).
~RU~ Печать таблицы бенчмарка (контракт print_benchmark из Python)."
function print_benchmark(bench)
    println()
    println("=== $(bench["title"]) ===")
    @printf("%-46s %16s %16s %10s\n", "quantity", "observed", "model", "rel err")
    for r in bench["rows"]
        obs = r["observed"] isa AbstractString ? r["observed"] :
              @sprintf("%.6g", Float64(r["observed"]))
        mod = r["model"] isa AbstractString ? r["model"] :
              @sprintf("%.6g", Float64(r["model"]))
        rel = r["rel_error"] === nothing ? "n/a" :
              @sprintf("%.2e", Float64(r["rel_error"]))
        flag = r["ok"] ? "OK " : "!"
        @printf(" %s %-44s %16s %16s %10s\n", flag, r["quantity"], obs, mod, rel)
    end
    println("benchmark: $(bench["all_ok"] ? "ALL OK" : "MISMATCHES FOUND") " *
            "($(length(bench["rows"])) rows)")
end

# ---------------------------------------------------------------------------
# 20. Unified task (v3): the whole master equation verified in one run
# ---------------------------------------------------------------------------

"""
    unified_task(data_dir, prof, k; write_report=false, out_dir=nothing)

One unified task: the whole master equation, verified end to end.
Branches composed into a single coupled run (one physics, one task):
  1. corkscrew identities (letters T2, W, K, H) -- closed forms;
  2. master-operator letter verification against the committed anchors;
  3. precise-solver verification (quad, RK4, brentq/Newton, eigensolver);
  4. the dimensional SI (r, z) field solver of the balanced branch q*;
  5. the empirical benchmark against the observed anchors.

~RU~
Одна единая задача: всё мастер-уравнение, проверенное от начала до
конца. Ветви, собранные в один связанный прогон (одна физика, одна
задача): 1) штопорные тождества (буквы T2, W, K, H) -- замкнутые формы;
2) проверка букв мастер-оператора по зафиксированным якорям; 3) проверка
точными решателями; 4) размерный SI (r, z) солвер равновесной ветви q*;
5) эмпирический бенчмарк по наблюдённым якорям.
"""
function unified_task(data_dir::AbstractString,
                      prof::ScalingProfile=ScalingProfile(),
                      k::ControlVector=ControlVector();
                      write_report::Bool=false, out_dir=nothing)
    p = CorkscrewParams()
    cfg = scaling_profile_si_config(prof, SiConfig())

    println("UNIFIED TASK: the whole master equation in one coupled run")
    println(@sprintf("  scaling: si grid %dx%d, z-stations %d, helix quadrature %d",
                     cfg.nr, cfg.nz, Int(scaling_profile_get(prof, "z_stations")),
                     Int(scaling_profile_get(prof, "helix_quad_n"))))

    report = Dict{String,Any}("task" => "unified_master_equation_verification",
                              "control_vector" => control_vector_as_dict(k))

    println("\n[1/5] corkscrew identities (letters T2, W, K, H) ...")
    cork = build_protocol(p)
    v = cork["verification"]
    println("  all_ok = $(v["all_ok"]) ($(v["n_checks"]) identities)")
    report["corkscrew"] = Dict{String,Any}("all_ok" => v["all_ok"],
                                           "n_checks" => v["n_checks"])

    println("[2/5] master-operator letters vs committed anchors ...")
    letters = master_verification(data_dir)
    println("  all_ok = $(letters["all_ok"]) ($(length(letters["checks"])) letters)")
    report["letters"] = Dict{String,Any}("all_ok" => letters["all_ok"],
                                         "n_checks" => length(letters["checks"]))

    println("[3/5] precise solvers (quad, DOP853, brentq/Newton, eigensolver) ...")
    precise = precise_solver_verification(p, cfg;
                                          z_points=Int(scaling_profile_get(prof, "z_stations")),
                                          helix_quad_n=Int(scaling_profile_get(prof, "helix_quad_n")))
    println("  all_ok = $(precise["all_ok"]) ($(precise["n_checks"]) solver checks)")
    for c in precise["checks"]
        flag = c["ok"] ? "OK " : "FAIL"
        @printf("    [%s] %-7s %-58s err=%.3e  (%s)\n", flag, c["letter"],
                c["identity"][1:min(end, 58)], Float64(c["abs_error"]), c["solver"])
    end
    report["precise_solvers"] = Dict{String,Any}(
        "all_ok" => precise["all_ok"], "n_checks" => precise["n_checks"],
        "solvers" => precise["solvers"], "si_metrics" => precise["si_metrics"])

    println("[4/5] SI (r, z) field solver -- condensation funnel and residuals ...")
    m = precise["si_metrics"]
    @printf("  cyclostrophic residual = %.3e Pa/m; div u RMS = %.2e 1/s\n",
            m["cyclostrophic_residual_pa_per_m"], m["divergence_rms_1_s"])
    @printf("  u_theta max = %.3f m/s; R_funnel max = %.3f m; Delta p min = %.1f Pa\n",
            m["u_theta_max_ms"], m["r_funnel_max_m"], m["delta_p_min_pa"])
    report["si_field"] = m

    println("[5/5] empirical benchmark vs observed anchors ...")
    bench = empirical_benchmark(data_dir)
    print_benchmark(bench)
    report["empirical_benchmark"] = bench

    all_ok = (v["all_ok"] && letters["all_ok"] && precise["all_ok"] && bench["all_ok"])
    report["all_ok"] = all_ok
    println("\nUNIFIED TASK RESULT: $(all_ok ? "ALL OK" : "FAILURES PRESENT") " *
            "($(v["n_checks"]) + $(length(letters["checks"])) + $(precise["n_checks"]) + " *
            "$(length(bench["rows"])) checks)")
    if write_report
        out = out_dir === nothing ? joinpath(pwd(), "out") : out_dir
        mkpath(out)
        path = joinpath(out, "unified_task_report.json")
        open(path, "w") do fh
            write(fh, jsonwrite(report; indent=1))
        end
        println("report: $path")
    end
    return report
end

# ---------------------------------------------------------------------------
# 22. Entry helpers: the guarded anchor writer and the legacy run
# ---------------------------------------------------------------------------

"Read one line from stdin (\"\" on EOF); noninteractive-safe.
~RU~ Прочитать строку из stdin (\"\" на EOF); безопасно без интерактива."
function _ask(prompt::AbstractString, default::AbstractString="")
    print(prompt)
    flush(stdout)
    raw = try
        strip(readline(stdin))
    catch
        ""
    end
    return isempty(raw) ? default : raw
end

"Write one committed anchor artifact with an explicit-consent guard.
Reruns reproduce the committed protocols byte-identically, so a rewrite
with identical content stays silent (the legacy contract). When the newly
generated content DIFFERS from what is on disk, the overwrite is no
longer silent: on a TTY it asks for confirmation; in automation it is
skipped with a loud warning unless ``force`` was passed.

~RU~
Записать один якорный артефакт с защитой от тихой перезаписи. Повторный
прогон воспроизводит протоколы байт-в-байт и пишет их молча; если
содержимое ОТЛИЧАЕТСЯ от файла на диске, перезапись спрашивает
подтверждение на TTY, а без TTY пропускается с громким предупреждением --
кроме случая явного флага force."
function _write_anchor(path::AbstractString, text::AbstractString,
                       force::Bool)
    if !isfile(path)
        open(path, "w") do fh
            write(fh, text)
        end
        println("artifact: $path")
        return
    end
    current = read(path, String)
    if current == text
        open(path, "w") do fh
            write(fh, text)
        end
        println("artifact (byte-identical): $path")
        return
    end
    println("[!] $(basename(path)) would CHANGE (committed anchor differs from the " *
            "newly generated content, $(length(current)) -> $(length(text)) bytes)")
    if force
        open(path, "w") do fh
            write(fh, text)
        end
        println("artifact (forced by --write-anchors): $path")
        return
    end
    if stdin isa Base.TTY
        confirm = lowercase(_ask("    overwrite the committed anchor " *
                                 "$(basename(path))? [y/N]: ", ""))
        if confirm == "y"
            open(path, "w") do fh
                write(fh, text)
            end
            println("artifact (confirmed): $path")
            return
        end
        println("    kept the committed anchor: $path")
        return
    end
    println("    SKIPPED (no TTY; pass --write-anchors to allow rewriting " *
            "committed anchors in automation): $path")
end

"""
    _legacy_run(data_dir; write=false, force=false)

The historical CLI behavior: build, verify and (optionally) write.

~RU~
Историческое поведение CLI: собрать, проверить и (опционально) записать.
"""
function _legacy_run(data_dir::AbstractString; write::Bool=false,
                     force::Bool=false)
    p = CorkscrewParams()
    cork = build_protocol(p)
    v = cork["verification"]
    println("corkscrew identities: all_ok = $(v["all_ok"]) ($(v["n_checks"]) identities)")
    for c in v["checks"]
        @printf("  [%s] %-3s %-64s err=%.3e\n", c["ok"] ? "OK" : "FAIL",
                c["letter"], c["identity"][1:min(end, 64)], Float64(c["abs_error"]))
    end
    k = ControlVector()
    art = build_assembly(data_dir, k)
    println(jsonwrite(art["master_equation"]; indent=1))
    println("master operator terms: $(length(art["terms"]))")
    println("letter verification: all_ok = $(art["verification"]["all_ok"])")
    for c in art["verification"]["checks"]
        ae = c["abs_error"]
        err = ae === nothing ? "n/a" : @sprintf("%.3e", Float64(ae))
        @printf("  [%s] %-14s %-52s err=%s\n", c["ok"] ? "OK" : "FAIL",
                c["letter"], c["identity"][1:min(end, 52)], err)
    end
    if write
        _write_anchor(joinpath(data_dir, PROTOCOL_NAME),
                      jsonwrite(cork; indent=1), force)
        _write_anchor(joinpath(data_dir, "master_equation_assembly.json"),
                      jsonwrite(art; indent=1), force)
    end
end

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

# =========================================================================
# SECTION 5. Embedded anchor protocols + the integrity gate.
#
# The seven committed protocols of the repository (lab/data/*.json) are
# embedded verbatim below; the embedded SHA-256 sums are the committed
# values from the repository SHA256SUMS.txt. On the first use the
# protocols are materialized into a private temporary directory and
# every byte is verified against the embedded sum -- a corrupted or
# truncated protocol FAILS loudly instead of passing silently.
#
# ~RU~
# Семь зафиксированных протоколов репозитория (lab/data/*.json) встроены
# дословно; встроенные суммы SHA-256 -- зафиксированные значения из
# SHA256SUMS.txt репозитория. При первом использовании протоколы
# материализуются в приватный временный каталог, и каждый байт сверяется
# со встроенной суммой -- испорченный протокол ГРОМКО падает.
# =========================================================================

const _DATA_JSONS = Dict{String,String}(
    "experiment.json" => raw"""{
  "config": {
    "grid": 16,
    "re": 400.0,
    "rossby": 1.0,
    "rotation": true,
    "theta_deg": 3.5765013143,
    "gain": 0.35,
    "mode": "gyre",
    "kick_every": 2,
    "gate": 0.25,
    "delta": 0.05,
    "dt": 0.025,
    "tornado_seed": 1.0,
    "circulation_scale": 0.035,
    "seed": 424242
  },
  "geometry": {
    "centers": [
      [
        0.614592,
        0.5,
        0.385408
      ],
      [
        0.385408,
        0.5,
        0.614592
      ],
      [
        0.5,
        0.570821,
        0.385408
      ],
      [
        0.5,
        0.429179,
        0.614592
      ]
    ],
    "axes": [
      [
        0.157991,
        0.0,
        0.987441
      ],
      [
        -0.157991,
        0.0,
        0.987441
      ],
      [
        0.0,
        0.157991,
        0.987441
      ],
      [
        0.0,
        -0.157991,
        0.987441
      ]
    ],
    "radii": [
      0.72,
      0.44498447189992424
    ],
    "ratio": 0.6180339887498948,
    "R1_over_R2": 1.618033988749895,
    "R2_over_R1": 0.6180339887498948,
    "monograph_rho": 1.618033988749895,
    "circulations": [
      13.0,
      13.0,
      21.0,
      21.0
    ],
    "phi": 1.618033988749895,
    "parameterization": "r=(R_branch-a)+a*t^2, z=z0+h*t, t=-1,+1; reduced 3-D seed, not a 2-D monograph trajectory",
    "initial_energy": 0.5,
    "circulation_scale": 0.035,
    "tornado_seed": 1.0
  },
  "history": [
    {
      "time": 0.0,
      "step": 0,
      "energy": 0.5,
      "enstrophy": 1.182866670811193,
      "vorticity_max": 12.192083849597735,
      "bkm_integral": 0.0,
      "dissipation": 0.005914333354055965,
      "divergence_max": 1.0292233702121922e-16,
      "gyre_raw_energy_delta": 0.0,
      "gyre_projection_energy_delta": 0.0,
      "gyre_total_energy_delta": 0.0,
      "gyre_cumulative_energy_delta": 0.0,
      "gyre_kick_count": 0,
      "gyre_mean_angle": 0.0,
      "gyre_average_angle": 0.0
    },
    {
      "time": 0.025,
      "step": 1,
      "energy": 0.49979730755676266,
      "enstrophy": 1.181796960261464,
      "vorticity_max": 12.27507486665752,
      "bkm_integral": 0.3058394839531907,
      "dissipation": 0.00590898480130732,
      "divergence_max": 6.300180925657323e-17,
      "gyre_raw_energy_delta": -1.4640692308498515e-07,
      "gyre_projection_energy_delta": -5.508957360544908e-05,
      "gyre_total_energy_delta": -5.523598052853407e-05,
      "gyre_cumulative_energy_delta": -5.523598052853407e-05,
      "gyre_kick_count": 1,
      "gyre_mean_angle": 0.006632742195845334,
      "gyre_average_angle": 0.006632742195845334
    },
    {
      "time": 0.05,
      "step": 2,
      "energy": 0.49964999446039116,
      "enstrophy": 1.1805940837831712,
      "vorticity_max": 12.33528037049278,
      "bkm_integral": 0.6134689244175695,
      "dissipation": 0.0059029704189158564,
      "divergence_max": 5.666641116803533e-17,
      "gyre_raw_energy_delta": 0.0,
      "gyre_projection_energy_delta": 0.0,
      "gyre_total_energy_delta": 0.0,
      "gyre_cumulative_energy_delta": -5.523598052853407e-05,
      "gyre_kick_count": 1,
      "gyre_mean_angle": 0.0,
      "gyre_average_angle": 0.006632742195845334
    },
    {
      "time": 0.07500000000000001,
      "step": 3,
      "energy": 0.4994483511100873,
      "enstrophy": 1.1792177512344333,
      "vorticity_max": 12.356550688561043,
      "bkm_integral": 0.9221168126557424,
      "dissipation": 0.005896088756172166,
      "divergence_max": 5.887981739997064e-17,
      "gyre_raw_energy_delta": -1.4672435555418417e-07,
      "gyre_projection_energy_delta": -5.434445837687596e-05,
      "gyre_total_energy_delta": -5.4491182732430143e-05,
      "gyre_cumulative_energy_delta": -0.00010972716326096421,
      "gyre_kick_count": 2,
      "gyre_mean_angle": 0.006676448478986762,
      "gyre_average_angle": 0.006654595337416048
    },
    {
      "time": 0.1,
      "step": 4,
      "energy": 0.4993013746341006,
      "enstrophy": 1.1776633314139229,
      "vorticity_max": 12.344831665610707,
      "bkm_integral": 1.2308840920828894,
      "dissipation": 0.005888316657069614,
      "divergence_max": 4.761612803410835e-17,
      "gyre_raw_energy_delta": 0.0,
      "gyre_projection_energy_delta": 0.0,
      "gyre_total_energy_delta": 0.0,
      "gyre_cumulative_energy_delta": -0.00010972716326096421,
      "gyre_kick_count": 2,
      "gyre_mean_angle": 0.0,
      "gyre_average_angle": 0.006654595337416048
    },
    {
      "time": 0.125,
      "step": 5,
      "energy": 0.4991019487761742,
      "enstrophy": 1.1761134008937013,
      "vorticity_max": 12.299880015776695,
      "bkm_integral": 1.538942988100232,
      "dissipation": 0.005880567004468507,
      "divergence_max": 6.349493775987237e-17,
      "gyre_raw_energy_delta": -1.4803929820894624e-07,
      "gyre_projection_energy_delta": -5.249858819900144e-05,
      "gyre_total_energy_delta": -5.2646627497210385e-05,
      "gyre_cumulative_energy_delta": -0.0001623737907581746,
      "gyre_kick_count": 3,
      "gyre_mean_angle": 0.006749742411366312,
      "gyre_average_angle": 0.006686311028732804
    },
    {
      "time": 0.15,
      "step": 6,
      "energy": 0.4989553594136448,
      "enstrophy": 1.174394926994555,
      "vorticity_max": 12.212261508111656,
      "bkm_integral": 1.8453447571488364,
      "dissipation": 0.005871974634972775,
      "divergence_max": 4.211274789905539e-17,
      "gyre_raw_energy_delta": 0.0,
      "gyre_projection_energy_delta": 0.0,
      "gyre_total_energy_delta": 0.0,
      "gyre_cumulative_energy_delta": -0.0001623737907581746,
      "gyre_kick_count": 3,
      "gyre_mean_angle": 0.0,
      "gyre_average_angle": 0.006686311028732804
    },
    {
      "time": 0.175,
      "step": 7,
      "energy": 0.49875841980105495,
      "enstrophy": 1.1729705225470055,
      "vorticity_max": 12.098991586892664,
      "bkm_integral": 2.1492354208363906,
      "dissipation": 0.005864852612735028,
      "divergence_max": 5.751328479198905e-17,
      "gyre_raw_energy_delta": -1.520602803117832e-07,
      "gyre_projection_energy_delta": -5.0406500662014686e-05,
      "gyre_total_energy_delta": -5.055856094232647e-05,
      "gyre_cumulative_energy_delta": -0.00021293235170050107,
      "gyre_kick_count": 4,
      "gyre_mean_angle": 0.006861882608543451,
      "gyre_average_angle": 0.0067302039236854655
    },
    {
      "time": 0.19999999999999998,
      "step": 8,
      "energy": 0.4986122063009065,
      "enstrophy": 1.171327165112049,
      "vorticity_max": 11.93572134978381,
      "bkm_integral": 2.4496693325448464,
      "dissipation": 0.005856635825560245,
      "divergence_max": 4.6742982879628244e-17,
      "gyre_raw_energy_delta": 0.0,
      "gyre_projection_energy_delta": 0.0,
      "gyre_total_energy_delta": 0.0,
      "gyre_cumulative_energy_delta": -0.00021293235170050107,
      "gyre_kick_count": 4,
      "gyre_mean_angle": 0.0,
      "gyre_average_angle": 0.0067302039236854655
    },
    {
      "time": 0.22499999999999998,
      "step": 9,
      "energy": 0.49841738650715134,
      "enstrophy": 1.1703597397497418,
      "vorticity_max": 11.792966134371552,
      "bkm_integral": 2.7462779260967887,
      "dissipation": 0.005851798698748709,
      "divergence_max": 5.3238023678260677e-17,
      "gyre_raw_energy_delta": -1.5571950923165545e-07,
      "gyre_projection_energy_delta": -4.8639347816348266e-05,
      "gyre_total_energy_delta": -4.879506732557992e-05,
      "gyre_cumulative_energy_delta": -0.000261727419026081,
      "gyre_kick_count": 5,
      "gyre_mean_angle": 0.006998556311859446,
      "gyre_average_angle": 0.006783874401320261
    },
    {
      "time": 0.24999999999999997,
      "step": 10,
      "energy": 0.49827146702141817,
      "enstrophy": 1.169048225008948,
      "vorticity_max": 11.694315917740525,
      "bkm_integral": 3.03986895174819,
      "dissipation": 0.00584524112504474,
      "divergence_max": 4.719529050453217e-17,
      "gyre_raw_energy_delta": 0.0,
      "gyre_projection_energy_delta": 0.0,
      "gyre_total_energy_delta": 0.0,
      "gyre_cumulative_energy_delta": -0.000261727419026081,
      "gyre_kick_count": 5,
      "gyre_mean_angle": 0.0,
      "gyre_average_angle": 0.006783874401320261
    },
    {
      "time": 0.27499999999999997,
      "step": 11,
      "energy": 0.4980794009370445,
      "enstrophy": 1.1686154914843987,
      "vorticity_max": 11.59213791028222,
      "bkm_integral": 3.330949624598474,
      "dissipation": 0.005843077457421994,
      "divergence_max": 7.892636479810888e-17,
      "gyre_raw_energy_delta": -1.5654878959825425e-07,
      "gyre_projection_energy_delta": -4.612763233141637e-05,
      "gyre_total_energy_delta": -4.628418112101462e-05,
      "gyre_cumulative_energy_delta": -0.0003080116001470956,
      "gyre_kick_count": 6,
      "gyre_mean_angle": 0.007137885455713111,
      "gyre_average_angle": 0.00684287624371907
    },
    {
      "time": 0.3,
      "step": 12,
      "energy": 0.4979336506455795,
      "enstrophy": 1.1678812400793541,
      "vorticity_max": 11.46833984924432,
      "bkm_integral": 3.619205596592556,
      "dissipation": 0.0058394062003967705,
      "divergence_max": 6.613327927116609e-17,
      "gyre_raw_energy_delta": 0.0,
      "gyre_projection_energy_delta": 0.0,
      "gyre_total_energy_delta": 0.0,
      "gyre_cumulative_energy_delta": -0.0003080116001470956,
      "gyre_kick_count": 6,
      "gyre_mean_angle": 0.0,
      "gyre_average_angle": 0.00684287624371907
    },
    {
      "time": 0.325,
      "step": 13,
      "energy": 0.49774491545656124,
      "enstrophy": 1.1680164525726493,
      "vorticity_max": 11.347182031490899,
      "bkm_integral": 3.904399620101746,
      "dissipation": 0.005840082262863247,
      "divergence_max": 7.160645150074696e-17,
      "gyre_raw_energy_delta": -1.5679436354831822e-07,
      "gyre_projection_energy_delta": -4.2885407791570795e-05,
      "gyre_total_energy_delta": -4.3042202155119114e-05,
      "gyre_cumulative_energy_delta": -0.0003510538023022147,
      "gyre_kick_count": 7,
      "gyre_mean_angle": 0.007275946794552584,
      "gyre_average_angle": 0.006904743465266714
    },
    {
      "time": 0.35000000000000003,
      "step": 14,
      "energy": 0.49759917624280703,
      "enstrophy": 1.1680677818745882,
      "vorticity_max": 11.224655924259565,
      "bkm_integral": 4.186547594548627,
      "dissipation": 0.005840338909372941,
      "divergence_max": 4.938042679526068e-17,
      "gyre_raw_energy_delta": 0.0,
      "gyre_projection_energy_delta": 0.0,
      "gyre_total_energy_delta": 0.0,
      "gyre_cumulative_energy_delta": -0.0003510538023022147,
      "gyre_kick_count": 7,
      "gyre_mean_angle": 0.0,
      "gyre_average_angle": 0.006904743465266714
    },
    {
      "time": 0.37500000000000006,
      "step": 15,
      "energy": 0.4974139972378985,
      "enstrophy": 1.1688640630168938,
      "vorticity_max": 11.240374143118713,
      "bkm_integral": 4.467360470390855,
      "dissipation": 0.005844320315084469,
      "divergence_max": 5.986518001313723e-17,
      "gyre_raw_energy_delta": -1.5795315982947145e-07,
      "gyre_projection_energy_delta": -3.923521879978242e-05,
      "gyre_total_energy_delta": -3.9393171959611895e-05,
      "gyre_cumulative_energy_delta": -0.0003904469742618266,
      "gyre_kick_count": 8,
      "gyre_mean_angle": 0.007419288985986289,
      "gyre_average_angle": 0.006969061655356661
    },
    {
      "time": 0.4000000000000001,
      "step": 16,
      "energy": 0.49726807755274166,
      "enstrophy": 1.169853506059328,
      "vorticity_max": 11.257945670006952,
      "bkm_integral": 4.748589468054926,
      "dissipation": 0.00584926753029664,
      "divergence_max": 4.697813338793653e-17,
      "gyre_raw_energy_delta": 0.0,
      "gyre_projection_energy_delta": 0.0,
      "gyre_total_energy_delta": 0.0,
      "gyre_cumulative_energy_delta": -0.0003904469742618266,
      "gyre_kick_count": 8,
      "gyre_mean_angle": 0.0,
      "gyre_average_angle": 0.006969061655356661
    },
    {
      "time": 0.4250000000000001,
      "step": 17,
      "energy": 0.49708603581830885,
      "enstrophy": 1.1714165163787387,
      "vorticity_max": 11.270298891086384,
      "bkm_integral": 5.030192525068593,
      "dissipation": 0.005857082581893693,
      "divergence_max": 6.921527730768706e-17,
      "gyre_raw_energy_delta": -1.6069559477527307e-07,
      "gyre_projection_energy_delta": -3.579433853567737e-05,
      "gyre_total_energy_delta": -3.5955034130452646e-05,
      "gyre_cumulative_energy_delta": -0.00042640200839227926,
      "gyre_kick_count": 9,
      "gyre_mean_angle": 0.00757377167379122,
      "gyre_average_angle": 0.007036251657404945
    },
    {
      "time": 0.4500000000000001,
      "step": 18,
      "energy": 0.4969397174033327,
      "enstrophy": 1.1734311708342955,
      "vorticity_max": 11.2849313456834,
      "bkm_integral": 5.312132903028215,
      "dissipation": 0.005867155854171477,
      "divergence_max": 6.169378693164302e-17,
      "gyre_raw_energy_delta": 0.0,
      "gyre_projection_energy_delta": 0.0,
      "gyre_total_energy_delta": 0.0,
      "gyre_cumulative_energy_delta": -0.00042640200839227926,
      "gyre_kick_count": 9,
      "gyre_mean_angle": 0.0,
      "gyre_average_angle": 0.007036251657404945
    },
    {
      "time": 0.47500000000000014,
      "step": 19,
      "energy": 0.496760101549585,
      "enstrophy": 1.1758099166950655,
      "vorticity_max": 11.294505877294668,
      "bkm_integral": 5.594375868315441,
      "dissipation": 0.005879049583475328,
      "divergence_max": 7.17090043575241e-17,
      "gyre_raw_energy_delta": -1.637703193613227e-07,
      "gyre_projection_energy_delta": -3.283757920180541e-05,
      "gyre_total_energy_delta": -3.3001349521166734e-05,
      "gyre_cumulative_energy_delta": -0.000459403357913446,
      "gyre_kick_count": 10,
      "gyre_mean_angle": 0.007733977625446146,
      "gyre_average_angle": 0.007106024254209064
    },
    {
      "time": 0.5000000000000001,
      "step": 20,
      "energy": 0.4966131538422057,
      "enstrophy": 1.178875201360364,
      "vorticity_max": 11.306352152242468,
      "bkm_integral": 5.876886593684655,
      "dissipation": 0.00589437600680182,
      "divergence_max": 5.432502415437022e-17,
      "gyre_raw_energy_delta": 0.0,
      "gyre_projection_energy_delta": 0.0,
      "gyre_total_energy_delta": 0.0,
      "gyre_cumulative_energy_delta": -0.000459403357913446,
      "gyre_kick_count": 10,
      "gyre_mean_angle": 0.0,
      "gyre_average_angle": 0.007106024254209064
    },
    {
      "time": 0.5250000000000001,
      "step": 21,
      "energy": 0.4964351882280978,
      "enstrophy": 1.1820462742303794,
      "vorticity_max": 11.313579728764694,
      "bkm_integral": 6.159635742197245,
      "dissipation": 0.005910231371151898,
      "divergence_max": 7.623518382825284e-17,
      "gyre_raw_energy_delta": -1.6610881897749508e-07,
      "gyre_projection_energy_delta": -3.042495394373068e-05,
      "gyre_total_energy_delta": -3.0591062762708177e-05,
      "gyre_cumulative_energy_delta": -0.0004899944206761542,
      "gyre_kick_count": 11,
      "gyre_mean_angle": 0.007890012889856399,
      "gyre_average_angle": 0.007177295948358822
    },
    {
      "time": 0.5500000000000002,
      "step": 22,
      "energy": 0.49628738324219085,
      "enstrophy": 1.1861420190683691,
      "vorticity_max": 11.322947031231017,
      "bkm_integral": 6.442592326697191,
      "dissipation": 0.005930710095341846,
      "divergence_max": 5.4147569486376864e-17,
      "gyre_raw_energy_delta": 0.0,
      "gyre_projection_energy_delta": 0.0,
      "gyre_total_energy_delta": 0.0,
      "gyre_cumulative_energy_delta": -0.0004899944206761542,
      "gyre_kick_count": 11,
      "gyre_mean_angle": 0.0,
      "gyre_average_angle": 0.007177295948358822
    },
    {
      "time": 0.5750000000000002,
      "step": 23,
      "energy": 0.49611043035579416,
      "enstrophy": 1.1900473353517251,
      "vorticity_max": 11.328330990983662,
      "bkm_integral": 6.725733301974875,
      "dissipation": 0.005950236676758626,
      "divergence_max": 6.427309747180213e-17,
      "gyre_raw_energy_delta": -1.678696835427651e-07,
      "gyre_projection_energy_delta": -2.8425730580705633e-05,
      "gyre_total_energy_delta": -2.8593600264248398e-05,
      "gyre_cumulative_energy_delta": -0.0005185880209404026,
      "gyre_kick_count": 12,
      "gyre_mean_angle": 0.008039066729277067,
      "gyre_average_angle": 0.007249110180102009
    },
    {
      "time": 0.6000000000000002,
      "step": 24,
      "energy": 0.49596155090567484,
      "enstrophy": 1.1951287789494451,
      "vorticity_max": 11.335976919119709,
      "bkm_integral": 7.009037150851167,
      "dissipation": 0.005975643894747226,
      "divergence_max": 5.848417343299027e-17,
      "gyre_raw_energy_delta": 0.0,
      "gyre_projection_energy_delta": 0.0,
      "gyre_total_energy_delta": 0.0,
      "gyre_cumulative_energy_delta": -0.0005185880209404026,
      "gyre_kick_count": 12,
      "gyre_mean_angle": 0.0,
      "gyre_average_angle": 0.007249110180102009
    },
    {
      "time": 0.6250000000000002,
      "step": 25,
      "energy": 0.495785332041529,
      "enstrophy": 1.199670858369158,
      "vorticity_max": 11.340446162702936,
      "bkm_integral": 7.292492439373951,
      "dissipation": 0.00599835429184579,
      "divergence_max": 7.314626772976301e-17,
      "gyre_raw_energy_delta": -1.688803705213182e-07,
      "gyre_projection_energy_delta": -2.6494665328335998e-05,
      "gyre_total_energy_delta": -2.6663545698857316e-05,
      "gyre_cumulative_energy_delta": -0.0005452515666392599,
      "gyre_kick_count": 13,
      "gyre_mean_angle": 0.008176482551130175,
      "gyre_average_angle": 0.007320446516334945
    },
    {
      "time": 0.6500000000000002,
      "step": 26,
      "energy": 0.4956351785716727,
      "enstrophy": 1.2056859805762217,
      "vorticity_max": 11.347717067962149,
      "bkm_integral": 7.5760944797572645,
      "dissipation": 0.0060284299028811085,
      "divergence_max": 5.5033133098583224e-17,
      "gyre_raw_energy_delta": 0.0,
      "gyre_projection_energy_delta": 0.0,
      "gyre_total_energy_delta": 0.0,
      "gyre_cumulative_energy_delta": -0.0005452515666392599,
      "gyre_kick_count": 13,
      "gyre_mean_angle": 0.0,
      "gyre_average_angle": 0.007320446516334945
    },
    {
      "time": 0.6750000000000003,
      "step": 27,
      "energy": 0.49545925868890095,
      "enstrophy": 1.2108040702385028,
      "vorticity_max": 11.352461623318039,
      "bkm_integral": 7.859846713398267,
      "dissipation": 0.006054020351192514,
      "divergence_max": 8.216945391412295e-17,
      "gyre_raw_energy_delta": -1.7009745034712864e-07,
      "gyre_projection_energy_delta": -2.480548925398729e-05,
      "gyre_total_energy_delta": -2.4975586704334418e-05,
      "gyre_cumulative_energy_delta": -0.0005702271533435943,
      "gyre_kick_count": 14,
      "gyre_mean_angle": 0.008306902124769294,
      "gyre_average_angle": 0.007390907631223112
    },
    {
      "time": 0.7000000000000003,
      "step": 28,
      "energy": 0.49530764572509095,
      "enstrophy": 1.2177008599683936,
      "vorticity_max": 11.361149362279834,
      "bkm_integral": 8.14376685071824,
      "dissipation": 0.006088504299841968,
      "divergence_max": 5.347013579458119e-17,
      "gyre_raw_energy_delta": 0.0,
      "gyre_projection_energy_delta": 0.0,
      "gyre_total_energy_delta": 0.0,
      "gyre_cumulative_energy_delta": -0.0005702271533435943,
      "gyre_kick_count": 14,
      "gyre_mean_angle": 0.0,
      "gyre_average_angle": 0.007390907631223112
    },
    {
      "time": 0.7250000000000003,
      "step": 29,
      "energy": 0.4951315743225776,
      "enstrophy": 1.2233533225747955,
      "vorticity_max": 11.367901719959807,
      "bkm_integral": 8.427879989246236,
      "dissipation": 0.006116766612873977,
      "divergence_max": 9.633091765337545e-17,
      "gyre_raw_energy_delta": -1.712293229427786e-07,
      "gyre_projection_energy_delta": -2.338802350410063e-05,
      "gyre_total_energy_delta": -2.355925282704341e-05,
      "gyre_cumulative_energy_delta": -0.0005937864061706377,
      "gyre_kick_count": 15,
      "gyre_mean_angle": 0.00842888916883042,
      "gyre_average_angle": 0.007460106400396933
    },
    {
      "time": 0.7500000000000003,
      "step": 30,
      "energy": 0.49497832825482424,
      "enstrophy": 1.2310795264411092,
      "vorticity_max": 11.379989247601493,
      "bkm_integral": 8.712228626340751,
      "dissipation": 0.006155397632205546,
      "divergence_max": 6.779472307732151e-17,
      "gyre_raw_energy_delta": 0.0,
      "gyre_projection_energy_delta": 0.0,
      "gyre_total_energy_delta": 0.0,
      "gyre_cumulative_energy_delta": -0.0005937864061706377,
      "gyre_kick_count": 15,
      "gyre_mean_angle": 0.0,
      "gyre_average_angle": 0.007460106400396933
    }
  ],
  "scheme": {
    "name": "pseudo-spectral incompressible Navier–Stokes",
    "grid": "16^3",
    "time_integrator": "Heun RK2",
    "dealiasing": "2/3",
    "projection": "Leray",
    "gyre": "Rodrigues B_theta + Leray projection"
  },
  "baseline": {
    "config": {
      "grid": 16,
      "re": 400.0,
      "rossby": 1.0,
      "rotation": true,
      "theta_deg": 3.5765013143,
      "gain": 0.35,
      "mode": "control",
      "kick_every": 2,
      "gate": 0.25,
      "delta": 0.05,
      "dt": 0.025,
      "tornado_seed": 1.0,
      "circulation_scale": 0.035,
      "seed": 424242
    },
    "geometry": {
      "centers": [
        [
          0.614592,
          0.5,
          0.385408
        ],
        [
          0.385408,
          0.5,
          0.614592
        ],
        [
          0.5,
          0.570821,
          0.385408
        ],
        [
          0.5,
          0.429179,
          0.614592
        ]
      ],
      "axes": [
        [
          0.157991,
          0.0,
          0.987441
        ],
        [
          -0.157991,
          0.0,
          0.987441
        ],
        [
          0.0,
          0.157991,
          0.987441
        ],
        [
          0.0,
          -0.157991,
          0.987441
        ]
      ],
      "radii": [
        0.72,
        0.44498447189992424
      ],
      "ratio": 0.6180339887498948,
      "R1_over_R2": 1.618033988749895,
      "R2_over_R1": 0.6180339887498948,
      "monograph_rho": 1.618033988749895,
      "circulations": [
        13.0,
        13.0,
        21.0,
        21.0
      ],
      "phi": 1.618033988749895,
      "parameterization": "r=(R_branch-a)+a*t^2, z=z0+h*t, t=-1,+1; reduced 3-D seed, not a 2-D monograph trajectory",
      "initial_energy": 0.5,
      "circulation_scale": 0.035,
      "tornado_seed": 1.0
    },
    "history": [
      {
        "time": 0.0,
        "step": 0,
        "energy": 0.5,
        "enstrophy": 1.182866670811193,
        "vorticity_max": 12.192083849597735,
        "bkm_integral": 0.0,
        "dissipation": 0.005914333354055965,
        "divergence_max": 1.0292233702121922e-16,
        "gyre_raw_energy_delta": 0.0,
        "gyre_projection_energy_delta": 0.0,
        "gyre_total_energy_delta": 0.0,
        "gyre_cumulative_energy_delta": 0.0,
        "gyre_kick_count": 0,
        "gyre_mean_angle": 0.0,
        "gyre_average_angle": 0.0
      },
      {
        "time": 0.025,
        "step": 1,
        "energy": 0.4998525435372912,
        "enstrophy": 1.1818454805004388,
        "vorticity_max": 12.28814419487646,
        "bkm_integral": 0.30600285055592746,
        "dissipation": 0.005909227402502194,
        "divergence_max": 5.3054261080415234e-17,
        "gyre_raw_energy_delta": 0.0,
        "gyre_projection_energy_delta": 0.0,
        "gyre_total_energy_delta": 0.0,
        "gyre_cumulative_energy_delta": 0.0,
        "gyre_kick_count": 0,
        "gyre_mean_angle": 0.0,
        "gyre_average_angle": 0.0
      },
      {
        "time": 0.05,
        "step": 2,
        "energy": 0.49970522804284206,
        "enstrophy": 1.180565361765613,
        "vorticity_max": 12.351726071252001,
        "bkm_integral": 0.6140012288825333,
        "dissipation": 0.005902826808828066,
        "divergence_max": 4.95143783550561e-17,
        "gyre_raw_energy_delta": 0.0,
        "gyre_projection_energy_delta": 0.0,
        "gyre_total_energy_delta": 0.0,
        "gyre_cumulative_energy_delta": 0.0,
        "gyre_kick_count": 0,
        "gyre_mean_angle": 0.0,
        "gyre_average_angle": 0.0
      },
      {
        "time": 0.07500000000000001,
        "step": 3,
        "energy": 0.49955808287197173,
        "enstrophy": 1.1790604265919444,
        "vorticity_max": 12.380500267683805,
        "bkm_integral": 0.9231540581192309,
        "dissipation": 0.005895302132959722,
        "divergence_max": 6.728221793491074e-17,
        "gyre_raw_energy_delta": 0.0,
        "gyre_projection_energy_delta": 0.0,
        "gyre_total_energy_delta": 0.0,
        "gyre_cumulative_energy_delta": 0.0,
        "gyre_kick_count": 0,
        "gyre_mean_angle": 0.0,
        "gyre_average_angle": 0.0
      },
      {
        "time": 0.1,
        "step": 4,
        "energy": 0.49941113233751405,
        "enstrophy": 1.177377524859986,
        "vorticity_max": 12.372188608425896,
        "bkm_integral": 1.2325626690706022,
        "dissipation": 0.005886887624299931,
        "divergence_max": 4.999892678669019e-17,
        "gyre_raw_energy_delta": 0.0,
        "gyre_projection_energy_delta": 0.0,
        "gyre_total_energy_delta": 0.0,
        "gyre_cumulative_energy_delta": 0.0,
        "gyre_kick_count": 0,
        "gyre_mean_angle": 0.0,
        "gyre_average_angle": 0.0
      },
      {
        "time": 0.125,
        "step": 5,
        "energy": 0.4992643942495685,
        "enstrophy": 1.175574330090351,
        "vorticity_max": 12.324833700890022,
        "bkm_integral": 1.5412754479370512,
        "dissipation": 0.005877871650451755,
        "divergence_max": 5.235969429210615e-17,
        "gyre_raw_energy_delta": 0.0,
        "gyre_projection_energy_delta": 0.0,
        "gyre_total_energy_delta": 0.0,
        "gyre_cumulative_energy_delta": 0.0,
        "gyre_kick_count": 0,
        "gyre_mean_angle": 0.0,
        "gyre_average_angle": 0.0
      },
      {
        "time": 0.15,
        "step": 6,
        "energy": 0.4991178787169935,
        "enstrophy": 1.1737171745106236,
        "vorticity_max": 12.237057985432017,
        "bkm_integral": 1.8482990940160766,
        "dissipation": 0.005868585872553118,
        "divergence_max": 4.760920587097043e-17,
        "gyre_raw_energy_delta": 0.0,
        "gyre_projection_energy_delta": 0.0,
        "gyre_total_energy_delta": 0.0,
        "gyre_cumulative_energy_delta": 0.0,
        "gyre_kick_count": 0,
        "gyre_mean_angle": 0.0,
        "gyre_average_angle": 0.0
      },
      {
        "time": 0.175,
        "step": 7,
        "energy": 0.4989715872354341,
        "enstrophy": 1.1718787055415412,
        "vorticity_max": 12.108288170085387,
        "bkm_integral": 2.152615920960044,
        "dissipation": 0.005859393527707706,
        "divergence_max": 4.735265386016455e-17,
        "gyre_raw_energy_delta": 0.0,
        "gyre_projection_energy_delta": 0.0,
        "gyre_total_energy_delta": 0.0,
        "gyre_cumulative_energy_delta": 0.0,
        "gyre_kick_count": 0,
        "gyre_mean_angle": 0.0,
        "gyre_average_angle": 0.0
      },
      {
        "time": 0.19999999999999998,
        "step": 8,
        "energy": 0.4988255120770226,
        "enstrophy": 1.1701354222731128,
        "vorticity_max": 11.938926676185357,
        "bkm_integral": 2.4532061065384285,
        "dissipation": 0.005850677111365565,
        "divergence_max": 4.7703204581003124e-17,
        "gyre_raw_energy_delta": 0.0,
        "gyre_projection_energy_delta": 0.0,
        "gyre_total_energy_delta": 0.0,
        "gyre_cumulative_energy_delta": 0.0,
        "gyre_kick_count": 0,
        "gyre_mean_angle": 0.0,
        "gyre_average_angle": 0.0
      },
      {
        "time": 0.22499999999999998,
        "step": 9,
        "energy": 0.49867963598932036,
        "enstrophy": 1.1685651477823606,
        "vorticity_max": 11.77732034066642,
        "bkm_integral": 2.749659194249076,
        "dissipation": 0.0058428257389118035,
        "divergence_max": 4.195381244364375e-17,
        "gyre_raw_energy_delta": 0.0,
        "gyre_projection_energy_delta": 0.0,
        "gyre_total_energy_delta": 0.0,
        "gyre_cumulative_energy_delta": 0.0,
        "gyre_kick_count": 0,
        "gyre_mean_angle": 0.0,
        "gyre_average_angle": 0.0
      },
      {
        "time": 0.24999999999999997,
        "step": 10,
        "energy": 0.49853393220385944,
        "enstrophy": 1.167244504364099,
        "vorticity_max": 11.670247283475744,
        "bkm_integral": 3.042753789550853,
        "dissipation": 0.005836222521820496,
        "divergence_max": 4.496688044106834e-17,
        "gyre_raw_energy_delta": 0.0,
        "gyre_projection_energy_delta": 0.0,
        "gyre_total_energy_delta": 0.0,
        "gyre_cumulative_energy_delta": 0.0,
        "gyre_kick_count": 0,
        "gyre_mean_angle": 0.0,
        "gyre_average_angle": 0.0
      },
      {
        "time": 0.27499999999999997,
        "step": 11,
        "energy": 0.49838836474580034,
        "enstrophy": 1.1662464817789036,
        "vorticity_max": 11.548169572634453,
        "bkm_integral": 3.3329840002522304,
        "dissipation": 0.005831232408894518,
        "divergence_max": 6.672210324364033e-17,
        "gyre_raw_energy_delta": 0.0,
        "gyre_projection_energy_delta": 0.0,
        "gyre_total_energy_delta": 0.0,
        "gyre_cumulative_energy_delta": 0.0,
        "gyre_kick_count": 0,
        "gyre_mean_angle": 0.0,
        "gyre_average_angle": 0.0
      },
      {
        "time": 0.3,
        "step": 12,
        "energy": 0.4982428890244379,
        "enstrophy": 1.165638215445561,
        "vorticity_max": 11.414164013372163,
        "bkm_integral": 3.6200131700773133,
        "dissipation": 0.005828191077227805,
        "divergence_max": 5.1210287966628853e-17,
        "gyre_raw_energy_delta": 0.0,
        "gyre_projection_energy_delta": 0.0,
        "gyre_total_energy_delta": 0.0,
        "gyre_cumulative_energy_delta": 0.0,
        "gyre_kick_count": 0,
        "gyre_mean_angle": 0.0,
        "gyre_average_angle": 0.0
      },
      {
        "time": 0.325,
        "step": 13,
        "energy": 0.498097452669682,
        "enstrophy": 1.1654791099750117,
        "vorticity_max": 11.271429622663058,
        "bkm_integral": 3.9035830905277535,
        "dissipation": 0.005827395549875059,
        "divergence_max": 5.817466234675827e-17,
        "gyre_raw_energy_delta": 0.0,
        "gyre_projection_energy_delta": 0.0,
        "gyre_total_energy_delta": 0.0,
        "gyre_cumulative_energy_delta": 0.0,
        "gyre_kick_count": 0,
        "gyre_mean_angle": 0.0,
        "gyre_average_angle": 0.0
      },
      {
        "time": 0.35000000000000003,
        "step": 14,
        "energy": 0.4979519965639796,
        "enstrophy": 1.165819441350027,
        "vorticity_max": 11.186511504036046,
        "bkm_integral": 4.184307354611493,
        "dissipation": 0.0058290972067501345,
        "divergence_max": 5.014038996477035e-17,
        "gyre_raw_energy_delta": 0.0,
        "gyre_projection_energy_delta": 0.0,
        "gyre_total_energy_delta": 0.0,
        "gyre_cumulative_energy_delta": 0.0,
        "gyre_kick_count": 0,
        "gyre_mean_angle": 0.0,
        "gyre_average_angle": 0.0
      },
      {
        "time": 0.37500000000000006,
        "step": 15,
        "energy": 0.4978064560054917,
        "enstrophy": 1.1666995410181502,
        "vorticity_max": 11.197526285697748,
        "bkm_integral": 4.464107826983165,
        "dissipation": 0.005833497705090751,
        "divergence_max": 6.079463565230756e-17,
        "gyre_raw_energy_delta": 0.0,
        "gyre_projection_energy_delta": 0.0,
        "gyre_total_energy_delta": 0.0,
        "gyre_cumulative_energy_delta": 0.0,
        "gyre_kick_count": 0,
        "gyre_mean_angle": 0.0,
        "gyre_average_angle": 0.0
      },
      {
        "time": 0.4000000000000001,
        "step": 16,
        "energy": 0.497660761929991,
        "enstrophy": 1.1681496082452343,
        "vorticity_max": 11.207199123150623,
        "bkm_integral": 4.74416689459377,
        "dissipation": 0.0058407480412261716,
        "divergence_max": 5.896869802191687e-17,
        "gyre_raw_energy_delta": 0.0,
        "gyre_projection_energy_delta": 0.0,
        "gyre_total_energy_delta": 0.0,
        "gyre_cumulative_energy_delta": 0.0,
        "gyre_kick_count": 0,
        "gyre_mean_angle": 0.0,
        "gyre_average_angle": 0.0
      },
      {
        "time": 0.4250000000000001,
        "step": 17,
        "energy": 0.4975148421184712,
        "enstrophy": 1.1701901233930805,
        "vorticity_max": 11.215786986711308,
        "bkm_integral": 5.024454220967044,
        "dissipation": 0.005850950616965403,
        "divergence_max": 5.022062828393606e-17,
        "gyre_raw_energy_delta": 0.0,
        "gyre_projection_energy_delta": 0.0,
        "gyre_total_energy_delta": 0.0,
        "gyre_cumulative_energy_delta": 0.0,
        "gyre_kick_count": 0,
        "gyre_mean_angle": 0.0,
        "gyre_average_angle": 0.0
      },
      {
        "time": 0.4500000000000001,
        "step": 18,
        "energy": 0.4973686223256492,
        "enstrophy": 1.1728327607042113,
        "vorticity_max": 11.223472778076268,
        "bkm_integral": 5.304944968026889,
        "dissipation": 0.0058641638035210565,
        "divergence_max": 4.736473903911924e-17,
        "gyre_raw_energy_delta": 0.0,
        "gyre_projection_energy_delta": 0.0,
        "gyre_total_energy_delta": 0.0,
        "gyre_cumulative_energy_delta": 0.0,
        "gyre_kick_count": 0,
        "gyre_mean_angle": 0.0,
        "gyre_average_angle": 0.0
      },
      {
        "time": 0.47500000000000014,
        "step": 19,
        "energy": 0.4972220272802137,
        "enstrophy": 1.1760816421332185,
        "vorticity_max": 11.230383098840425,
        "bkm_integral": 5.585618166488348,
        "dissipation": 0.005880408210666092,
        "divergence_max": 4.4298994838659625e-17,
        "gyre_raw_energy_delta": 0.0,
        "gyre_projection_energy_delta": 0.0,
        "gyre_total_energy_delta": 0.0,
        "gyre_cumulative_energy_delta": 0.0,
        "gyre_kick_count": 0,
        "gyre_mean_angle": 0.0,
        "gyre_average_angle": 0.0
      },
      {
        "time": 0.5000000000000001,
        "step": 20,
        "energy": 0.49707498152792695,
        "enstrophy": 1.1799347467361263,
        "vorticity_max": 11.23661172618231,
        "bkm_integral": 5.866455601801132,
        "dissipation": 0.005899673733680631,
        "divergence_max": 4.959126300080184e-17,
        "gyre_raw_energy_delta": 0.0,
        "gyre_projection_energy_delta": 0.0,
        "gyre_total_energy_delta": 0.0,
        "gyre_cumulative_energy_delta": 0.0,
        "gyre_kick_count": 0,
        "gyre_mean_angle": 0.0,
        "gyre_average_angle": 0.0
      },
      {
        "time": 0.5250000000000001,
        "step": 21,
        "energy": 0.49692741010971125,
        "enstrophy": 1.1843852978288494,
        "vorticity_max": 11.242248037229995,
        "bkm_integral": 6.147441348843786,
        "dissipation": 0.005921926489144247,
        "divergence_max": 4.1282233733247005e-17,
        "gyre_raw_energy_delta": 0.0,
        "gyre_projection_energy_delta": 0.0,
        "gyre_total_energy_delta": 0.0,
        "gyre_cumulative_energy_delta": 0.0,
        "gyre_kick_count": 0,
        "gyre_mean_angle": 0.0,
        "gyre_average_angle": 0.0
      },
      {
        "time": 0.5500000000000002,
        "step": 22,
        "energy": 0.49677923908499366,
        "enstrophy": 1.1894229881165044,
        "vorticity_max": 11.247407722630824,
        "bkm_integral": 6.428562045842046,
        "dissipation": 0.005947114940582522,
        "divergence_max": 5.712457001909732e-17,
        "gyre_raw_energy_delta": 0.0,
        "gyre_projection_energy_delta": 0.0,
        "gyre_total_energy_delta": 0.0,
        "gyre_cumulative_energy_delta": 0.0,
        "gyre_kick_count": 0,
        "gyre_mean_angle": 0.0,
        "gyre_average_angle": 0.0
      },
      {
        "time": 0.5750000000000002,
        "step": 23,
        "energy": 0.4966303959231978,
        "enstrophy": 1.1950349597448355,
        "vorticity_max": 11.25226175576221,
        "bkm_integral": 6.709807914321959,
        "dissipation": 0.005975174798724178,
        "divergence_max": 4.1755220102406457e-17,
        "gyre_raw_energy_delta": 0.0,
        "gyre_projection_energy_delta": 0.0,
        "gyre_total_energy_delta": 0.0,
        "gyre_cumulative_energy_delta": 0.0,
        "gyre_kick_count": 0,
        "gyre_mean_angle": 0.0,
        "gyre_average_angle": 0.0
      },
      {
        "time": 0.6000000000000002,
        "step": 24,
        "energy": 0.4964808097922223,
        "enstrophy": 1.2012065170573143,
        "vorticity_max": 11.257059097326161,
        "bkm_integral": 6.991174424985564,
        "dissipation": 0.0060060325852865715,
        "divergence_max": 4.866229636022846e-17,
        "gyre_raw_energy_delta": 0.0,
        "gyre_projection_energy_delta": 0.0,
        "gyre_total_energy_delta": 0.0,
        "gyre_cumulative_energy_delta": 0.0,
        "gyre_kick_count": 0,
        "gyre_mean_angle": 0.0,
        "gyre_average_angle": 0.0
      },
      {
        "time": 0.6250000000000002,
        "step": 25,
        "energy": 0.4963304117724525,
        "enstrophy": 1.2079216012616507,
        "vorticity_max": 11.262139109002096,
        "bkm_integral": 7.272664402564668,
        "dissipation": 0.0060396080063082535,
        "divergence_max": 5.326393835283191e-17,
        "gyre_raw_energy_delta": 0.0,
        "gyre_projection_energy_delta": 0.0,
        "gyre_total_energy_delta": 0.0,
        "gyre_cumulative_energy_delta": 0.0,
        "gyre_kick_count": 0,
        "gyre_mean_angle": 0.0,
        "gyre_average_angle": 0.0
      },
      {
        "time": 0.6500000000000002,
        "step": 26,
        "energy": 0.49617913501992233,
        "enstrophy": 1.2151630892150083,
        "vorticity_max": 11.267930965063416,
        "bkm_integral": 7.554290278490487,
        "dissipation": 0.0060758154460750415,
        "divergence_max": 4.950332189405667e-17,
        "gyre_raw_energy_delta": 0.0,
        "gyre_projection_energy_delta": 0.0,
        "gyre_total_energy_delta": 0.0,
        "gyre_cumulative_energy_delta": 0.0,
        "gyre_kick_count": 0,
        "gyre_mean_angle": 0.0,
        "gyre_average_angle": 0.0
      },
      {
        "time": 0.6750000000000003,
        "step": 27,
        "energy": 0.49602691489486656,
        "enstrophy": 1.2229129901105809,
        "vorticity_max": 11.274939158654131,
        "bkm_integral": 7.836076155036956,
        "dissipation": 0.006114564950552904,
        "divergence_max": 5.420252182171308e-17,
        "gyre_raw_energy_delta": 0.0,
        "gyre_projection_energy_delta": 0.0,
        "gyre_total_energy_delta": 0.0,
        "gyre_cumulative_energy_delta": 0.0,
        "gyre_kick_count": 0,
        "gyre_mean_angle": 0.0,
        "gyre_average_angle": 0.0
      },
      {
        "time": 0.7000000000000003,
        "step": 28,
        "energy": 0.4958736890642655,
        "enstrophy": 1.2311526065486997,
        "vorticity_max": 11.283716114907687,
        "bkm_integral": 8.118059345956478,
        "dissipation": 0.006155763032743499,
        "divergence_max": 7.595775480851789e-17,
        "gyre_raw_energy_delta": 0.0,
        "gyre_projection_energy_delta": 0.0,
        "gyre_total_energy_delta": 0.0,
        "gyre_cumulative_energy_delta": 0.0,
        "gyre_kick_count": 0,
        "gyre_mean_angle": 0.0,
        "gyre_average_angle": 0.0
      },
      {
        "time": 0.7250000000000003,
        "step": 29,
        "energy": 0.4957193975807537,
        "enstrophy": 1.239862706636144,
        "vorticity_max": 11.294824608878535,
        "bkm_integral": 8.400291105003806,
        "dissipation": 0.006199313533180721,
        "divergence_max": 6.546153754210963e-17,
        "gyre_raw_energy_delta": 0.0,
        "gyre_projection_energy_delta": 0.0,
        "gyre_total_energy_delta": 0.0,
        "gyre_cumulative_energy_delta": 0.0,
        "gyre_kick_count": 0,
        "gyre_mean_angle": 0.0,
        "gyre_average_angle": 0.0
      },
      {
        "time": 0.7500000000000003,
        "step": 30,
        "energy": 0.4955639829363768,
        "enstrophy": 1.2490237290880357,
        "vorticity_max": 11.308793917873327,
        "bkm_integral": 8.682836336588204,
        "dissipation": 0.006245118645440179,
        "divergence_max": 5.612924846163451e-17,
        "gyre_raw_energy_delta": 0.0,
        "gyre_projection_energy_delta": 0.0,
        "gyre_total_energy_delta": 0.0,
        "gyre_cumulative_energy_delta": 0.0,
        "gyre_kick_count": 0,
        "gyre_mean_angle": 0.0,
        "gyre_average_angle": 0.0
      }
    ],
    "scheme": {
      "name": "pseudo-spectral incompressible Navier–Stokes",
      "grid": "16^3",
      "time_integrator": "Heun RK2",
      "dealiasing": "2/3",
      "projection": "Leray",
      "gyre": "Rodrigues B_theta + Leray projection"
    }
  },
  "comparison": {
    "energy_delta": -0.0005856546815525832,
    "enstrophy_delta": -0.017944202646926533,
    "vorticity_max_delta": 0.071195329728166,
    "bkm_integral_delta": 0.02939228975254693
  }
}
""",
    "master_equation_assembly.json" => raw"""{
 "title": "The tornado master equation: assembly of all algebraic formulas of the task",
 "scope": "analytic composition of the applied formulas; the operator collects every letter of the alphabet and verifies each one against the committed anchor protocols",
 "master_equation": {
  "dimensionless_ns": "du/dt = P[ u x omega + s_mode(t) B_b(u) + C(u; f) + N(u; w_f, w_s, w_k) + P_pi(u; gamma) ] - nu Lap u ,   omega = curl u ,  nu = 1/Re ,  div u = 0",
  "si_finite_volume": "dq/dt = -div F(q) + div tau(u,T) + M(q) + F_s + C(f) + G(Cs) + N(q; w) + C_hold(q) ,   q = (rho, rho u, rho e_tot) -- five conservative components of tasks/atmospheric_fv/atmospheric_fv.py (dry core; no water vapour), q_m = (q, rho r_v) -- the optional extension of tasks/moisture/moisture.py ,  tau = 2 (mu_mol + mu_t) S_dev ,  mu_t = rho (Cs Delta)^2 |S_dev|",
  "corkscrew_unified_principle": "Unified dynamical principle (corkscrew): du/dt = P[ u x omega + s_mode B_b(u) + C(u; f) + N(u) + P_pi(u; gamma) ] - nu Lap u ; dA2/dt = u1(A2) ;  dR_ci^2/dt = 4 nu ;  psi(z,t) = k_h z - sigma Omega_p t ; R_env(z,t) = max(R1, |A2| + R_c2(z,t)) ; chi(z) = sin(beta) cos(beta) = 2Hz/(4z^2+H^2) ;  |F_z^ind|/|F_theta| = cot(beta) = 2z/H ; w_cs = sigma chi u_theta2 ,   k_h = 2/(H tan(alpha)) ,  Omega_p = kappa_w Gamma1/(2 pi R1^2) ,  div u = 0",
  "balanced_state": "q* : u_theta(r) = u_max (r/rc) exp(-(r^2-rc^2)/(2 rc^2)),  Delta p(r) = -1/2 e rho_s u_max^2 exp(-r^2/rc^2),  G+G Delta p = -G+ R_h(q*),  C(q*) = -rhs(q*)",
  "metric_functionals": "E = 1/2 <|u|^2>,  Z = 1/2 <|omega|^2>,  Omega_inf = ||omega||_inf,  BKM = int Omega_inf dt,  eps = nu <|omega|^2>,  Delta E_gyre,  Phi(x; alpha, beta),  Delta p_cyclo,  R_funnel,  Phi_R = 2 Omega zeta,  sigma_m,  gamma_pi"
 },
 "control_vector": {
  "branch": "ns",
  "mode": "gyre",
  "re": 400.0,
  "theta": 0.062421723636155446,
  "gain": 0.35,
  "tornado_seed": 1.0,
  "gate": 1.0,
  "delta": 0.05,
  "dt": 0.025,
  "kick_every": 5,
  "rossby": 1.0,
  "rotation": true,
  "grid": 16,
  "seed": 424242,
  "circulation_scale": 0.035,
  "velocity_scale_ms": 25.0,
  "sounding_utc": "2013-05-20T12:00:00Z",
  "coriolis_f_s1": 8.43e-05,
  "les_enabled": true,
  "smagorinsky_cs": 0.12,
  "moisture": true,
  "ambient_wind": true
 },
 "constants": {
  "phi": 1.618033988749895,
  "fibonacci": [
   13.0,
   13.0,
   21.0,
   21.0
  ],
  "theta_b_deg": 3.5765013142837216,
  "initial_energy_target": 0.5
 },
 "terms": [
  {
   "term": "N_rot",
   "family": "spectral_ns_phase_gyre",
   "formula": "P[u x omega] (rotational form)",
   "controls": [
    "grid",
    "dt"
   ],
   "modules": [
    "tasks/solver/solver.py"
   ]
  },
  {
   "term": "B_b (b-correction)",
   "family": "spectral_ns_phase_gyre",
   "formula": "sin(theta_eff)(n x u_perp) - (1 - cos(theta_eff)) u_perp; theta_eff = theta gain gate |omega|/sqrt(|omega|^2 + delta^2)",
   "controls": [
    "mode",
    "theta",
    "gain",
    "gate",
    "delta",
    "kick_every",
    "rossby"
   ],
   "modules": [
    "tasks/solver/solver.py",
    "tasks/console/static/index.html"
   ]
  },
  {
   "term": "C(f)",
   "family": "spectral_ns_phase_gyre",
   "formula": "f(v, -u, 0), f = 1/Ro",
   "controls": [
    "rotation",
    "rossby"
   ],
   "modules": [
    "tasks/solver/solver.py"
   ]
  },
  {
   "term": "phi-seed",
   "family": "spectral_ns_phase_gyre",
   "formula": "r=(R_branch-a)+a t^2, z=z0+h t, t=+-1; Gamma=(13,13,21,21) scale; R1/R2=phi",
   "controls": [
    "circulation_scale",
    "tornado_seed",
    "seed"
   ],
   "modules": [
    "tasks/solver/solver.py"
   ]
  },
  {
   "term": "L_visc",
   "family": "spectral_ns_phase_gyre",
   "formula": "nu Lap u, nu = 1/Re",
   "controls": [
    "re"
   ],
   "modules": [
    "tasks/solver/solver.py"
   ]
  },
  {
   "term": "G(Cs)",
   "family": "boussinesq_les",
   "formula": "mu_t = rho (Cs Delta)^2 |S_dev|, Delta = (dx dy dz)^(1/3)",
   "controls": [
    "les_enabled",
    "smagorinsky_cs"
   ],
   "modules": [
    "tasks/boussinesq/boussinesq.py",
    "tasks/atmospheric_fv/atmospheric_fv.py"
   ]
  },
  {
   "term": "F_FV",
   "family": "atmospheric_fv_si",
   "formula": "face = 1/2 (f_L + f_R) - 1/2 a jump (Roe + vortical jump)",
   "controls": [
    "grid"
   ],
   "modules": [
    "tasks/atmospheric_fv/atmospheric_fv.py"
   ]
  },
  {
   "term": "M",
   "family": "atmospheric_fv_si",
   "formula": "moisture branch tasks/moisture/moisture.py: q_m=(q, rho r_v), r_v from the sounding; r_vs = r_v/RH; T_v = T theta_v/theta (dry core of atmospheric_fv.py: 5 components)",
   "controls": [
    "moisture",
    "sounding_utc"
   ],
   "modules": [
    "tasks/moisture/moisture.py"
   ]
  },
  {
   "term": "C(f) SI",
   "family": "atmospheric_fv_si",
   "formula": "-f z_hat x u, f = 8.43e-5 1/s",
   "controls": [
    "coriolis_f_s1"
   ],
   "modules": [
    "tasks/atmospheric_fv/atmospheric_fv.py"
   ]
  },
  {
   "term": "U_hold",
   "family": "tornado_state",
   "formula": "C(q*) = -rhs(q*) -- the exact holding force of the balance",
   "controls": [],
   "modules": [
    "tasks/tornado_state/tornado_state.py"
   ]
  },
  {
   "term": "q* (balance)",
   "family": "tornado_state",
   "formula": "G+G Delta p = -G+ R_h; u_theta(r), Delta p(r) -- design identities",
   "controls": [
    "velocity_scale_ms"
   ],
   "modules": [
    "tasks/tornado_state/tornado_state.py"
   ]
  },
  {
   "term": "N_needles",
   "family": "needle_models + needle_coupling",
   "formula": "delta u = curl A; A += t_hat w_c ds exp(-r^2/(2 sigma^2)); a^2(t) = a0^2 + 4 nu t; u_swirl = gamma/(2 pi (r_perp^2 + a^2))",
   "controls": [
    "mix_weights(w_f,w_s,w_k)",
    "filter_sigma_cells"
   ],
   "modules": [
    "tasks/needle_model/needle_model.py",
    "tasks/needles/needles.py",
    "tasks/needle_derivation/needle_derivation.py",
    "tasks/needle_coupling/needle_coupling.py"
   ]
  },
  {
   "term": "P_pi",
   "family": "pi_needles",
   "formula": "gamma = n_theta C_n V Pi_a ln(1+Pi_l)/(pi R Pi_l)",
   "controls": [
    "n_theta"
   ],
   "modules": [
    "tasks/pi_needles/pi_needles.py"
   ]
  },
  {
   "term": "R_radial",
   "family": "radial_fit",
   "formula": "Phi(x; alpha, beta) = V_m (1+alpha/beta) x^alpha/(1+(alpha/beta) x^(alpha+beta)); Delta p_cyclo; R_funnel",
   "controls": [],
   "modules": [
    "tasks/radial_fit/radial_fit.py"
   ]
  },
  {
   "term": "S_core",
   "family": "vortex_core",
   "formula": "Phi_R = 2 Omega zeta; sigma_m = g0 - nu (k^2 + m^2) - d_m + cross_m",
   "controls": [],
   "modules": [
    "tasks/vortex_core_stability/vortex_core_stability.py"
   ]
  },
  {
   "term": "A_lattice",
   "family": "lattice_jacobian + lattice_eigen",
   "formula": "d(dq)/dt = A(q) dq; the spectral abscissa is the linear growth rate",
   "controls": [],
   "modules": [
    "tasks/lattice/lattice.py",
    "tasks/lattice_eigen/lattice_eigen.py"
   ]
  },
  {
   "term": "T2 (two-cylinder envelope)",
   "family": "two_cylinder_corkscrew",
   "formula": "R_env(z,t) = max(R1, |A2(z,t)| + R_c2(z,t)); |A2| = z tan(alpha); the envelope slope tan(alpha) is invariant on the phi-ladder",
   "controls": [
    "alpha",
    "H",
    "R1",
    "R2"
   ],
   "modules": [
    "lab/master_equation.py"
   ]
  },
  {
   "term": "W (precession/wobble)",
   "family": "two_cylinder_corkscrew",
   "formula": "Omega_p = kappa_w Gamma1/(2 pi R1^2); psi(t) = Omega_p t; omega_t = 6 Omega_p (tremble); T_wobble = 23.9263 s (design)",
   "controls": [
    "kappa_w",
    "Gamma1",
    "R1"
   ],
   "modules": [
    "lab/master_equation.py"
   ]
  },
  {
   "term": "K (bending Kelvin waves)",
   "family": "two_cylinder_corkscrew",
   "formula": "eta(z,t) = A_s d0(z) sin(k_s z - omega_w t); LIA spectrum: omega_k = (2 S_theta/pi_L^2) ln(1/Pi_a) sin^2(pi k/(2N)); omega_1 = 1.2862 rad/s; Q1 = 936.87",
   "controls": [
    "A_snake",
    "omega_w_rel"
   ],
   "modules": [
    "lab/master_equation.py",
    "tasks/pi_needles/pi_needles.py"
   ]
  },
  {
   "term": "H (corkscrew chiral coupling)",
   "family": "two_cylinder_corkscrew",
   "formula": "psi(z,t) = k_h z - sigma Omega_p t; chi(z) = sin(beta) cos(beta) = 2Hz/(4z^2+H^2); |F_z|/|F_theta| = cot(beta) = 2z/H; <chi> = ln(5)/4; w_cs = sigma chi u_theta2; k_h = 2/(H tan(alpha)); n_res = 2/(pi tan(alpha)) = 3.610",
   "controls": [
    "handedness",
    "alpha"
   ],
   "modules": [
    "lab/master_equation.py"
   ]
  }
 ],
 "verification": {
  "checks": [
   {
    "letter": "phi-seed",
    "identity": "R1/R2 = phi",
    "expected": 1.618033988749895,
    "actual": 1.618033988749895,
    "abs_error": 0.0,
    "ok": true
   },
   {
    "letter": "theta_b",
    "identity": "theta_b = asin(1/(4 pi + 2 sqrt(3)))",
    "expected": 3.5765013142837216,
    "actual": 3.5765013142837216,
    "abs_error": 0.0,
    "ok": true
   },
   {
    "letter": "Delta p identity",
    "identity": "d Delta p/dr = rho u_theta^2/r (cyclostrophic, any rho)",
    "expected": "exact identity",
    "actual": 4.440892098500626e-16,
    "abs_error": 4.440892098500626e-16,
    "ok": true
   },
   {
    "letter": "rho_s",
    "identity": "Delta p(0) = -1/2 e rho_s u_max^2 -> protocol rho_s = SI solver density",
    "expected": 1.1104,
    "actual": 1.110400199565675,
    "abs_error": 1.9956567487433574e-07,
    "ok": true,
    "note": "rho_s = 1.110400 kg/m^3 (OUN 72357 sounding) vs SI solver 1.1104 kg/m^3, tol 5%"
   },
   {
    "letter": "zeta(0)",
    "identity": "zeta(0) = 2 sqrt(e) u_max/rc (exact core limit)",
    "expected": 0.052759080662404104,
    "actual": 0.052759080662404104,
    "abs_error": 0.0,
    "ok": true
   },
   {
    "letter": "u_theta(r)",
    "identity": "argmax u_theta = rc",
    "expected": 1875.0,
    "actual": 1875.0,
    "abs_error": 0.0,
    "ok": true
   },
   {
    "letter": "Gamma(1 km)",
    "identity": "Gamma(R) = 2 pi R u_theta(R)",
    "expected": 143774.13574621195,
    "actual": 143774.13574621195,
    "abs_error": 0.0,
    "ok": true
   },
   {
    "letter": "sigma_m",
    "identity": "sigma_m = g0 - nu (k^2 + m^2) - d_m + cross_m",
    "expected": "all m=0..5",
    "actual": "protocol control",
    "abs_error": 0.0,
    "ok": true
   },
   {
    "letter": "gamma_pi",
    "identity": "gamma = n_theta C_n V Pi_a ln(1+Pi_l)/(pi R Pi_l) = scales.gamma_s",
    "expected": 0.0013728838912813,
    "actual": 0.0013728838912813,
    "abs_error": 0.0,
    "ok": true,
    "note": "n_theta=4, V=23.25 m/s, R_c=53.6862 m, C_n=1, Pi_a=0.00261799, Pi_l=0.10472; certified constant GAMMA_PI_CERTIFIED = 1.372884e-03"
   },
   {
    "letter": "Phi(x; alpha, beta)",
    "identity": "max Phi = Phi(R_m) = V_m (argument x=1; structure + physical ranges enforced)",
    "expected": 19.146653564086556,
    "actual": 19.146653564086556,
    "abs_error": 0.0,
    "note": "alpha=2.0000, beta=0.3173, R_m=100.0 m (required keys, ranges 0.01..10 / 1..150 m/s / 5..5000 m)",
    "ok": true
   },
   {
    "letter": "B_b trace",
    "identity": "Delta E_gyre != 0 at s_mode = 1",
    "expected": "nonzero",
    "actual": -0.0005856546815525832,
    "abs_error": null,
    "ok": true,
    "note": "Delta E = -0.0005856546815525832, Delta BKM = 0.02939228975254693"
   },
   {
    "letter": "T2/W/K/H",
    "identity": "17 corkscrew identities (chi = ln5/4, cot(beta) = 2z/H, Omega_p, n_res, phi-invariants)",
    "expected": true,
    "actual": true,
    "abs_error": 7.770052052315038e-07,
    "ok": true,
    "note": "Omega_p = 0.2626056561016273, T_wobble = 23.926313699610567 s, max w_cs = 33.726 m/s"
   }
  ],
  "all_ok": true
 }
}""",
    "pi_antenna.json" => raw"""{
  "block": "pi_needles",
  "name": "pi-needle-antenna",
  "status": "identities tested",
  "gauge": {
    "pi_a": 0.002617993877991494,
    "pi_l": 0.10471975511965977,
    "aspect": 40,
    "collar": 1200,
    "trunk_height_over_Rc": 3.141592653589793,
    "n_stations": 30,
    "golden_collar_step": 458,
    "phi": 1.618033988749895
  },
  "anchors": {
    "event": "Newcastle-Moore 2013-05-20",
    "couplet_separation_m": 107.3723262340948,
    "azimuthal_shear_s": 0.43307248367349316,
    "couplet_inbound_ms": -21.5,
    "couplet_outbound_ms": 25.0,
    "model_folded_peak_ms": 26.091,
    "duration_s": 2340.0,
    "storm_speed_ms": 9.52539076923077,
    "storm_east_ms": 9.107894022311257,
    "storm_north_ms": 2.7891460673284247,
    "bearing_deg": 72.97363511176708,
    "spc_length_m": 22289.4144,
    "subgrid_yardstick_m": 250.0,
    "sources": [
      "tasks/moving_frame/results/r2_seed.json",
      "tasks/forward_operator/results/unified_moore.json",
      "lab/docs/master_equation.md"
    ]
  },
  "closures": {
    "C_n": 1.0,
    "rho_ref_kg_m3": 1.15,
    "note": "gamma does not depend on rho; rho is used only for newtons"
  },
  "identities": {
    "antenna_tensor_row0": [
      2.0,
      1.224646799147353e-16
    ],
    "antenna_tensor_equals_n_over_2_I": true,
    "director_norm": 2.8818119592750155e-16,
    "anisotropy": 5.233411111360752e-13,
    "structure_zz": 0.0,
    "ridge_helix": 0.01966179843761147,
    "ridge_stacked": 1.0,
    "shear_identity_residual": 0.0
  },
  "scales": {
    "R_c_m": 53.6861631170474,
    "V_max_ms": 23.25,
    "needle_length_m": 5.622001854931313,
    "needle_radius_m": 0.14055004637328283,
    "trunk_height_m": 168.66005564793943,
    "n_stations": 30.0,
    "n_theta": 4.0,
    "n_needles": 120.0,
    "gamma_s": 0.0013728838912813,
    "tau_s": 728.39371657767,
    "e_folds_over_moore": 3.212548305598242,
    "survival_over_moore": 0.040253903212396004,
    "beta_dim_m2_s": 3710.500818891504,
    "beta_matrix_s": 117.39526017167778,
    "volume_fraction": 2.7415567780803758e-05,
    "subgrid_ratio": 0.022488007419725252,
    "mu_per_needle_N_per_ms": 40.1853027316851,
    "station_drag_N_per_ms": 80.3706054633702,
    "trunk_drag_N_per_ms": 2411.118163901106,
    "column_mass_kg": 1756243.3205118545,
    "aspect": 40.0,
    "collar": 1200.0
  },
  "scales_at_folded_peak": {
    "V_max_ms": 26.091,
    "gamma_s": 0.0015406414454804472,
    "tau_s": 649.080292454518,
    "e_folds_over_moore": 3.605100982424246,
    "survival_over_moore": 0.027184699497583675
  },
  "collar_limit": {
    "n_theta": 1200,
    "gamma_s": 0.41186516738438994,
    "tau_s": 2.4279790552589007,
    "note": "packing limit of the collar; the force scales with the needles that are actually installed"
  },
  "spectrum": {
    "basis_error": 4.3899178667127195e-14,
    "subspace_residual": 1.329369568492739e-12,
    "omega_translate": 0.0,
    "omega_first_bend": 1.2862070369784493,
    "omega_max": 468.2948336497326,
    "gamma": 0.0013728838912813
  },
  "nonlinear": {
    "surface_storm_relative_ms": 10.356201071955818,
    "n_theta_default": {
      "relative_error": 1.0409401652273114e-08,
      "tip_swirl_ms": 21.046061584624812,
      "wind_speed_ms": 10.812191345912675,
      "no_reversal": true
    },
    "n_theta_3": {
      "relative_error": 0.12224646594317909,
      "tip_swirl_ms": 21.046061584624812,
      "wind_speed_ms": 10.812191345912675,
      "no_reversal": true
    }
  },
  "probe_w0_3ms": {
    "offset_live_m": 2097.2190792301058,
    "offset_ghost_m": 7020.0,
    "speed_live_ms": 0.12076170963718802
  },
  "t_sample_s": [
    0.0,
    585.0,
    1170.0,
    1755.0,
    2340.0
  ]
}
""",
    "radial_fit.json" => raw"""{
  "fit": {
    "V_m_ms": 19.146653564086556,
    "R_m_m": 100.00000000000041,
    "alpha": 1.9999999999997256,
    "beta": 0.31728728824679164,
    "modes": {
      "epsilon_2": 0.7997014714260653,
      "phi_2_rad": -2.508022088625423,
      "epsilon_4": 0.23898172085112437,
      "phi_4_rad": -1.82043973337483
    },
    "r_fit_n_bins": 39,
    "fit_rms_residual_ms": 0.7947034626040307,
    "radial_envelope_peak_ms": 15.724122807017544,
    "radial_envelope_argmax_m": 300.0,
    "n_azimuth": 720,
    "n_range": 380,
    "center_range_m": 12375.0,
    "center_azimuth_deg": 263.9945983886719
  },
  "rho_surface_kg_m3": 1.1417361747317296,
  "I0_integral": 2.8864625927396554,
  "I1_integral": 1.9880054753832934,
  "dp_center_pa": 1208.1405290336807,
  "dp_at_rm_pa": 832.0876885058789,
  "dewpoint_surface_k": 292.84999999999997,
  "r_funnel_m": 0.0,
  "phi_ratio_observed": 0.0,
  "phi_ratio_ansatz": 1.618033988749895,
  "ef_stats": {
    "catalog_path": "empirical/data/curated/tornado_catalog.csv.gz",
    "n_records_used": 71352,
    "base_L0_m": 22289.4,
    "base_W0_m": 173.7,
    "spearman_rho_rating_vs_lambda_r": 0.49432786094086817,
    "spearman_pvalue": 0.0,
    "by_rating": {
      "F1": {
        "n": 16797,
        "lambda_L_median": 0.07220221271097473,
        "lambda_W_median": 0.2632124352331606,
        "lambda_r_median": 0.12330294477222618
      },
      "F3": {
        "n": 2136,
        "lambda_L_median": 0.6498199143987725,
        "lambda_W_median": 1.0528497409326425,
        "lambda_r_median": 0.7600903993612214
      },
      "F2": {
        "n": 7956,
        "lambda_L_median": 0.19422395219252203,
        "lambda_W_median": 0.42113989637305704,
        "lambda_r_median": 0.27571376633660005
      },
      "F4": {
        "n": 498,
        "lambda_L_median": 1.3574015989663248,
        "lambda_W_median": 2.105699481865285,
        "lambda_r_median": 1.4660857608080735
      },
      "F0": {
        "n": 21299,
        "lambda_L_median": 0.014440442542194946,
        "lambda_W_median": 0.10528497409326426,
        "lambda_r_median": 0.043594174194355746
      },
      "F5": {
        "n": 50,
        "lambda_L_median": 2.1805068238714367,
        "lambda_W_median": 2.6321243523316062,
        "lambda_r_median": 2.4997800774493846
      },
      "F/EF transition1": {
        "n": 301,
        "lambda_L_median": 0.21660663813292416,
        "lambda_W_median": 0.5264248704663212,
        "lambda_r_median": 0.3262289277892422
      },
      "F/EF transition0": {
        "n": 682,
        "lambda_L_median": 0.03610110635548736,
        "lambda_W_median": 0.21056994818652852,
        "lambda_r_median": 0.08300034137796564
      },
      "F/EF transition2": {
        "n": 92,
        "lambda_L_median": 0.5054154889768231,
        "lambda_W_median": 1.5792746113989637,
        "lambda_r_median": 0.8023593306144451
      },
      "F/EF transition3": {
        "n": 31,
        "lambda_L_median": 0.7581232334652346,
        "lambda_W_median": 3.053264248704663,
        "lambda_r_median": 1.4734572921740825
      },
      "F/EF transition4": {
        "n": 4,
        "lambda_L_median": 0.5924191552935476,
        "lambda_W_median": 3.4217616580310883,
        "lambda_r_median": 1.5161376162994489
      },
      "F/EF transition5": {
        "n": 1,
        "lambda_L_median": 1.862817087943148,
        "lambda_W_median": 15.792746113989637,
        "lambda_r_median": 5.423928219168063
      },
      "EF0": {
        "n": 10886,
        "lambda_L_median": 0.05126357102479205,
        "lambda_W_median": 0.2632124352331606,
        "lambda_r_median": 0.114512527539331
      },
      "EF1": {
        "n": 8005,
        "lambda_L_median": 0.20938641686182669,
        "lambda_W_median": 0.7369948186528498,
        "lambda_r_median": 0.38599927287124003
      },
      "EF2": {
        "n": 2016,
        "lambda_L_median": 0.4859208915448599,
        "lambda_W_median": 1.5792746113989637,
        "lambda_r_median": 0.874386495115482
      },
      "EF3": {
        "n": 495,
        "lambda_L_median": 0.9530692077848663,
        "lambda_W_median": 3.1585492227979275,
        "lambda_r_median": 1.760431858290576
      },
      "EF4": {
        "n": 94,
        "lambda_L_median": 1.7209397399660826,
        "lambda_W_median": 5.527461139896373,
        "lambda_r_median": 3.350367959901476
      },
      "EF5": {
        "n": 9,
        "lambda_L_median": 2.430326479851409,
        "lambda_W_median": 9.265077720207255,
        "lambda_r_median": 4.10948570881756
      }
    }
  },
  "profile_samples": {
    "r_m": [
      0.0,
      25.000000000000103,
      50.000000000000206,
      75.00000000000031,
      100.00000000000041,
      125.00000000000051,
      150.00000000000063,
      175.0000000000007,
      200.00000000000082,
      225.0000000000009,
      250.00000000000102,
      275.00000000000114,
      300.00000000000125,
      325.0000000000013,
      350.0000000000014,
      375.00000000000153,
      400.00000000000165,
      425.00000000000176,
      450.0000000000018,
      475.00000000000193,
      500.00000000000205
    ],
    "V_ms": [
      0.0,
      6.970822669202663,
      15.436186609279632,
      18.567292034359305,
      19.146653564086556,
      18.881747437229507,
      18.367416477395945,
      17.80285660370695,
      17.25524851487081,
      16.745694062161665,
      16.278563327419594,
      15.852169199483438,
      15.462840012114574,
      15.106504455417229,
      14.779292600249482,
      14.477736580236215,
      14.19880814385881,
      13.939892590417962,
      13.698741402174964,
      13.473421345639226,
      13.262267084254972
    ]
  },
  "interpretation": "fit from the observed polar field; phi ratio is an output, not an ansatz"
}
""",
    "tornado_state.json" => raw"""{
  "block": "tornado_state",
  "status": "verified",
  "grid": [
    8,
    8,
    8
  ],
  "spacing_m": [
    750.0,
    750.0,
    375.0
  ],
  "design": {
    "u_max_ms": 30.0,
    "core_radius_m": 1875.0,
    "rc_over_dx": 2.5,
    "barotropic": true,
    "depth_uniform_correction": true
  },
  "vortex_metrics": {
    "tangential_max_ms": 29.988312974333425,
    "vorticity_max_s1": 0.04506920326177993,
    "core_vorticity_identity_s1": 0.052759080662404104,
    "pressure_deficit_center_pa": -1228.9326268740804,
    "pressure_deficit_identity_pa": -1358.271308158502,
    "circulation_1km_m2_s": 143774.13574621195
  },
  "residual_history": [
    {
      "mass_rms": 0.0015152974080195611,
      "u_momentum_rms": 0.8050047519645005,
      "v_momentum_rms": 0.8050047519645005,
      "w_momentum_rms": 1.0633914971285837e-11,
      "energy_rms": 467.3614239985249,
      "momentum_rms": 0.6572836276095868,
      "tracer_rms": 1.4328211652468066e-05
    },
    {
      "mass_rms": 0.0015152974080195611,
      "u_momentum_rms": 0.7928518243963181,
      "v_momentum_rms": 0.7928556532212852,
      "w_momentum_rms": 1.0633368335189298e-11,
      "energy_rms": 807.2592283474768,
      "momentum_rms": 0.647362366915038,
      "tracer_rms": 1.4328211652468066e-05
    },
    {
      "mass_rms": 0.0015152974080195611,
      "u_momentum_rms": 0.7928508530832546,
      "v_momentum_rms": 0.7928534590347038,
      "w_momentum_rms": 1.0634745363825932e-11,
      "energy_rms": 813.9774391056912,
      "momentum_rms": 0.6473610746042067,
      "tracer_rms": 1.4328211652468066e-05
    }
  ],
  "residual_before": {
    "mass_rms": 0.0015152974080195611,
    "u_momentum_rms": 0.8050047519645005,
    "v_momentum_rms": 0.8050047519645005,
    "w_momentum_rms": 1.0633914971285837e-11,
    "energy_rms": 467.3614239985249,
    "momentum_rms": 0.6572836276095868,
    "tracer_rms": 1.4328211652468066e-05
  },
  "residual_after": {
    "mass_rms": 0.0015152974080195611,
    "u_momentum_rms": 0.7928508530832546,
    "v_momentum_rms": 0.7928534590347038,
    "w_momentum_rms": 1.0634745363825932e-11,
    "energy_rms": 813.9774391056912,
    "momentum_rms": 0.6473610746042067,
    "tracer_rms": 1.4328211652468066e-05
  },
  "residual_decomposition": {
    "central_momentum_rms": 4.963147839515502,
    "dissipation_momentum_rms": 5.0049379571313874,
    "full_momentum_rms": 0.6473610746042067
  },
  "forcing_scale_n_m3": 0.5329920957915238,
  "holding": {
    "fixed_point_residual_max": 0.0,
    "held_steps": 3,
    "held_drift_max": 0.0
  },
  "build_seconds": 0.022996187210083008,
  "scope": "closed-box lattice: periodic lateral, wall top/bottom, barotropic design state over the observed moist sounding",
  "linear_spectrum": {
    "growth_rate_max_s1": 0.0020056482933185947,
    "growth_rates_top": [
      0.0020056482933185947,
      0.0020056482933185947,
      0.0016936130596448696,
      0.0016936130596448696,
      0.0010630672118234078,
      0.0010630672118234078
    ],
    "matrix_shape": [
      3072,
      3072
    ],
    "matrix_nnz": 145216
  },
  "spectrum_seconds": 15.928277254104614
}
""",
    "two_cylinder_corkscrew.json" => raw"""{
 "title": "Two-cylinder corkscrew: the two-cylinder system reduced to the unified dynamical principle of the master equation",
 "scope": "analytic layer over exact Navier-Stokes primitives: every metric is a closed-form identity verified to machine precision",
 "unified_principle": {
  "statement": "field -- a superposition of two Lamb-Oseen vortices on their axes; axes -- material lines (Helmholtz); differential rotation winds the tilted axis onto the trunk -- a conical helix psi = k_h z - Omega_p t; cores diffuse by the exact Navier-Stokes law; the envelope max(R1, rho + R_c2) preserves the cone; the chiral coupling chi = sin(beta)cos(beta) redistributes drag between drift and thrust (trace of the tensor = 2)",
  "master_equation_extension": "Unified dynamical principle (corkscrew): du/dt = P[ u x omega + s_mode B_b(u) + C(u; f) + N(u) + P_pi(u; gamma) ] - nu Lap u ; dA2/dt = u1(A2) ;  dR_ci^2/dt = 4 nu ;  psi(z,t) = k_h z - sigma Omega_p t ; R_env(z,t) = max(R1, |A2| + R_c2(z,t)) ; chi(z) = sin(beta) cos(beta) = 2Hz/(4z^2+H^2) ;  |F_z^ind|/|F_theta| = cot(beta) = 2z/H ; w_cs = sigma chi u_theta2 ,   k_h = 2/(H tan(alpha)) ,  Omega_p = kappa_w Gamma1/(2 pi R1^2) ,  div u = 0"
 },
 "design": {
  "field": {
   "Gamma1_m2_s": 33000.0,
   "Gamma2_m2_s": 20395.12162874653,
   "Gamma2_over_Gamma1": 0.6180339887498948,
   "nu_eff_m2_s": 1.0,
   "r_peak_over_Rc": 1.1209064227785341,
   "V_peak1_ms": 83.79387850108918,
   "V_peak2_ms": 82.85994394056353,
   "r_peak1_m": 44.83625691114136,
   "r_peak2_m": 28.022660569463355
  },
  "axes": {
   "H_m": 1200.0,
   "R1_m": 40.0,
   "R2_m": 25.0,
   "alpha_deg": 10.0,
   "envelope_slope_m_per_m": 0.17632698070846498,
   "axis_offset_at_H_m": 211.59237685015796
  },
  "cores": {
   "core_diffusion_law": "R_c^2(t) = R_c0^2 + 4 nu t",
   "Rc1_at_Tw_m": 41.17894188536712,
   "Rc2_mid_at_Tw_m": 32.74549976406593
  },
  "phase": {
   "k_h_rad_per_m": 0.009452136366029516,
   "Omega_p_rad_s": 0.2626056561016273,
   "wobble_period_s": 23.926313699610567,
   "tremble_freq_hz": 0.250769929514786,
   "flexural_wave_freq_hz": 0.033435990601971464,
   "screwing_speed_m_s": 27.782677474419252,
   "handedness_sigma": 1
  },
  "corkscrew": {
   "chi_formula": "chi(z) = 2 H z / (4 z^2 + H^2)",
   "chi_max": 0.5,
   "chi_max_at_z_over_H": 0.5,
   "chi_mean_ln5_over_4": 0.40235947810852507,
   "cot_beta_formula": "cot(beta) = 2 z / H",
   "cot_beta_at_ground": 0.0,
   "cot_beta_at_cloud": 2.0,
   "cot_beta_mean": 1.0,
   "w_pump_max_ms": 33.725743908276556,
   "w_pump_mean_ms": 26.360044566395718,
   "helix_length_m": 1788.132620715344,
   "straight_axis_length_m": 1218.511934262894,
   "bragg_n_res": 3.6104501410374286,
   "frenet_kappa_mid_m1": 0.004900918971376914,
   "frenet_tau_mid_m1": 0.004978879814498923
  },
  "kelvin_tie_in": {
   "omega1_LIA_rad_s": 1.2862070369784488,
   "gamma_pi_certified_s1": 0.0013728838912813,
   "gamma_pi_formula_s1": 0.0013728838912813,
   "Q1_quality": 936.8651239530851
  }
 },
 "phi_ladder_invariants": {
  "chi_mean": [
   0.40235947810852507,
   0.40235947810852507,
   0.40235947810852507
  ],
  "cot_beta_mid": [
   1.0,
   1.0,
   1.0
  ],
  "kh_over_H": [
   11.342563639235419,
   11.342563639235419,
   11.342563639235419
  ],
  "envelope_slope": [
   0.17632698070846498,
   0.17632698070846498,
   0.17632698070846498
  ],
  "gamma2_over_gamma1": [
   0.6180339887498948,
   0.6180339887498949,
   0.6180339887498948
  ],
  "v_peak1_ms": [
   83.79387850108918,
   83.79387850108917,
   83.7938785010892
  ],
  "wobble_period_s": [
   23.926313699610567,
   38.713588791462136,
   62.6399024910727
  ],
  "n_res": [
   3.6104501410374286,
   3.6104501410374286,
   3.6104501410374286
  ]
 },
 "verification": {
  "checks": [
   {
    "letter": "H",
    "identity": "chi(H/2) = 1/2 (beta* = 45 deg, chiral optimum)",
    "expected": 0.5,
    "actual": 0.5,
    "abs_error": 0.0,
    "ok": true,
    "note": "beta(H/2) = 45.000000 deg"
   },
   {
    "letter": "H",
    "identity": "chi(z) = sin(beta) cos(beta) = 2Hz/(4z^2+H^2) (definition, full height)",
    "expected": 0.0,
    "actual": 2.220446049250313e-16,
    "abs_error": 2.220446049250313e-16,
    "ok": true,
    "note": ""
   },
   {
    "letter": "H",
    "identity": "<chi> = (1/H) integral_0^H chi dz = ln(5)/4",
    "expected": 0.40235947810852507,
    "actual": 0.4023594781085251,
    "abs_error": 5.551115123125783e-17,
    "ok": true,
    "note": "ln(5)/4 = 0.402359478109 (quad quadrature)"
   },
   {
    "letter": "H",
    "identity": "|F_z|/|F_theta| = chi/sin^2(beta) = cot(beta) = 2z/H",
    "expected": 0.0,
    "actual": 1.1102230246251565e-15,
    "abs_error": 1.1102230246251565e-15,
    "ok": true,
    "note": "force parity at z = H/2; <cot(beta)> = 1 exactly"
   },
   {
    "letter": "H",
    "identity": "Frenet-Serret kappa: closed form = FD geometry (theta = k_h H/2)",
    "expected": 0.0,
    "actual": 8.551882905790795e-08,
    "abs_error": 8.551882905790795e-08,
    "ok": true,
    "note": "kappa = 0.004900919 1/m"
   },
   {
    "letter": "H",
    "identity": "Frenet-Serret tau: closed form = FD geometry (theta = k_h H/2)",
    "expected": 0.0,
    "actual": 7.770052052315038e-07,
    "abs_error": 7.770052052315038e-07,
    "ok": true,
    "note": "tau = 0.004978880 1/m; tau/kappa = 1.015907 (Lanconet)"
   },
   {
    "letter": "T2",
    "identity": "L_helix: closed form = quadrature",
    "expected": 1788.1326207153897,
    "actual": 1788.132620715344,
    "abs_error": 4.5702108764089644e-11,
    "ok": true,
    "note": "L = 1788.133 m against the straight axis 1218.512 m"
   },
   {
    "letter": "T2",
    "identity": "|A2(z,t)| = z tan(alpha) for all t (corkscrew envelope = base envelope)",
    "expected": 0.0,
    "actual": 2.842170943040401e-14,
    "abs_error": 2.842170943040401e-14,
    "ok": true,
    "note": ""
   },
   {
    "letter": "NS",
    "identity": "r_peak/R_c = sqrt(x*), x*: e^x = 1+2x (Burgers-Rott 1.1209)",
    "expected": 1.1209064227785341,
    "actual": 1.1209064227785341,
    "abs_error": 0.0,
    "ok": true,
    "note": "x* = 1.256431208626170"
   },
   {
    "letter": "NS",
    "identity": "R_c^2(t) = R_c0^2 + 4 nu t (viscous core diffusion)",
    "expected": 46.36809247747852,
    "actual": 46.36809247747852,
    "abs_error": 0.0,
    "ok": true,
    "note": ""
   },
   {
    "letter": "W",
    "identity": "Omega_p = kappa_w Gamma1/(2 pi R1^2) = 0.2626056561016273 rad/s (design)",
    "expected": 0.2626056561016273,
    "actual": 0.2626056561016273,
    "abs_error": 0.0,
    "ok": true,
    "note": "T_wobble = 23.9263 s"
   },
   {
    "letter": "phi",
    "identity": "Gamma2/Gamma1 = 1/phi",
    "expected": 0.6180339887498948,
    "actual": 0.6180339887498948,
    "abs_error": 0.0,
    "ok": true,
    "note": ""
   },
   {
    "letter": "phi",
    "identity": "chi, cot(beta), k_h H, tan(alpha), Gamma2/Gamma1, n_res invariant on SCALE in {1, phi, phi^2}",
    "expected": 0.0,
    "actual": 1.1102230246251565e-16,
    "abs_error": 1.1102230246251565e-16,
    "ok": true,
    "note": "the wobble period scales as x phi: 23.93 -> 38.71 -> 62.64 s"
   },
   {
    "letter": "K",
    "identity": "omega_1 = (2 S_theta/pi_L^2) ln(1/Pi_a) sin^2(pi/(2N)) = 1.2862070369784493 rad/s",
    "expected": 1.2862070369784493,
    "actual": 1.2862070369784488,
    "abs_error": 4.440892098500626e-16,
    "ok": true,
    "note": "S_theta = V/R exact ratio; N = 30"
   },
   {
    "letter": "K",
    "identity": "gamma_pi = n_theta C_n V Pi_a ln(1+Pi_l)/(pi R Pi_l) = 1.3728838912813e-3 1/s",
    "expected": 0.0013728838912813,
    "actual": 0.0013728838912813,
    "abs_error": 0.0,
    "ok": true,
    "note": "Q1 = omega_1/gamma = 936.8651"
   },
   {
    "letter": "K",
    "identity": "n_res = k_h H/pi = 2/(pi tan(alpha)) in (3, 4) -- off resonance with n = 1",
    "expected": 3.5,
    "actual": 3.5,
    "abs_error": 0.0,
    "ok": true,
    "note": "n_res = 3.610450"
   },
   {
    "letter": "H",
    "identity": "0 < w_cs(z) <= chi_max max(u_theta2) = (1/2) u_theta2(0) (exact bound)",
    "expected": 1.0,
    "actual": 1.0,
    "abs_error": 0.0,
    "ok": true,
    "note": "max w_cs = 33.726 m/s at z/H = 0.420; bound 0.5 u_theta2(0) = 41.430 m/s"
   }
  ],
  "all_ok": true,
  "n_checks": 17
 }
}""",
    "vortex_core.json" => raw"""{
  "interpretation": "Intervention coefficients are user-set hypothetical closures. Their effect demonstrates the consequences of the assumed ODE only.",
  "modes": [
    0,
    1,
    2,
    3,
    4,
    5
  ],
  "profiles": {
    "lamb_oseen": {
      "axisymmetric_sign_test": "no-negative-region-detected",
      "min_rayleigh_discriminant": 5.561066703121862e-12,
      "negative_fraction": 0.0,
      "profile": "lamb_oseen",
      "warning": "A local sign diagnostic is not a complete stability proof."
    },
    "rankine": {
      "axisymmetric_sign_test": "no-negative-region-detected",
      "min_rayleigh_discriminant": 0.0,
      "negative_fraction": 0.0,
      "profile": "rankine",
      "warning": "A local sign diagnostic is not a complete stability proof."
    }
  },
  "scenarios": {
    "all_hypothetical_structures": {
      "classification": {
        "0": "growing",
        "1": "decaying",
        "2": "growing",
        "3": "decaying",
        "4": "decaying",
        "5": "decaying"
      },
      "growth_rates": {
        "0": 0.06799999999999999,
        "1": -0.013999999999999974,
        "2": 0.07,
        "3": -0.01999999999999999,
        "4": -0.10400000000000001,
        "5": -0.212
      },
      "max_growth_rate": 0.07,
      "parameters": {
        "axial_wavenumber": 1.0,
        "azimuthal_fastener_damping": 0.06,
        "base_growth": 0.16,
        "helix_damping": 0.05,
        "helix_to_m1": 0.02,
        "needle_damping": 0.12,
        "ring_damping": 0.08,
        "ring_to_m2": 0.03,
        "viscosity": 0.012
      }
    },
    "control": {
      "classification": {
        "0": "growing",
        "1": "growing",
        "2": "growing",
        "3": "growing",
        "4": "decaying",
        "5": "decaying"
      },
      "growth_rates": {
        "0": 0.148,
        "1": 0.136,
        "2": 0.1,
        "3": 0.04000000000000001,
        "4": -0.04400000000000001,
        "5": -0.152
      },
      "max_growth_rate": 0.148,
      "parameters": {
        "axial_wavenumber": 1.0,
        "azimuthal_fastener_damping": 0.0,
        "base_growth": 0.16,
        "helix_damping": 0.0,
        "helix_to_m1": 0.0,
        "needle_damping": 0.0,
        "ring_damping": 0.0,
        "ring_to_m2": 0.0,
        "viscosity": 0.012
      }
    },
    "needles_only": {
      "classification": {
        "0": "growing",
        "1": "growing",
        "2": "growing",
        "3": "growing",
        "4": "decaying",
        "5": "decaying"
      },
      "growth_rates": {
        "0": 0.148,
        "1": 0.016000000000000014,
        "2": 0.1,
        "3": 0.04000000000000001,
        "4": -0.04400000000000001,
        "5": -0.152
      },
      "max_growth_rate": 0.148,
      "parameters": {
        "axial_wavenumber": 1.0,
        "azimuthal_fastener_damping": 0.0,
        "base_growth": 0.16,
        "helix_damping": 0.0,
        "helix_to_m1": 0.0,
        "needle_damping": 0.12,
        "ring_damping": 0.0,
        "ring_to_m2": 0.0,
        "viscosity": 0.012
      }
    },
    "needles_rings": {
      "classification": {
        "0": "growing",
        "1": "growing",
        "2": "growing",
        "3": "growing",
        "4": "decaying",
        "5": "decaying"
      },
      "growth_rates": {
        "0": 0.06799999999999999,
        "1": 0.016000000000000014,
        "2": 0.13,
        "3": 0.04000000000000001,
        "4": -0.04400000000000001,
        "5": -0.152
      },
      "max_growth_rate": 0.13,
      "parameters": {
        "axial_wavenumber": 1.0,
        "azimuthal_fastener_damping": 0.0,
        "base_growth": 0.16,
        "helix_damping": 0.0,
        "helix_to_m1": 0.0,
        "needle_damping": 0.12,
        "ring_damping": 0.08,
        "ring_to_m2": 0.03,
        "viscosity": 0.012
      }
    },
    "needles_rings_helix": {
      "classification": {
        "0": "growing",
        "1": "decaying",
        "2": "growing",
        "3": "growing",
        "4": "decaying",
        "5": "decaying"
      },
      "growth_rates": {
        "0": 0.06799999999999999,
        "1": -0.013999999999999974,
        "2": 0.13,
        "3": 0.04000000000000001,
        "4": -0.04400000000000001,
        "5": -0.152
      },
      "max_growth_rate": 0.13,
      "parameters": {
        "axial_wavenumber": 1.0,
        "azimuthal_fastener_damping": 0.0,
        "base_growth": 0.16,
        "helix_damping": 0.05,
        "helix_to_m1": 0.02,
        "needle_damping": 0.12,
        "ring_damping": 0.08,
        "ring_to_m2": 0.03,
        "viscosity": 0.012
      }
    }
  },
  "scope": "reduced-order sensitivity experiment; not DNS or measured tornado physics",
  "scope_note": "Reduced-order sensitivity harness: the modal closure sigma_m = g0 - nu(k^2+m^2) - d_m + cross_m is a declared experiment parameterization; the structure coefficients (needles, rings, helical ties, azimuthal fasteners) enter the rates as the declared damping terms."
}
""",
)

const _DATA_SHA256 = Dict{String,String}(
    "experiment.json" => "17e0706fc686cdb07138bf65c3c7426c3544354fc3d1dbd454d1576227bb6785",
    "master_equation_assembly.json" => "eb6f7ab846b25d153628fd46b3b92b016ea949b5412c39d64b3626f069cdf3e5",
    "pi_antenna.json" => "e7362bc3ebb9911217fe69fc12847c936f4fcf3b6e5f3643e55d5349dcb4beb7",
    "radial_fit.json" => "1a641f26fdab9776c2724305fecc325134427432b6ef086db2deeef29f27d2d6",
    "tornado_state.json" => "1c150eb404e02f192aa588132ad00e5152d9f4739aa6fbb6660f5b3f25c4cb8f",
    "two_cylinder_corkscrew.json" => "240133906ce0c1e05488ba95998532c2b447b30f03cd75cd79adbab6ddb7484f",
    "vortex_core.json" => "0266bdc8857360f2229db5cc54328d6b57209c441b74fcfee2073b1e4398454b",
)


const _DATA_DIR_REF = Ref{String}("")

"""
    default_data_dir()

Materialize the embedded protocols once and return their directory.

~RU~
Материализовать встроенные протоколы один раз и вернуть их каталог.
"""
function default_data_dir()
    if _DATA_DIR_REF[] == ""
        d = mktempdir(; prefix="tornado_all_in_one_jl_data_")
        for name in sort(collect(keys(_DATA_JSONS)))
            open(joinpath(d, name), "w") do fh
                write(fh, _DATA_JSONS[name])
            end
        end
        _DATA_DIR_REF[] = d
    end
    return _DATA_DIR_REF[]
end

"""
    verify_embedded_data()

SHA-256 gate over all embedded protocols (returns the report dict).

~RU~
Контроль SHA-256 по всем встроенным протоколам (возвращает словарь-отчёт).
"""
function verify_embedded_data()
    data_dir = default_data_dir()
    rows = Dict{String,Any}[]
    ok_all = true
    for name in sort(collect(keys(_DATA_JSONS)))
        digest = bytes2hex(sha256(read(joinpath(data_dir, name), String)))
        expected = _DATA_SHA256[name]
        ok = digest == expected
        ok_all = ok_all && ok
        push!(rows, Dict{String,Any}("file" => name, "sha256" => digest,
                                     "expected" => expected, "ok" => ok,
                                     "bytes" => filesize(joinpath(data_dir, name))))
    end
    if !ok_all
        bad = join([r["file"] for r in rows if !r["ok"]], ", ")
        error("embedded anchor integrity FAILED for: " * bad)
    end
    return Dict{String,Any}("ok" => ok_all, "rows" => rows, "dir" => data_dir)
end

"""
    _deep_compare!(out, expected, actual, path; rel_tol=1e-9)

Numeric-tolerant deep comparison of a regenerated artifact against the
committed anchor (the honest check: byte identity of a regenerated
protocol is trivially satisfied only by the machine that committed it;
the VALUE comparison is the falsifiable one).

~RU~
Численно-толерантное глубокое сравнение пересобранного артефакта с
зафиксированным якорем (честная проверка: байт-в-байт совпадение
тривиально только на машине, сделавшей коммит; фальсифицируемо именно
сравнение ЗНАЧЕНИЙ).
"""
function _deep_compare!(out::Vector{Dict{String,Any}}, expected, actual,
                        path::String; rel_tol::Float64=1e-9)
    if expected isa AbstractDict && actual isa AbstractDict
        for key in keys(expected)
            if !haskey(actual, key)
                push!(out, Dict{String,Any}("path" => path * "/" * String(key),
                                            "kind" => "missing_key",
                                            "expected" => expected[key],
                                            "actual" => nothing, "rel" => nothing,
                                            "ok" => false))
            else
                _deep_compare!(out, expected[key], actual[key],
                               path * "/" * String(key); rel_tol=rel_tol)
            end
        end
        for key in keys(actual)
            if !haskey(expected, key)
                push!(out, Dict{String,Any}("path" => path * "/" * String(key),
                                            "kind" => "extra_key",
                                            "expected" => nothing,
                                            "actual" => actual[key],
                                            "rel" => nothing, "ok" => false))
            end
        end
        return
    end
    if expected isa AbstractVector && actual isa AbstractVector
        if length(expected) != length(actual)
            push!(out, Dict{String,Any}("path" => path, "kind" => "length",
                                        "expected" => length(expected),
                                        "actual" => length(actual),
                                        "rel" => nothing, "ok" => false))
            return
        end
        for i in 1:length(expected)
            _deep_compare!(out, expected[i], actual[i],
                           @sprintf("%s[%d]", path, i - 1); rel_tol=rel_tol)
        end
        return
    end
    if (expected isa Bool) || (actual isa Bool)
        push!(out, Dict{String,Any}("path" => path, "kind" => "value",
                                    "expected" => expected, "actual" => actual,
                                    "rel" => nothing,
                                    "ok" => (expected == actual)))
        return
    end
    if (expected isa Real) && (actual isa Real)
        diff = abs(Float64(expected) - Float64(actual))
        den = max(abs(Float64(expected)), 1e-300)
        rel = diff / den
        # two-tier: relative for ordinary magnitudes, absolute for the
        # roundoff-scale quantities the checks themselves report
        ok = (rel <= rel_tol) || (diff <= 1e-9)
        push!(out, Dict{String,Any}("path" => path, "kind" => "number",
                                    "expected" => expected, "actual" => actual,
                                    "rel" => rel, "ok" => ok))
        return
    end
    if expected === nothing && actual === nothing
        push!(out, Dict{String,Any}("path" => path, "kind" => "value",
                                    "expected" => nothing, "actual" => nothing,
                                    "rel" => nothing, "ok" => true))
        return
    end
    push!(out, Dict{String,Any}("path" => path, "kind" => "value",
                                "expected" => expected, "actual" => actual,
                                "rel" => nothing, "ok" => (expected == actual)))
end

"""
    check_regenerated_matches_committed()

Rebuild both anchor artifacts from code and compare them with the
committed embedded copies (value-level, rel tol 1e-9).

~RU~
Пересобрать оба якорных артефакта из кода и сравнить их со встроенными
зафиксированными копиями (по значениям, относительный допуск 1e-9).
"""
function check_regenerated_matches_committed()
    data_dir = default_data_dir()
    p = CorkscrewParams()
    k = ControlVector()
    results = Dict{String,Any}()
    for (name, builder) in ((PROTOCOL_NAME, () -> build_protocol(p)),
                            ("master_equation_assembly.json",
                             () -> build_assembly(data_dir, k)))
        committed = jsonparse(_DATA_JSONS[name])
        regenerated = builder()
        out = Dict{String,Any}[]
        _deep_compare!(out, committed, regenerated, name)
        bad = [r for r in out if !r["ok"]]
        worst_rel = 0.0
        for r in out
            if r["rel"] !== nothing
                worst_rel = max(worst_rel, Float64(r["rel"]))
            end
        end
        results[name] = Dict{String,Any}("n_compared" => length(out),
                                         "n_bad" => length(bad),
                                         "ok" => isempty(bad),
                                         "worst_rel" => worst_rel,
                                         "bad" => bad[1:min(end, 8)])
    end
    return results
end

# =========================================================================
# SECTION 6. The Julia clone native stage.
#
# In the Python original this section embeds the julia_torlab tree and
# spawns ``julia`` to run it when available. In this file the clone IS the
# program: the stage runs the file's own Julia-native verification stack
# (the same identities, the same 50-check unified task). The embedded
# protocols and the SHA256SUMS manifest still travel with the file and can
# be extracted with ``--data-out DIR``.
#
# ~RU~
# В Python-оригинале эта секция встраивает дерево julia_torlab и запускает
# его отдельным процессом julia. Здесь клон -- сама программа: этап
# выполняет собственную Julia-стек проверок этого файла (те же тождества,
# та же единая задача на 50 проверок). Встроенные протоколы и манифест
# SHA256SUMS по-прежнему едут с файлом и извлекаются флагом --data-out.
# =========================================================================

"""
    run_julia_stage()

The native clone stage: report the Julia runtime and run the built-in
compact verification identities of the clone (a cheap smoke proof that
the numerical layer is healthy).

~RU~
Нативный этап клона: сообщить версию Julia и выполнить встроенную
компактную проверку тождеств клона (быстрое доказательство здоровья
численного слоя).
"""
function run_julia_stage()
    checks = Tuple{String,Bool,Float64}[]
    p = CorkscrewParams()
    # 1. helix length closed form vs the own trapezoid quadrature
    L_closed = helix_length(p)
    L_quad = helix_length_quadrature(p, 100_001)
    push!(checks, ("helix length closed form = quadrature",
                   abs(L_closed - L_quad) < 1e-6, abs(L_closed - L_quad)))
    # 2. mean chirality == ln(5)/4
    push!(checks, ("mean chirality == ln(5)/4",
                   abs(mean_chirality(p) - log(5.0) / 4.0) < 1e-15,
                   abs(mean_chirality(p) - log(5.0) / 4.0)))
    # 3. chirality peak chi(H/2) == 1/2
    push!(checks, ("chi(H/2) == 1/2 (beta* = 45 deg)",
                   abs(chirality([p.H / 2.0], p)[1] - 0.5) < 1e-12,
                   abs(chirality([p.H / 2.0], p)[1] - 0.5)))
    # 4. core diffusion law vs the RK4 dense solve
    ode = core_diffusion_ode_check(p, 120.0)
    push!(checks, ("R_c^2 = R_c0^2 + 4 nu t (RK4 dense)",
                   ode["ok"], Float64(ode["max_abs_error_m"])))
    # 5. FFT round trip on a 96-point grid (the mixed-radix layer)
    A = [sin(0.01 * i) * cos(0.02 * j) for i in 1:96, j in 1:96]
    F = fft2(A)
    B = real.(ifft2(F))
    err_fft = maximum(abs.(A .- B))
    push!(checks, ("FFT round trip 96x96 (mixed radix)", err_fft < 1e-10, err_fft))
    ok_all = all(c[2] for c in checks)
    return Dict{String,Any}("julia_version" => string(VERSION),
                            "checks" => checks, "ok" => ok_all)
end

"Kinematic viscosity of the dimensionless master equation: nu = 1/Re.
The ``reynolds`` knob participates in every engine run: the four
standalone engines receive ``nu = 1/Re`` exactly as the master-equation
statement ``nu = 1/Re`` promises.

~RU~
Кинематическая вязкость безразмерного мастер-уравнения: nu = 1/Re.
Ручка масштаба reynolds участвует во всех прогонах движков: четыре
самостоятельных движка получают nu = 1/Re, как и заявлено в
мастер-уравнении."
function effective_nu(reynolds::Real)
    re = Float64(reynolds)
    re <= 0.0 && error("reynolds must be positive, got $(repr(re))")
    return 1.0 / re
end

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

# =========================================================================
# SECTION 8. Entry point: one command -- the full result.
#
#   julia tornado_all_in_one.jl                 # everything, exit code 0/1
#   julia tornado_all_in_one.jl --verify-all    # the unified task only
#   julia tornado_all_in_one.jl --benchmark     # model vs observed anchors
#   julia tornado_all_in_one.jl --legacy        # build + verify + write anchors
#   julia tornado_all_in_one.jl --engines       # the four physics engines
#   julia tornado_all_in_one.jl --selftest      # the regression suite only
#   julia tornado_all_in_one.jl --julia         # the native clone smoke stage
#   julia tornado_all_in_one.jl --data-out DIR  # extract the embedded protocols
# =========================================================================

const _HELP_TEXT = """
TORNADO MASTER EQUATION LAB -- all-in-one single file (Julia), zero external
dependencies: unified verification (50 checks), four physics engines,
regression suite, embedded anchor protocols with the SHA-256 gate.

Usage:
  julia tornado_all_in_one.jl                 everything, exit code 0/1
  julia tornado_all_in_one.jl --verify-all    the unified task only
  julia tornado_all_in_one.jl --benchmark     print the empirical benchmark only
  julia tornado_all_in_one.jl --legacy        build + verify + write anchor
                                              artifacts into a private directory
  julia tornado_all_in_one.jl --engines       run the four standalone engines
  julia tornado_all_in_one.jl --engine-seconds N   model seconds for --engines (default 10)
  julia tornado_all_in_one.jl --selftest      run the regression self-test suite only
  julia tornado_all_in_one.jl --julia         the native Julia clone smoke stage
  julia tornado_all_in_one.jl --data-dir DIR  override the embedded anchors with an
                                              external directory (corruption tests)
  julia tornado_all_in_one.jl --data-out DIR  extract the embedded protocols and
                                              the SHA256SUMS manifest into DIR and exit
  julia tornado_all_in_one.jl --scale NAME=VALUE   override a scalable knob (repeatable),
                                                   e.g. --scale si_grid_nr=160
  julia tornado_all_in_one.jl --json PATH     write the JSON report to PATH
  julia tornado_all_in_one.jl --no-selftest   skip the self-test suite in the default run
  julia tornado_all_in_one.jl --no-julia      skip the native clone stage in the default run
  julia tornado_all_in_one.jl --write-anchors with --legacy: allow rewriting differing anchors
  julia tornado_all_in_one.jl --help          this help

~RU~
ЛАБОРАТОРИЯ МАСТЕР-УРАВНЕНИЯ ТОРНАДО -- один файл (Julia), ноль внешних
зависимостей: единая проверка (50 проверок), четыре физических движка,
набор регрессионных селфтестов, встроенные якорные протоколы с
SHA-256-гейтом.

Использование:
  julia tornado_all_in_one.jl                 всё, код выхода 0/1
  julia tornado_all_in_one.jl --verify-all    только единая задача
  julia tornado_all_in_one.jl --benchmark     только эмпирический бенчмарк
  julia tornado_all_in_one.jl --legacy        собрать + проверить + записать якоря
  julia tornado_all_in_one.jl --engines       четыре самостоятельных движка
  julia tornado_all_in_one.jl --selftest      только селфтесты
  julia tornado_all_in_one.jl --data-out DIR  извлечь встроенные протоколы
  julia tornado_all_in_one.jl --scale NAME=VALUE  переопределить ручку масштаба
  julia tornado_all_in_one.jl --help          эта справка
"""

# ---------------------------------------------------------------------------
# argument parsing (the argparse subset the runner needs)
# ---------------------------------------------------------------------------
mutable struct _Args
    data_dir::Union{String,Nothing}
    data_out::Union{String,Nothing}
    verify_all::Bool
    benchmark::Bool
    legacy::Bool
    write_anchors::Bool
    engines::Bool
    engine_seconds::Int
    selftest::Bool
    no_selftest::Bool
    julia::Bool
    no_julia::Bool
    scale::Vector{String}
    json::Union{String,Nothing}
    help::Bool
end

_Args() = _Args(nothing, nothing, false, false, false, false, false, 10,
                false, false, false, false, String[], nothing, false)

_parse_args(argv::Vector{String}) = begin
    a = _Args()
    i = 1
    while i <= length(argv)
        arg = argv[i]
        if arg == "--data-dir" && i < length(argv)
            a.data_dir = argv[i+1]; i += 2
        elseif arg == "--data-out" && i < length(argv)
            a.data_out = argv[i+1]; i += 2
        elseif arg == "--verify-all"
            a.verify_all = true; i += 1
        elseif arg == "--benchmark"
            a.benchmark = true; i += 1
        elseif arg == "--legacy"
            a.legacy = true; i += 1
        elseif arg == "--write-anchors"
            a.write_anchors = true; i += 1
        elseif arg == "--engines"
            a.engines = true; i += 1
        elseif arg == "--engine-seconds" && i < length(argv)
            a.engine_seconds = parse(Int, argv[i+1]); i += 2
        elseif arg == "--selftest"
            a.selftest = true; i += 1
        elseif arg == "--no-selftest"
            a.no_selftest = true; i += 1
        elseif arg == "--julia"
            a.julia = true; i += 1
        elseif arg == "--no-julia"
            a.no_julia = true; i += 1
        elseif arg == "--scale" && i < length(argv)
            push!(a.scale, argv[i+1]); i += 2
        elseif arg == "--json" && i < length(argv)
            a.json = argv[i+1]; i += 2
        elseif arg == "--help" || arg == "-h"
            a.help = true; i += 1
        else
            error("argparse error: unrecognized argument: $arg " *
                  "(see --help)")
        end
    end
    return a
end

_run_engines_stage(seconds::Int; seed::Int=42, nu::Float64=1.0) = begin
    res = run_engine_comparison(seconds=seconds, seed=seed, nu=nu)
    for line in comparison_console_table(res)
        println(line)
    end
    return res
end

"""
    main_impl(argv) -> Int

The staged runner; returns the process exit code (0/1) instead of
exiting, so the self-tests can call it in-process.

~RU~
Постадийный запуск; возвращает код выхода процесса (0/1) вместо вызова
exit, чтобы селфтесты могли звать его внутри процесса.
"""
function main_impl(argv::Vector{String}=String[])::Int
    local args::_Args
    try
        args = _parse_args(argv)
    catch exc
        println(stderr, sprint(showerror, exc))
        return 2
    end

    if args.help
        print(_HELP_TEXT)
        return 0
    end

    actions = [args.verify_all, args.benchmark, args.legacy, args.engines,
               args.selftest, args.data_out !== nothing]
    default_run = !any(actions)

    local prof::ScalingProfile
    try
        prof = scaling_profile_from_pairs(args.scale)
    catch exc
        println(stderr, "argparse error: ", sprint(showerror, exc))
        return 2
    end

    report = Dict{String,Any}("runner" => RUNNER_VERSION,
                              "julia" => string(VERSION))
    verdicts = Bool[]

    # -- extract-only mode ------------------------------------------------
    if args.data_out !== nothing
        out = args.data_out
        mkpath(joinpath(out, "data"))
        data_dir = default_data_dir()
        for name in sort(collect(keys(_DATA_JSONS)))
            open(joinpath(out, "data", name), "w") do fh
                write(fh, _DATA_JSONS[name])
            end
        end
        gate = verify_embedded_data()
        open(joinpath(out, "SHA256SUMS.txt"), "w") do fh
            for r in gate["rows"]
                println(fh, r["sha256"], "  data/", r["file"])
            end
        end
        println("extracted: $out (data/ + SHA256SUMS.txt)")
        return 0
    end

    # -- data integrity gate ----------------------------------------------
    data_dir = args.data_dir === nothing ? default_data_dir() : args.data_dir
    embedded = args.data_dir === nothing
    if embedded
        println("DATA INTEGRITY: verifying the 7 embedded anchor protocols ...")
        gate = verify_embedded_data()
        println("  SHA-256 gate: ALL OK ($(length(gate["rows"])) files, " *
                "$(sum(r["bytes"] for r in gate["rows"])) bytes total)")
        report["data_integrity"] = Dict{String,Any}(
            "ok" => true, "files" => [r["file"] for r in gate["rows"]])
        push!(verdicts, true)
    end

    # -- benchmark ---------------------------------------------------------
    if args.benchmark
        println("\nEMPIRICAL BENCHMARK: model vs observed anchors ...")
        bench = empirical_benchmark(data_dir)
        print_benchmark(bench)
        report["benchmark"] = Dict{String,Any}("all_ok" => bench["all_ok"],
                                               "n_rows" => length(bench["rows"]))
        push!(verdicts, bench["all_ok"])
        return bench["all_ok"] ? 0 : 1
    end

    # -- legacy build+write --------------------------------------------------
    if args.legacy
        println("\nLEGACY RUN: build + verify + write anchor artifacts ...")
        out_text = _capture_stdout() do
            _legacy_run(data_dir; write=true, force=args.write_anchors)
        end
        print(out_text)
        ok = occursin("all_ok = true", out_text)
        report["legacy"] = Dict{String,Any}("ok" => ok)
        push!(verdicts, ok)
        return ok ? 0 : 1
    end

    # -- unified task --------------------------------------------------------
    if args.verify_all || default_run
        rep = unified_task(data_dir, prof, ControlVector())
        report["unified_task"] = Dict{String,Any}(
            "all_ok" => rep["all_ok"],
            "corkscrew" => rep["corkscrew"],
            "letters" => rep["letters"],
            "precise_solvers" => rep["precise_solvers"],
            "si_field" => rep["si_field"],
            "empirical_benchmark" => Dict{String,Any}(
                "all_ok" => rep["empirical_benchmark"]["all_ok"],
                "n_rows" => length(rep["empirical_benchmark"]["rows"])))
        push!(verdicts, rep["all_ok"])
        if args.verify_all
            return rep["all_ok"] ? 0 : 1
        end
    end

    # -- engines -------------------------------------------------------------
    if args.engines || default_run
        println("\nPHYSICS ENGINES: four independent formulations, one environment " *
                "(u_max=30 m/s, rc0=35 m, nu=1/Re) ...")
        seconds = max(1, Int(args.engine_seconds))
        eng = _run_engines_stage(seconds)
        report["engines"] = Dict{String,Any}("consensus" => eng["consensus"])
        push!(verdicts, abs(Float64(eng["consensus"]["spectral_core_law_ratio"]) - 1.0) < 0.05)
    end

    # -- self-tests ------------------------------------------------------------
    if args.selftest || (default_run && !args.no_selftest)
        println("\nSELF-TESTS: one check per regression ($(length(_SELFTESTS)) checks) ...")
        st = run_selftests()
        println("  self-tests: $(st["n_tests"] - st["n_failed"])/$(st["n_tests"]) PASS" *
                (st["all_ok"] ? "" : "  <-- FAILURES PRESENT"))
        report["selftests"] = Dict{String,Any}("all_ok" => st["all_ok"],
                                               "n_tests" => st["n_tests"],
                                               "n_failed" => st["n_failed"])
        push!(verdicts, st["all_ok"])
        if args.selftest
            return st["all_ok"] ? 0 : 1
        end
    end

    # -- Julia clone (native stage) ------------------------------------------
    if args.julia || (default_run && !args.no_julia)
        println("\nJULIA CLONE (native single-file stage, zero external deps) ...")
        jl = run_julia_stage()
        for (identity, ok, err) in jl["checks"]
            flag = ok ? "OK " : "FAIL"
            @printf("    [%s] %-44s err=%.3e\n", flag, identity, err)
        end
        println("  julia native stage: ", jl["ok"] ? "ALL OK" : "FAILURES",
                "  (julia ", jl["julia_version"], "; the clone travels as this file)")
        report["julia"] = Dict{String,Any}("ran" => true, "ok" => jl["ok"])
        push!(verdicts, jl["ok"])
    end

    all_ok = isempty(verdicts) ? true : all(verdicts)
    report["all_ok"] = all_ok
    if args.json !== nothing
        open(args.json, "w") do fh
            write(fh, jsonwrite(report; indent=1))
        end
        println("\nreport: ", args.json)
    end
    println("\nTORNADO ALL-IN-ONE RESULT: ", all_ok ? "ALL OK" : "FAILURES PRESENT")
    return all_ok ? 0 : 1
end

"""
    main(argv=ARGS)

CLI entry: run `main_impl` and exit with its code.

~RU~
Точка входа CLI: запускает main_impl и выходит с её кодом.
"""
function main(argv::Vector{String}=ARGS)
    exit(main_impl(argv))
end

# script execution (include-safe: running via `julia tornado_all_in_one.jl`)
if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
