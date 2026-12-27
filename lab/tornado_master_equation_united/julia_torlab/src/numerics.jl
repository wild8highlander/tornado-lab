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
