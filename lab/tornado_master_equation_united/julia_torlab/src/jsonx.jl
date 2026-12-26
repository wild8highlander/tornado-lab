# =====================================================================
# TorLab.jsonx -- minimal JSON reader/writer, zero external dependencies.
# English: enough JSON for the five configs, the anchors and the run
# artifacts: objects, arrays, strings (full escape handling), numbers,
# booleans and null. The writer emits UTF-8 with escaped control
# characters and sorted object keys (deterministic output).
# ~RU~
# TorLab.jsonx -- минимальный JSON-ридер/райтер без внешних зависимостей.
# Достаточно JSON для пяти конфигов, якорей и артефактов прогона: объекты,
# массивы, строки (полная обработка escape-ов), числа, булевы значения и
# null. Райтер пишет UTF-8 с экранированием управляющих символов и
# отсортированными ключами (детерминированный вывод).
# =====================================================================

module jsonx

export jsonparse, jsonwrite

# ---------------------------------------------------------------------
# reader
# ---------------------------------------------------------------------

mutable struct _Parser
    s::String
    i::Int
end

_peek(p::_Parser) = p.i <= ncodeunits(p.s) ? codeunit(p.s, p.i) : 0x00

function _skip_ws!(p::_Parser)
    while p.i <= ncodeunits(p.s)
        c = codeunit(p.s, p.i)
        (c == 0x20 || c == 0x09 || c == 0x0a || c == 0x0d) || break
        p.i += 1
    end
end

function _expect!(p::_Parser, c::UInt8)
    _skip_ws!(p)
    _peek(p) == c || error("JSON: ожидался '$(Char(c))' на позиции $(p.i)")
    p.i += 1
end

function _string!(p::_Parser)::String
    _expect!(p, UInt8('"'))
    io = IOBuffer()
    while true
        p.i <= ncodeunits(p.s) || error("JSON: незакрытая строка")
        c = codeunit(p.s, p.i)
        p.i += 1
        if c == UInt8('"')
            break
        elseif c == UInt8('\\')
            p.i <= ncodeunits(p.s) || error("JSON: обрыв escape")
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
                # surrogate pairs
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
                error("JSON: неизвестный escape \\$(Char(e))")
            end
        else
            write(io, c)
        end
    end
    return String(take!(io))
end

function _number!(p::_Parser)::Real
    _skip_ws!(p)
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
    isempty(token) && error("JSON: ожидалось число на позиции $start")
    return isfloat ? parse(Float64, token) : parse(Int64, token)
end

function _value!(p::_Parser)
    _skip_ws!(p)
    c = _peek(p)
    if c == UInt8('{')
        p.i += 1
        d = Dict{String,Any}()
        _skip_ws!(p)
        if _peek(p) == UInt8('}')
            p.i += 1
            return d
        end
        while true
            k = _string!(p)
            _expect!(p, UInt8(':'))
            d[k] = _value!(p)
            _skip_ws!(p)
            n = _peek(p)
            if n == UInt8(',')
                p.i += 1
            elseif n == UInt8('}')
                p.i += 1
                return d
            else
                error("JSON: ожидался ',' или '}' на позиции $(p.i)")
            end
        end
    elseif c == UInt8('[')
        p.i += 1
        v = Any[]
        _skip_ws!(p)
        if _peek(p) == UInt8(']')
            p.i += 1
            return v
        end
        while true
            push!(v, _value!(p))
            _skip_ws!(p)
            n = _peek(p)
            if n == UInt8(',')
                p.i += 1
            elseif n == UInt8(']')
                p.i += 1
                return v
            else
                error("JSON: ожидался ',' или ']' на позиции $(p.i)")
            end
        end
    elseif c == UInt8('"')
        return _string!(p)
    elseif c == UInt8('t')
        startswith(SubString(p.s, p.i, p.i+3), "true") || error("JSON: мусор")
        p.i += 4
        return true
    elseif c == UInt8('f')
        startswith(SubString(p.s, p.i, p.i+4), "false") || error("JSON: мусор")
        p.i += 5
        return false
    elseif c == UInt8('n')
        startswith(SubString(p.s, p.i, p.i+3), "null") || error("JSON: мусор")
        p.i += 4
        return nothing
    else
        return _number!(p)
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
    p = _Parser(String(str), 1)
    v = _value!(p)
    _skip_ws!(p)
    p.i > ncodeunits(p.s) || error("JSON: лишние данные после документа")
    return v
end

# ---------------------------------------------------------------------
# writer
# ---------------------------------------------------------------------

_escape(c::Char) = c == '"' ? "\\\"" :
                    c == '\\' ? "\\\\" :
                    c == '\b' ? "\\b" :
                    c == '\f' ? "\\f" :
                    c == '\n' ? "\\n" :
                    c == '\r' ? "\\r" :
                    c == '\t' ? "\\t" :
                    c < ' ' ? string("\\u", lpad(string(UInt32(c); base=16), 4, "0")) :
                    string(c)

function _write(io::IOBuffer, x::AbstractString)
    print(io, '"')
    for ch in x
        print(io, _escape(ch))
    end
    print(io, '"')
end

_write(io::IOBuffer, x::Union{Int,Integer}) = print(io, Int64(x))
_write(io::IOBuffer, x::AbstractFloat) =
    isnan(x) || isinf(x) ? print(io, "\"", x, "\"") : print(io, Float64(x))
_write(io::IOBuffer, x::Bool) = print(io, x ? "true" : "false")
_write(io::IOBuffer, ::Nothing) = print(io, "null")

function _write(io::IOBuffer, x::Vector)
    print(io, '[')
    first = true
    for v in x
        first || print(io, ',')
        first = false
        _write(io, v)
    end
    print(io, ']')
end

function _write(io::IOBuffer, x::AbstractVector)
    print(io, '[')
    first = true
    for v in x
        first || print(io, ',')
        first = false
        _write(io, v)
    end
    print(io, ']')
end

function _write(io::IOBuffer, x::Union{Dict,AbstractDict})
    print(io, '{')
    first = true
    for k in sort!(collect(keys(x)); by=String)
        first || print(io, ',')
        first = false
        _write(io, String(k))
        print(io, ':')
        _write(io, x[k])
    end
    print(io, '}')
end

function _write(io::IOBuffer, x::NamedTuple)
    d = Dict{String,Any}()
    for (k, v) in pairs(x)
        d[String(k)] = v
    end
    _write(io, d)
end

_write(io::IOBuffer, x::Symbol) = _write(io, String(x))
_write(io::IOBuffer, ::Missing) = print(io, "null")

function _write(io::IOBuffer, x)
    _write(io, String(string(x)))  # graceful fallback for exotic leaves
end

"""
    jsonwrite(x; indent=1) -> String

Serialize Julia values to a JSON string (objects sorted, UTF-8,
NaN/Inf as strings, like the Python shell does).

~RU~
Сериализовать значения Julia в JSON-строку (ключи отсортированы, UTF-8,
NaN/Inf строками -- как и в Python-оболочке).
"""
function jsonwrite(x; indent::Int=1)::String
    io = IOBuffer()
    _write(io, x)
    return String(take!(io))
end

end # module jsonx
