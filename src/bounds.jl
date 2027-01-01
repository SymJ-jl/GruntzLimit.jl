# ---------------------------------------------------------------------------
# Certified bounds of constants
# ---------------------------------------------------------------------------
# Adapted from SymbolicLimits.jl (src/gruntz/numeric.jl, v1.3.8), which vendors this
# package's code and added these bounds; MIT License, Copyright (c) 2024 Lilith Hafner.
# The permission notice of that license:
#
#   Permission is hereby granted, free of charge, to any person obtaining a copy of this
#   software and associated documentation files (the "Software"), to deal in the
#   Software without restriction, including without limitation the rights to use, copy,
#   modify, merge, publish, distribute, sublicense, and/or sell copies of the Software,
#   and to permit persons to whom the Software is furnished to do so, subject to the
#   following conditions: The above copyright notice and this permission notice shall
#   be included in all copies or substantial portions of the Software.
#
#   THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR IMPLIED,
#   INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY, FITNESS FOR A
#   PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT
#   HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION
#   OF CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE
#   SOFTWARE OR THE USE OR OTHER DEALINGS IN THE SOFTWARE.
#
# A constant's bounds are an interval [lo, hi] of BigFloats that contains it, computed
# with MPFR: each operation is correctly rounded to nearest, then stepped one ulp
# outward, so the interval encloses the exact value. `csign` and `zerostate` use them to
# decide a sign by proof; where the bounds do not decide it (a function without bounds
# here, or a zero the simplifier does not recognise) they fall back to `numval`.

const ConstantBounds = Tuple{BigFloat,BigFloat}
const BOUNDS_PRECISION = ScopedValue{Union{Nothing,Int}}(nothing)

bounds_precision() = (p = BOUNDS_PRECISION[]; p === nothing ? precision(BigFloat) : p)
bound_float(x, mode = RoundNearest) = BigFloat(x, mode; precision = bounds_precision())

# the MPFR library of Julia's BigFloat (on Julia 1.14 a lazily loaded library that is
# not found by name on Windows)
const libmpfr = Base.MPFR.libmpfr

# MPFR operations, rounded to nearest at the precision of their arguments
for (op, mpfr) in ((:bound_neg, :mpfr_neg), (:bound_exp, :mpfr_exp), (:bound_log, :mpfr_log),
                   (:bound_log1p, :mpfr_log1p), (:bound_atan, :mpfr_atan), (:bound_sin, :mpfr_sin),
                   (:bound_cos, :mpfr_cos), (:bound_erf, :mpfr_erf), (:bound_sqrt, :mpfr_sqrt))
    @eval function $op(x::BigFloat)
        z = BigFloat(; precision = precision(x))
        ccall(($(QuoteNode(mpfr)), libmpfr), Cint, (Ref{BigFloat}, Ref{BigFloat}, Cint), z, x, 0)
        z
    end
end
for (op, mpfr) in ((:bound_add, :mpfr_add), (:bound_sub, :mpfr_sub), (:bound_mul, :mpfr_mul),
                   (:bound_div, :mpfr_div), (:bound_pow, :mpfr_pow))
    @eval function $op(x::BigFloat, y::BigFloat)
        z = BigFloat(; precision = max(precision(x), precision(y)))
        ccall(($(QuoteNode(mpfr)), libmpfr), Cint, (Ref{BigFloat}, Ref{BigFloat}, Ref{BigFloat}, Cint), z, x, y, 0)
        z
    end
end
function bound_pow(x::BigFloat, n::BigInt)
    z = BigFloat(; precision = precision(x))
    ccall((:mpfr_pow_z, libmpfr), Cint, (Ref{BigFloat}, Ref{BigFloat}, Ref{BigInt}, Cint), z, x, n, 0)
    z
end
function bound_floor(x::BigFloat)
    z = BigFloat(; precision = precision(x))
    ccall((:mpfr_floor, libmpfr), Cint, (Ref{BigFloat}, Ref{BigFloat}), z, x)
    z
end
bound_abs(x::BigFloat) = signbit(x) ? bound_neg(x) : x

# one ulp outward: encloses a result rounded to nearest, also at underflow and overflow
lower(x::BigFloat) = prevfloat(x)
upper(x::BigFloat) = nextfloat(x)

constant_bounds(lo::BigFloat, hi::BigFloat) = isfinite(lo) && isfinite(hi) ? (lo, hi) : nothing

function add_bounds(a::ConstantBounds, b::ConstantBounds)
    a[1] == a[2] == 0 && return b
    b[1] == b[2] == 0 && return a
    constant_bounds(lower(bound_add(a[1], b[1])), upper(bound_add(a[2], b[2])))
end

function mul_bounds(a::ConstantBounds, b::ConstantBounds)
    a[1] == a[2] == 1 && return b
    b[1] == b[2] == 1 && return a
    ps = (bound_mul(a[1], b[1]), bound_mul(a[1], b[2]), bound_mul(a[2], b[1]), bound_mul(a[2], b[2]))
    constant_bounds(lower(minimum(ps)), upper(maximum(ps)))
end

function pow_bounds(a::ConstantBounds, e::Q)
    isone(e) && return a
    lo, hi = a
    if isinteger(e)
        n = numerator(e)
        n < 0 && lo <= 0 <= hi && return nothing
        p, q = bound_pow(lo, n), bound_pow(hi, n)
        minval = iseven(n) && lo <= 0 <= hi ? bound_float(0) : lower(min(p, q))
        return constant_bounds(minval, upper(max(p, q)))
    end
    (lo < 0 || (iszero(lo) && e < 0)) && return nothing
    ex = closed_bounds(e)
    ex === nothing && return nothing
    p, q = ex
    p <= 0 <= q && return nothing
    vs = (bound_pow(lo, p), bound_pow(lo, q), bound_pow(hi, p), bound_pow(hi, q))
    constant_bounds(max(bound_float(0), lower(minimum(vs))), upper(maximum(vs)))
end

function closed_bounds(q::Q)
    n, d = abs(numerator(q)), denominator(q)
    p, r = bound_float(n, RoundDown), bound_float(n, RoundUp)
    a, b = bound_float(d, RoundDown), bound_float(d, RoundUp)
    all(isfinite, (p, r, a, b)) || return nothing
    iszero(n) && return (p, r)
    a == b == 1 && return q > 0 ? (p, r) : (bound_neg(r), bound_neg(p))
    lo, hi = max(bound_float(0), lower(bound_div(p, b))), upper(bound_div(r, a))
    q > 0 ? constant_bounds(lo, hi) : constant_bounds(bound_neg(hi), bound_neg(lo))
end

# f with Lipschitz constant 1 and range in [-1, 1] (sin, cos)
function lipschitz_bounds(f, (lo, hi)::ConstantBounds)
    v = f(lo)
    w = upper(bound_sub(hi, lo))
    (max(bound_float(-1), lower(bound_sub(lower(v), w))), min(bound_float(1), upper(bound_add(upper(v), w))))
end

# The bounds of an atom, memoized in the context by key and precision (see `NumCache`)
function closed_bounds(a::Atom)
    nc = CONTEXT[].num_cache
    nc === nothing && return atom_bounds(a)
    k = (a.kind, a.key, bounds_precision())
    haskey(nc.bounds, k) && return nc.bounds[k]
    nc.bounds[k] = atom_bounds(a)
end

function atom_bounds(a::Atom)
    if a.kind === :leaf
        h = a.head
        if h === Base.MathConstants.golden           # (1 + √5)/2
            s = bound_float(5)
            r = (lower(bound_sqrt(s)), upper(bound_sqrt(s)))
            return constant_bounds(lower(bound_div(lower(bound_add(r[1], bound_float(1))), bound_float(2))),
                                   upper(bound_div(upper(bound_add(r[2], bound_float(1))), bound_float(2))))
        end
        (h === π || h === Base.MathConstants.eulergamma || h === Base.MathConstants.catalan) || return nothing
        return (bound_float(h, RoundDown), bound_float(h, RoundUp))
    elseif a.kind === :base
        return closed_bounds(a.args[1]::Sum)
    end
    a.kind === :fun && a.head isa Symbol || return nothing
    h, u = a.head, a.args[1]::Sum
    if h === :log && get(u.t, ONEMONO, zero(Q)) == 1       # log(1 + v), v small: log1p
        b = closed_bounds(subS(u, oneS()))
        (b === nothing || b[1] <= -1) && return nothing
        return constant_bounds(lower(bound_log1p(b[1])), upper(bound_log1p(b[2])))
    end
    b = closed_bounds(u)
    b === nothing && return nothing
    lo, hi = b
    if h === :exp
        return constant_bounds(max(bound_float(0), lower(bound_exp(lo))), upper(bound_exp(hi)))
    elseif h === :log
        lo > 0 || return nothing
        return constant_bounds(lower(bound_log(lo)), upper(bound_log(hi)))
    elseif h === :atan
        return constant_bounds(lower(bound_atan(lo)), upper(bound_atan(hi)))
    elseif h === :erf
        return constant_bounds(lower(bound_erf(lo)), upper(bound_erf(hi)))
    elseif h === :sin || h === :cos
        return lipschitz_bounds(h === :sin ? bound_sin : bound_cos, b)
    elseif h === :abs
        return (lo <= 0 <= hi ? bound_float(0) : min(bound_abs(lo), bound_abs(hi)), max(bound_abs(lo), bound_abs(hi)))
    elseif h === :sign
        sg = bounds_sign(b)
        return sg === nothing ? nothing : closed_bounds(Q(sg))
    elseif h === :floor
        return (bound_floor(lo), bound_floor(hi))
    elseif h === :fracpart
        f = bound_floor(lo)
        f == bound_floor(hi) || return (bound_float(0), bound_float(1))
        return add_bounds(b, (bound_neg(f), bound_neg(f)))
    end
    nothing                                                # no bounds: `numval` decides
end

function closed_bounds(s::Sum)
    r = ratconst(s)
    r === nothing || return closed_bounds(r)
    acc = closed_bounds(zero(Q))
    for (m, c) in s.t
        v = closed_bounds(c)
        v === nothing && return nothing
        for (a, e) in m.fs
            b = closed_bounds(a)
            b === nothing && return nothing
            p = pow_bounds(b, e)
            p === nothing && return nothing
            v = mul_bounds(v, p)
            v === nothing && return nothing
        end
        acc = add_bounds(acc, v)
        acc === nothing && return nothing
    end
    acc
end

constant_bounds(s::Sum, bits::Int) = with(() -> closed_bounds(s), BOUNDS_PRECISION => bits)

bounds_sign((lo, hi)::ConstantBounds) = lo > 0 ? 1 : hi < 0 ? -1 : lo == hi == 0 ? 0 : nothing

# Bounds of s that satisfy f, at the working precision, then at 512 bits, then with the
# monomial common to its terms factored out; or the last bounds found (or nothing)
function refine_bounds(f, s::Sum)
    bits = bounds_precision()
    b = constant_bounds(s, 64)                     # most signs are decided at low precision
    b !== nothing && f(b) && return b
    b = constant_bounds(s, bits)
    b !== nothing && f(b) && return b
    if bits < 512
        b = constant_bounds(s, 512)
        b !== nothing && f(b) && return b
    end
    c = with(() -> factored_bounds(s), BOUNDS_PRECISION => max(bits, 512))
    c !== nothing && f(c) ? c : b
end

# Bounds of s as the product of the monomial common to its terms and the remaining sum:
# bounding each term on its own widens the common monomial once per term, which hides
# the value of (1 - c)/(1 - c) for a tiny 1 - c
function factored_bounds(s::Sum)
    p = common_monomial(s)
    isempty(p.fs) && return nothing
    q = powMono(p, Q(-1))
    a = closed_bounds(Sum(Dict{Mono,Q}(mulMono(m, q) => c for (m, c) in s.t)))
    b = closed_bounds(monoS(p, Q(1)))
    a === nothing || b === nothing ? nothing : mul_bounds(a, b)
end

# the atoms whose exponents in all terms of s have one sign, each to the smallest of them
function common_monomial(s::Sum)
    length(s.t) > 1 || return ONEMONO
    shortest = argmin(m -> length(m.fs), keys(s.t))
    isempty(shortest.fs) && return ONEMONO
    powers = [Dict{Atom,Q}(m.fs) for m in keys(s.t)]
    fs = Pair{Atom,Q}[]
    for (a, _) in shortest.fs
        lo, hi = extrema(get(d, a, zero(Q)) for d in powers)
        lo > 0 ? push!(fs, a => lo) : hi < 0 && push!(fs, a => hi)
    end
    Mono(fs)
end

# The sign of a constant read from its form, without evaluating it: every term's atoms
# are surely positive (π, exp(…), positive bases, sin of a number in (0, π)) and the
# coefficients have one sign; or nothing
function structural_sign(s::Sum)
    sg = 0
    for (m, c) in s.t
        t = Int(sign(c))
        for (a, _) in m.fs
            structurally_positive(a) || return nothing
        end
        sg in (0, t) || return nothing
        sg = t
    end
    sg
end

function structurally_positive(a::Atom)
    a === PI_ATOM && return true
    a.kind === :base && return structural_sign(a.args[1]::Sum) == 1
    a.kind === :fun || return false
    a.head === :exp && return true
    a.head === :sin || return false
    u = a.args[1]::Sum
    structural_sign(u) == 1 && below_pi(u)
end

# whether the positive constant u is below π: its π part q < 1, and its other terms,
# each a positive coefficient times exponentials bounded by 1, add up to at most 3(1 - q)
function below_pi(u::Sum)
    q = get(u.t, PI_MONO, zero(Q))
    q < 1 || return false
    bound = zero(Q)
    for (m, c) in u.t
        m == PI_MONO && continue
        all(m.fs) do (a, e)
            a.kind === :fun && a.head === :exp && structural_sign(a.args[1]::Sum) in (0, -sign(e))
        end || return false
        bound += max(c, zero(Q))
    end
    bound <= 3 * (1 - q)
end

# The sign of the constant s decided by its form or by certified bounds; or nothing
function certified_sign(s::Sum)
    sg = structural_sign(s)
    sg === nothing || return sg
    surely_free(s) && return nothing
    b = refine_bounds(b -> bounds_sign(b) !== nothing, s)
    b === nothing ? nothing : bounds_sign(b)
end
