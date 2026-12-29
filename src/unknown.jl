# ---------------------------------------------------------------------------
# Unknown functions
# ---------------------------------------------------------------------------
# u(c + h), u a function of which nothing is known but that it is smooth near the point
# its arguments tend to, is expanded by Taylor's formula, its derivatives at that point new
# constants: (u(c + h) - u(c))/h -> u'(c). The input's terms have no common notation for
# derivatives, so the caller gives one (see `UnknownFunctions`), without which such
# functions are not supported.

"""
    UnknownFunctions(split, derivative)

How a term type writes unknown functions and their derivatives, for the keyword
`functions` of [`gruntz_limit`](@ref) and [`gruntz_cases`](@ref) (a public type, not
exported). The functions are taken to be smooth: to have, near the finite point their
arguments tend to, as many continuous derivatives as the limit needs.

* `split(t)`: for a term `t` that is an unknown function `f`, or a (partial) derivative of
  one, at some arguments, the tuple `(f, args, orders)`, `orders[i]` being the number of
  derivatives in the `i`-th argument. `nothing` for any other term. `f` may be any object;
  two are the same function when they print the same.
* `derivative(f, args, orders)`: the term for that derivative, `f` itself at `args` when
  `orders` are all 0.

# Example

For an `Expr`, with `D(u, k, x)` written for the `k`-th derivative of `u` at `x`:

```jldoctest
julia> using GruntzLimit

julia> split(t) = !(t isa Expr) ? nothing : t.args[1] === :u ? (:u, t.args[2:2], [0]) :
                  t.args[1] === :D ? (t.args[2], t.args[4:4], [t.args[3]]) : nothing;

julia> derivative(f, args, orders) = orders == [0] ? Expr(:call, f, args...) :
                                     Expr(:call, :D, f, orders..., args...);

julia> fs = GruntzLimit.UnknownFunctions(split, derivative);

julia> gruntz_limit(:((u(c + h) - u(c))/h), :h, 0; dir = :both, functions = fs)
:(D(u, 1, c))
```
"""
struct UnknownFunctions
    split::Any
    derivative::Any
end

const UNKNOWN = ScopedValue{Union{Nothing,UnknownFunctions}}(nothing)

# the head of the atom for a derivative of an unknown function; the atom's arguments are
# the function's
struct UFun
    f::Any
    orders::Vector{Int}
end
Base.show(io::IO, h::UFun) = print(io, h.f, all(iszero, h.orders) ? "" : "^($(join(h.orders, ",")))")
# its value at arguments free of x: a leaf, so a parameter like any other (a sign to give
# or to split on, a value to substitute)
struct UValue
    h::UFun
    args::Vector{Sum}
    key::String
end
Base.show(io::IO, v::UValue) = print(io, chopprefix(v.key, "U:"))
leaf_big(v::UValue) = throw(FreeSymbol(v))
surely_free(::UValue) = true

function mkfun(h::UFun, a::Vector{Sum})
    key = string("U:", h.f, "[", join(h.orders, ","), "](", join([skey(s) for s in a], ","), ")")
    any(s -> hasleaf(s, CONTEXT[].x.key) || any(m -> any(p -> hasw(p.first), m.fs), keys(s.t)), a) &&
        return atomS(Atom(:fun, h, Any[a...], key))
    v = get(CONTEXT[].subst, key, nothing)       # a value given, as in `leafS`
    v === nothing ? atomS(Atom(:leaf, UValue(h, a, key), Any[], key)) : v
end
isufun(a::Atom) = a.kind === :fun && a.head isa UFun

# t as (f, args, orders) when it is an unknown function's term, or nothing
function unknown_term(t)
    UNKNOWN[] === nothing && return nothing
    r = UNKNOWN[].split(t)
    r === nothing && return nothing
    f, args, orders = r
    length(args) == length(orders) || throw(ArgumentError("functions: `split` must give an order for each argument"))
    UFun(f, orders), args
end

# The arguments must have finite limits: nothing is known of the function at infinity.
# A generic limit that is finite is so for all parameters where the argument is defined,
# so u(c + h) is no reason to split on c = 0.
function resolve_ufun(h::UFun, args::Vector{Sum}, x::Atom)
    ctx = CONTEXT[]
    infinite(u) = limitinf(u, x) isa Infinity
    generic(u) = with_context(() -> infinite(u), ctx.conds, ctx.subst, false, ctx.x)
    for u in args
        hasleaf(u, x.key) && (!ctx.cases || generic(u)) && infinite(u) &&
            throw(GruntzError("the limit of the unknown function `$(h.f)` at infinity is not known"))
    end
    mkfun(h, args)
end

# f(c + u) = Σ_α ∂^α f(c) u^α/α!, u -> 0, one argument after the other. c may contain x,
# with a finite limit, near which the derivatives are bounded.
function ufunPS(h::UFun, args::Vector{PS}, P::Q)
    cu = [const_and_rest(a) for a in args]
    c = Sum[p[1] for p in cu]
    function expand(i::Int, orders::Vector{Int})::PS
        i > length(cu) && return constPS(mkfun(UFun(h.f, orders), c))
        u = cu[i][2]
        isempty(u.c) && isexact(u.prec) && return expand(i + 1, orders)
        coef(k) = scalePS(expand(i + 1, [j == i ? n + k : n for (j, n) in enumerate(orders)]),
                          constS(inv(Q(factorial(big(k))))))
        polyPS(u, coef, 0, P)
    end
    expand(1, h.orders)
end
