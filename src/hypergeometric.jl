# ---------------------------------------------------------------------------
# The generalized hypergeometric function pFq(a; b; z) (HypergeometricFunctions.jl's
# _₁F₁, _₂F₁, _₃F₂ and pFq), of parameters free of the limit variable
# ---------------------------------------------------------------------------
# An atom `hyp` has the arguments [z, p, a_1 ... a_p, b_1 ... b_q].
hyp_parts(a::Atom) = (p = Int(ratconst(a.args[2]::Sum)::Q);
                      (Sum[a.args[3:2+p]...], Sum[a.args[3+p:end]...], a.args[1]::Sum))

nonposint(s::Sum) = (r = ratconst(s); r !== nothing && isinteger(r) && r <= 0)

# (s)_k = s (s + 1) ... (s + k - 1)
poch(s::Sum, k::Int) = foldl(mulS, (addS(s, constS(Q(j))) for j in 0:k-1); init = oneS())

# Π(a)_k / Π(b)_k / k!, the coefficient of z^k, as a function of k (each from the one before)
function hyp_coefs(as::Vector{Sum}, bs::Vector{Sum})
    C = Sum[oneS()]
    rat = all(s -> ratconst(s) !== nothing, [as; bs])
    function coef(k::Int)
        while length(C) <= k
            j = length(C) - 1                       # C[j+1] known: C[j+2] = C[j+1] ratio(j)
            num = foldl(mulS, (addS(a, constS(Q(j))) for a in as); init = oneS())
            den = foldl(mulS, (addS(b, constS(Q(j))) for b in bs); init = constS(Q(j + 1)))
            next = if rat
                constS(ratconst(C[end])::Q * ratconst(num)::Q / ratconst(den)::Q)
            else
                mulS(C[end], mulS(num, powS(den, Q(-1))))
            end
            push!(C, next)
        end
        C[k+1]
    end
end

# pFq(a; b; z): equal upper and lower parameters cancel; a nonpositive integer upper
# parameter -m makes it a polynomial of degree m; pFq(; ; z) = exp(z), 1F0(a; ; z) =
# (1 - z)^(-a); pFq(a; b; 0) = 1. A nonpositive integer lower parameter is a pole (unless
# the series terminates before it).
function mkhyp(as::Vector{Sum}, bs::Vector{Sum}, z::Sum)
    as, bs = copy(as), copy(bs)
    for i in length(as):-1:1
        j = findfirst(b -> skey(b) == skey(as[i]), bs)
        j === nothing && continue
        deleteat!(as, i)
        deleteat!(bs, j)
    end
    ms = [Int(-ratconst(a)::Q) for a in as if nonposint(a)]
    m = isempty(ms) ? nothing : minimum(ms)
    for b in bs
        nonposint(b) && (m === nothing || -ratconst(b)::Q < m) &&
            throw(GruntzError("hypergeometric function with a lower parameter $(ratconst(b)), a pole", :undefined))
    end
    isempty(z.t) && return oneS()
    if m !== nothing
        coef = hyp_coefs(as, bs)
        return foldl(addS, (mulS(coef(k), powS(z, Q(k))) for k in 0:m))
    end
    isempty(as) && isempty(bs) && return mkexp(z)
    length(as) == 1 && isempty(bs) && return mkpow(subS(oneS(), z), negS(as[1]))
    atomS(funatom(:hyp, Sum[z; constS(Q(length(as))); as; bs]))
end

# hyp1aux(u; c1, c2, s), u -> +oo: the asymptotic series Σ_k (c1)_k (c2)_k / k! (s/u)^k, s = ±1.
# For real z -> +oo (DLMF 13.7.2, the two exponentials e^(±iπa) of the second part having
# the real part cos(πa); exact when either series terminates):
#   1F1(a; b; z) = Γ(b)/Γ(a) e^z z^(a-b) hyp1aux(z; 1 - a, b - a, 1)
#                  + cos(πa) Γ(b)/Γ(b-a) z^(-a) hyp1aux(z; a, a - b + 1, -1)
# A series that terminates (c1 or c2 a nonpositive integer) is the polynomial in s/u.
function mkhyp1aux(u::Sum, c1::Sum, c2::Sum, s::Int)
    ms = [Int(-ratconst(c)::Q) for c in (c1, c2) if nonposint(c)]
    isempty(ms) && return atomS(funatom(:hyp1aux, Sum[u, c1, c2, constS(Q(s))]))
    coef = hyp_coefs([c1, c2], Sum[])
    foldl(addS, (scaleS(mulS(coef(k), powS(u, Q(-k))), Q(s)^k) for k in 0:minimum(ms)))
end
function hyp1f1_inf(a::Sum, b::Sum, z::Sum)
    t1 = mulS(gratio([b], [a]), mulS(mulS(mkexp(z), mkpow(z, subS(a, b))), mkhyp1aux(z, subS(oneS(), a), subS(b, a), 1)))
    nonposint(subS(b, a)) && return t1
    t2 = mulS(mulS(mkcos(mulS(atomS(PI_ATOM), a)), gratio([b], [subS(b, a)])),
              mulS(mkpow(z, negS(a)), mkhyp1aux(z, a, addS(subS(a, b), oneS()), -1)))
    addS(t1, t2)
end

rgamma(s::Sum) = nonposint(s) ? zeroS() : powS(mkgamma(s), Q(-1))
gratio(num::Vector{Sum}, den::Vector{Sum}) =
    foldl(mulS, Iterators.flatten((mkgamma.(num), rgamma.(den))); init = oneS())

# pFq(a; b; z) for z with the limit variable. At a finite limit: entire for p <= q; for
# p = q + 1, analytic below 1, not real above; at 1, ₂F₁ by the connection formula
# (DLMF 15.8.4, for c - a - b not an integer). At ±oo: ₁F₁ by its asymptotic series
# (Kummer's transformation 1F1(a; b; z) = e^z 1F1(b - a; b; -z) for -oo); ₂F₁ at -oo by
# the connection formula (DLMF 15.8.2, for a - b not an integer).
function resolve_hyp(h::Atom, x::Atom)
    as, bs, z = hyp_parts(h)
    any(s -> hasleaf(s, x.key), [as; bs]) &&
        throw(GruntzError("a hypergeometric function with a parameter in the limit variable is not supported"))
    r = mkhyp(as, bs, z)
    hasleaf(z, x.key) || return r
    (length(r.t) == 1 && (m = first(r.t).first; length(m.fs) == 1 && m.fs[1].first.kind === :fun &&
                          m.fs[1].first.head === :hyp)) || return r
    as, bs, z = hyp_parts(first(first(r.t).first.fs).first)
    p, q = length(as), length(bs)
    unsupported(w) = throw(GruntzError("hypergeometric function $(p)F$(q) $w is not supported"))
    L = limitinf(z, x)
    if L isa Infinity
        σ = signof(L)
        if p == 1 && q == 1
            a, b = as[1], bs[1]
            σ > 0 && return hyp1f1_inf(a, b, z)
            u, c = negS(z), subS(b, a)
            nonposint(c) && return mulS(mkexp(z), mkhyp([c], [b], u))
            return mulS(mkexp(z), hyp1f1_inf(c, b, u))
        elseif p == 2 && q == 1 && σ < 0
            a, b, c = as[1], as[2], bs[1]
            d = ratconst(subS(a, b))
            u, zinv = negS(z), powS(z, Q(-1))
            # (1 - z)^(-a) F(a, c - b; c; z/(z - 1)), the argument tending to 1-
            (d !== nothing && isinteger(d)) &&
                return mulS(mkpow(subS(oneS(), z), negS(a)), hyp2f1_one(a, subS(c, b), c, mulS(z, powS(subS(z, oneS()), Q(-1))), x))
            t1 = mulS(gratio([c, subS(b, a)], [b, subS(c, a)]),
                      mulS(mkpow(u, negS(a)), mkhyp([a, addS(subS(a, c), oneS())], [addS(subS(a, b), oneS())], zinv)))
            t2 = mulS(gratio([c, subS(a, b)], [a, subS(c, b)]),
                      mulS(mkpow(u, negS(b)), mkhyp([b, addS(subS(b, c), oneS())], [addS(subS(b, a), oneS())], zinv)))
            return addS(t1, t2)
        end
        σ > 0 && p == q + 1 && throw(GruntzError("hypergeometric function on its branch cut z > 1 is not real", :undefined))
        unsupported("at $(σ > 0 ? "" : "-")∞")
    end
    p <= q && return r
    p == q + 1 || unsupported("(p > q + 1, a divergent series)")
    s = csign(subS(oneS(), L))
    s > 0 && return r
    s < 0 && throw(GruntzError("hypergeometric function on its branch cut z > 1 is not real", :undefined))
    p == 2 || unsupported("at z = 1")
    hyp2f1_one(as[1], as[2], bs[1], z, x)
end

# ₂F₁(a, b; c; z), z -> 1-, t = 1 - z. For s = c - a - b not an integer, by DLMF 15.8.4:
#   Γ(c)Γ(s)/(Γ(c-a)Γ(c-b)) F(a, b; 1 - s; t) + Γ(c)Γ(-s)/(Γ(a)Γ(b)) t^s F(c-a, c-b; s + 1; t);
# for s = -m < 0, by Euler's transformation F = t^s F(c - a, c - b; c; z); for s = m >= 0,
# by DLMF 15.8.10 (see `hyp2f1_one_int`)
function hyp2f1_one(a::Sum, b::Sum, c::Sum, z::Sum, x::Atom)
    sgn(subS(oneS(), z), x) > 0 || throw(GruntzError("hypergeometric function on its branch cut z > 1 is not real", :undefined))
    t = subS(oneS(), z)
    sab = subS(subS(c, a), b)
    d = ratconst(sab)
    if d !== nothing && isinteger(d)
        d < 0 && return mulS(mkpow(t, sab), hyp2f1_one_int(subS(c, a), subS(c, b), Int(-d), t))
        return hyp2f1_one_int(a, b, Int(d), t)
    end
    t1 = mulS(gratio([c, sab], [subS(c, a), subS(c, b)]), mkhyp([a, b], [subS(oneS(), sab)], t))
    t2 = mulS(gratio([c, negS(sab)], [a, b]),
              mulS(mkpow(t, sab), mkhyp([subS(c, a), subS(c, b)], [addS(sab, oneS())], t)))
    addS(t1, t2)
end

# ₂F₁(a, b; a + b + m; 1 - t), m >= 0 an integer, t -> 0+ (DLMF 15.8.10):
#   Γ(m)Γ(c)/(Γ(a+m)Γ(b+m)) Σ_(k<m) (a)_k (b)_k/(k! (1-m)_k) t^k
#   - (-t)^m Γ(c)/(Γ(a)Γ(b)) Σ_k α_k t^k (log(t) - ψ(k+1) - ψ(k+m+1) + ψ(a+k+m) + ψ(b+k+m)),
# α_k = (a+m)_k (b+m)_k/(k! (k+m)!): Σ α_k t^k = F(a+m, b+m; m+1; t)/m!, and the ψ's are
# β_0 + δ_k, δ_k = Σ_(j<k) (1/(a+m+j) + 1/(b+m+j) - 1/(j+1) - 1/(m+1+j)), Σ α_k δ_k t^k
# being hyplogaux(t; a, b, m) (see `hyplogauxPS`)
function hyp2f1_one_int(a::Sum, b::Sum, m::Int, t::Sum)
    c = addS(addS(a, b), constS(Q(m)))
    am, bm = addS(a, constS(Q(m))), addS(b, constS(Q(m)))
    part1 = zeroS()
    if m > 0
        coef = hyp_coefs([a, b], Sum[constS(Q(1 - m))])
        poly = foldl(addS, (mulS(coef(k), powS(t, Q(k))) for k in 0:m-1))
        part1 = mulS(scaleS(gratio([c], [am, bm]), Q(factorial(big(m - 1)))), poly)
    end
    S1 = scaleS(mkhyp([am, bm], Sum[constS(Q(m + 1))], t), inv(Q(factorial(big(m)))))
    β0 = subS(addS(mkpolygamma(0, am), mkpolygamma(0, bm)),
              addS(mkpolygamma(0, oneS()), mkpolygamma(0, constS(Q(m + 1)))))
    S2 = addS(mulS(β0, S1), atomS(funatom(:hyplogaux, Sum[t, a, b, constS(Q(m))])))
    G = mulS(mkgamma(c), mulS(rgamma(a), rgamma(b)))
    part2 = mulS(scaleS(mulS(powS(t, Q(m)), G), Q(iseven(m) ? -1 : 1)), addS(mulS(mklog(t), S1), S2))
    addS(part1, part2)
end

# Σ_k α_k δ_k t^k, t -> 0 (see `hyp2f1_one_int`)
function hyplog_coefs(a::Sum, b::Sum, m::Int)
    am, bm = addS(a, constS(Q(m))), addS(b, constS(Q(m)))
    α, δ = Sum[scaleS(oneS(), inv(Q(factorial(big(m)))))], Sum[zeroS()]
    function coef(k::Int)
        while length(α) <= k
            j = length(α) - 1
            push!(α, mulS(α[end], scaleS(mulS(addS(am, constS(Q(j))), addS(bm, constS(Q(j)))), inv(Q((j + 1) * (j + 1 + m))))))
            push!(δ, addS(δ[end], addS(addS(powS(addS(am, constS(Q(j))), Q(-1)), powS(addS(bm, constS(Q(j))), Q(-1))),
                                       constS(-inv(Q(j + 1)) - inv(Q(m + 1 + j))))))
        end
        mulS(α[k+1], δ[k+1])
    end
end
function hyplogauxPS(arg::PS, h::Atom, P::Q)
    isempty(arg.c) && throw(NeedMorePrecision())
    sign(val(arg)) > 0 || throw(GruntzError("internal error: hyplogaux of an argument that does not tend to 0"))
    polyPS(arg, hyplog_coefs(h.args[2]::Sum, h.args[3]::Sum, Int(ratconst(h.args[4]::Sum)::Q)), 1, P)
end

# pFq(a; b; c + u), u -> 0: Σ_k Π(a)_k/Π(b)_k/k! pFq(a + k; b + k; c) u^k (its Taylor
# series, as d/dz pFq(a; b; z) = Πa/Πb pFq(a + 1; b + 1; z)); at c = 0 the defining series
function hypPS(a::PS, h::Atom, P::Q)
    isempty(a.c) && throw(NeedMorePrecision())
    sign(val(a)) < 0 && throw(GruntzError("internal error: hypergeometric function of an unbounded argument"))
    as, bs, _ = hyp_parts(h)
    c0, u = const_and_rest(a)
    coef = hyp_coefs(as, bs)
    isempty(c0.t) && return addPS(polyPS(u, coef, 1, P), onePS())
    shift(v, k) = Sum[addS(s, constS(Q(k))) for s in v]
    tcoef(k) = mulS(coef(k), mkhyp(shift(as, k), shift(bs, k), c0))
    addPS(polyPS(u, tcoef, 1, P), constPS(mkhyp(as, bs, c0)))
end

function hyp1auxPS(arg::PS, h::Atom, P::Q)
    isempty(arg.c) && throw(NeedMorePrecision())
    sign(val(arg)) < 0 || throw(GruntzError("hyp1aux: the argument does not tend to infinity in the expansion variable"))
    c1, c2, s = h.args[2]::Sum, h.args[3]::Sum, ratconst(h.args[4]::Sum)::Q
    coef(k) = scaleS(mulS(poch(c1, k), poch(c2, k)), s^k / factorial(big(k)))
    addPS(polyPS(powPS(arg, Q(-1), P), coef, 1, P), onePS())
end

# --- numerical values ------------------------------------------------------
# The series, summed at a higher precision, where it converges fast; ₂F₁ for -3 <= z <
# -3/4 by Pfaff's transformation (1 - z)^(-a) ₂F₁(a, c - b; c; z/(z - 1)); otherwise
# HypergeometricFunctions.
function hyp_big(as::Vector{BigFloat}, bs::Vector{BigFloat}, v::BigFloat)
    p, q = length(as), length(bs)
    if (p <= q && abs(v) <= 60) || abs(v) <= big"0.75"
        prec = precision(BigFloat)
        return BigFloat(setprecision(BigFloat, 2prec + 64) do
            as2, bs2, z = BigFloat.(as), BigFloat.(bs), BigFloat(v)
            s, t = one(z), one(z)
            for k in 0:100_000
                t *= prod(as2 .+ k; init = one(z)) / prod(bs2 .+ k; init = one(z)) * z / (k + 1)
                s += t
                (iszero(t) || (abs(t) <= eps(BigFloat) * abs(s) * big"1e-4" && k > 2)) && break
            end
            s
        end)
    end
    if p == 2 && q == 1 && -3 <= v < 0
        a, b, c = as[1], as[2], bs[1]
        return (1 - v)^(-a) * hyp_big([a, c - b], [c], v / (v - 1))
    end
    BigFloat(real(HypergeometricFunctions.pFq(Tuple(as), Tuple(bs), v)))
end

function hyp_numval(a::Atom)
    as, bs, z = hyp_parts(a)
    hyp_big(BigFloat[numval(s) for s in as], BigFloat[numval(s) for s in bs], numval(z))
end
function hyplogaux_numval(a::Atom)
    t = numval(a.args[1]::Sum)
    abs(t) < 1 || throw(DomainError(t, "hyplogaux: |t| >= 1"))
    coef = hyplog_coefs(a.args[2]::Sum, a.args[3]::Sum, Int(ratconst(a.args[4]::Sum)::Q))
    s, tk = BigFloat(0), BigFloat(1)
    for k in 1:10_000
        tk *= t
        term = numval(coef(k)) * tk
        s += term
        abs(term) <= eps(BigFloat) * abs(s) && k > 2 && break
    end
    s
end
# the asymptotic series, summed to its smallest term
function hyp1aux_numval(a::Atom)
    u, c1, c2 = numval(a.args[1]::Sum), numval(a.args[2]::Sum), numval(a.args[3]::Sum)
    s = numval(a.args[4]::Sum)
    acc, t = BigFloat(1), BigFloat(1)
    for k in 0:1000
        tn = t * (c1 + k) * (c2 + k) / (k + 1) * s / u
        (iszero(tn) || abs(tn) >= abs(t)) && break
        acc += tn
        t = tn
    end
    acc
end

# --- the result's terms ----------------------------------------------------
# HypergeometricFunctions' _₁F₁, _₂F₁ and _₃F₂ by name, pFq(a, b, z) otherwise
function hyp_term(b, h::Atom)
    as, bs, z = hyp_parts(h)
    A, B, Z = Any[to_term(b, s) for s in as], Any[to_term(b, s) for s in bs], to_term(b, z)
    HF = HypergeometricFunctions
    pq = (length(A), length(B))
    pq == (1, 1) && return b.build(HF._₁F₁, A..., B..., Z)
    pq == (2, 1) && return b.build(HF._₂F₁, A..., B..., Z)
    pq == (3, 2) && return b.build(HF._₃F₂, A..., B..., Z)
    b.build(HF.pFq, Tuple(A), Tuple(B), Z)
end

# p, q for a name such as _₂F₁ (SymJ's numerical function for it is _hyp2f1)
function hyp_name(n::Symbol)
    n === :_hyp2f1 && return (2, 1)
    m = match(r"^_([₀-₉])F([₀-₉])$", String(n))
    m === nothing && return nothing
    d(c) = Int(first(c)) - Int('₀')
    (d(m.captures[1]), d(m.captures[2]))
end
