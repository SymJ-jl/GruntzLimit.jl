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
    if ratconst(z) == 1 && length(as) == length(bs) + 1
        # at z = 1 the series converges for an excess s > 0: ₂F₁ by Gauss's sum
        s = ratconst(subS(foldl(addS, bs; init = zeroS()), foldl(addS, as)))
        (s !== nothing && s <= 0) && throw(GruntzError("hypergeometric series divergent at z = 1", :undefined))
        length(as) == 2 && s !== nothing && (c = bs[1];
            return gratio([c, constS(s)], [subS(c, as[1]), subS(c, as[2])]))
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
        if p == 0 && q == 1
            # 0F1(; b; z) = Γ(b) z^((1-b)/2) I_(b-1)(2√z), and Γ(b) y^((1-b)/2) J_(b-1)(2√y) at z = -y
            b = bs[1]
            ratconst(b) === nothing && unsupported("at $(σ > 0 ? "" : "-")∞ (a parameter not rational)")
            y = σ > 0 ? z : negS(z)
            ν, u = subS(b, oneS()), scaleS(powS(y, Q(1, 2)), Q(2))
            k = mulS(mkgamma(b), mkpow(y, scaleS(ν, -Q(1, 2))))
            return mulS(k, σ > 0 ? resolve_besseli(u, ν, x) : resolve_besselj(u, ν, x))
        end
        σ > 0 && p == q + 1 && throw(GruntzError("hypergeometric function on its branch cut z > 1 is not real", :undefined))
        unsupported("at $(σ > 0 ? "" : "-")∞")
    end
    p <= q && return r
    p == q + 1 || unsupported("(p > q + 1, a divergent series)")
    s = csign(subS(oneS(), L))
    s > 0 && return r
    s < 0 && throw(GruntzError("hypergeometric function on its branch cut z > 1 is not real", :undefined))
    p == 2 && return hyp2f1_one(as[1], as[2], bs[1], z, x)
    p == 3 && return hyp3f2_one(as, bs, z, x)
    unsupported("at z = 1")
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
    ratconst(z) == 1 && length(as) == length(bs) + 1 && return hyp_one_big(as, bs)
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

# --- ₃F₂ at z = 1 ------------------------------------------------------------
# For rational parameters and t = 1 - z -> 0+. The ₃F₂ equation
#   θ(θ + b1 - 1)(θ + b2 - 1) f = z (θ + a1)(θ + a2)(θ + a3) f,   θ = z d/dz,
# has at t = 0 the exponents 0, 1 and s = b1 + b2 - a1 - a2 - a3. For s not an integer
# (Bühring, "Generalized hypergeometric functions at unit argument", 1992),
#   ₃F₂(a; b; 1 - t) = A0 u(t) + A1 w(t) + C t^s φ(t),   C = Γ(b1)Γ(b2)Γ(-s)/(Γ(a1)Γ(a2)Γ(a3)),
# u, w, φ the Frobenius solutions starting 1, t and t^s (`hyp3_frob`, atom `hyp3t`), and
# A0 = ₃F₂(a; b; 1), A1 = -Πa/Πb ₃F₂(a + 1; b + 1; 1), continued in the parameters when the
# series diverge (by Thomae's relations, `hyp3_one`). For s = m an integer, logarithms enter:
#   m >= 1: Σ_(k<m) A_k t^k + K t^m log(t) + A_m t^m + O(t^(m+1) log t),
#   m = 0:  K log(t) + A_0 + O(t log t),
#   m < 0:  C t^m Σ_(k<-m) φ_k t^k + O(log t),
# K = (-1)^(m+1)/m! Γ(b1)Γ(b2)/(Γ(a1)Γ(a2)Γ(a3)), the residue of C at s = m. The m-th
# derivative, P ₃F₂(a + m; b + m; z) (P = Π(a)_m/Π(b)_m), has the excess 0, and comparing
# the constant terms, A_m = (-1)^m P/m! hypfp(a + m; b + m) - K H_m, hypfp being the finite
# part lim (F(z) + Γ(b1)Γ(b2)/(Γ(a1)Γ(a2)Γ(a3)) log(1 - z)) of an excess-0 series: a
# constant known only numerically. The unknown rest is the atom `hyp3rem`.
stirling2(n::Int, k::Int) = k == 0 ? Int(n == 0) : n == 0 ? 0 : k * stirling2(n - 1, k) + stirling2(n - 1, k - 1)
ffQ(x::Q, k::Int) = prod((x - i for i in 0:k-1); init = one(Q))

# the equation in t, Σ_k q_k(t) d^k f/dt^k = 0: q[k+1][j+1] is the coefficient of t^j in q_k
function hyp3_ode(as::Vector{Q}, bs::Vector{Q})
    poly(cs) = foldl((p, c) -> [c .* p; zero(Q)] .+ [zero(Q); p], cs; init = Q[1])
    eB, eA = poly([zero(Q); bs .- 1]), poly(as)
    α = [sum(eB[n+1] * stirling2(n, k) for n in k:3) for k in 0:3]
    β = [sum(eA[n+1] * stirling2(n, k) for n in k:3) for k in 0:3]
    [[(-1)^k * ((j <= k ? α[k+1] * (-1)^j * binomial(k, j) : 0) - β[k+1] * (-1)^j * binomial(k + 1, j))
      for j in 0:k+1] for k in 0:3]
end
hyp3_indicial(q, r::Q) = q[3][1] * ffQ(r, 2) + q[4][2] * ffQ(r, 3)

# the Frobenius coefficients at t = 0: kind 0 and 1 at the exponent 0, starting 1, 0 and
# 0, 1; kind 2 at the exponent s, starting 1 (each valid while the indicial polynomial
# does not vanish: for s not an integer, or k < m for kinds 0 and 1 at s = m)
function hyp3_frob(as::Vector{Q}, bs::Vector{Q}, kind::Int)
    q = hyp3_ode(as, bs)
    ρ = kind == 2 ? sum(bs) - sum(as) : zero(Q)
    c = kind == 0 ? Q[1, 0] : kind == 1 ? Q[0, 1] : Q[1]
    function coef(n::Int)
        while length(c) <= n
            N = length(c)
            rhs = zero(Q)
            for d in -1:1, k in 0:3
                j, i = k + d, N - 2 - d
                (0 <= j <= k + 1 && i >= 0) || continue
                rhs += q[k+1][j+1] * ffQ(ρ + i, k) * c[i+1]
            end
            push!(c, -rhs / hyp3_indicial(q, ρ + N))
        end
        c[n+1]
    end
end

# hyp3t: [t, kind, a1, a2, a3, b1, b2]; hyp3rem: [t, cap, a1, a2, a3, b1, b2], O(t^cap)
hyp3_params(h::Atom) = (Q[ratconst(s::Sum)::Q for s in h.args[3:5]], Q[ratconst(s::Sum)::Q for s in h.args[6:7]])
function hyp3tPS(arg::PS, h::Atom, P::Q)
    isempty(arg.c) && throw(NeedMorePrecision())
    sign(val(arg)) > 0 || throw(GruntzError("internal error: hyp3t of an argument that does not tend to 0"))
    coef = hyp3_frob(hyp3_params(h)..., Int(ratconst(h.args[2]::Sum)::Q))
    polyPS(arg, k -> constS(coef(k)), 0, P)
end
function hyp3remPS(arg::PS, h::Atom)
    isempty(arg.c) && throw(NeedMorePrecision())
    sign(val(arg)) > 0 || throw(GruntzError("internal error: hyp3rem of an argument that does not tend to 0"))
    PS(Dict{Ex,Sum}(), pmin(arg.prec, Prec(val(arg) * ratconst(h.args[2]::Sum)::Q)))
end
function hyp3t_numval(a::Atom)
    t = numval(a.args[1]::Sum)
    abs(t) < 1 || throw(DomainError(t, "hyp3t: |t| >= 1"))
    coef = hyp3_frob(hyp3_params(a)..., Int(ratconst(a.args[2]::Sum)::Q))
    s, tk = BigFloat(coef(0)), BigFloat(1)
    for k in 1:100_000
        tk *= t
        term = BigFloat(coef(k)) * tk
        s += term
        abs(term) <= eps(BigFloat) * abs(s) && k > 2 && break
    end
    s
end

# ₃F₂(a; b; 1) for an excess s > 0, or its continuation in the parameters for s < 0 not an
# integer, by Thomae's relations (DLMF 16.4.11 and the like): with the upper parameters
# a, b, c and the lower d, e,
#   Γ(d)Γ(e)Γ(s)/(Γ(a)Γ(s + b)Γ(s + c)) ₃F₂(d - a, e - a, s; s + b, s + c; 1)   (excess a),
#   Γ(e)Γ(s)/(Γ(e - a)Γ(s + a)) ₃F₂(a, d - b, d - c; d, s + a; 1)              (excess e - a)
function hyp3_one(as::Vector{Sum}, bs::Vector{Sum})
    s = ratconst(subS(foldl(addS, bs), foldl(addS, as)))::Q
    s > 0 && return mkhyp(as, bs, oneS())
    S = constS(s)
    cands = Tuple{Q,Function}[]
    for i in 1:3
        a = as[i]
        b, c = as[[j for j in 1:3 if j != i]]
        e1 = ratconst(a)::Q
        push!(cands, (e1, () -> mulS(gratio([bs[1], bs[2], S], [a, addS(S, b), addS(S, c)]),
                                     mkhyp([subS(bs[1], a), subS(bs[2], a), S], [addS(S, b), addS(S, c)], oneS()))))
        for je in 1:2
            e, d = bs[je], bs[3-je]
            push!(cands, (ratconst(subS(e, a))::Q,
                          () -> mulS(gratio([e, S], [subS(e, a), addS(S, a)]),
                                     mkhyp([a, subS(d, b), subS(d, c)], [d, addS(S, a)], oneS()))))
        end
    end
    sort!(cands; by = first, rev = true)
    for (e, f) in cands
        e > 0 || break
        try
            return f()
        catch err
            err isa GruntzError || rethrow()
        end
    end
    throw(GruntzError("hypergeometric function 3F2 at z = 1 with these parameters is not supported"))
end

function hyp3f2_one(as::Vector{Sum}, bs::Vector{Sum}, z::Sum, x::Atom)
    sgn(subS(oneS(), z), x) > 0 || throw(GruntzError("hypergeometric function on its branch cut z > 1 is not real", :undefined))
    qa, qb = [ratconst(s) for s in as], [ratconst(s) for s in bs]
    any(isnothing, [qa; qb]) &&
        throw(GruntzError("hypergeometric function 3F2 at z = 1 is supported for rational parameters only"))
    qa, qb = Q[r::Q for r in qa], Q[r::Q for r in qb]
    t = subS(oneS(), z)
    s = sum(qb) - sum(qa)
    params = [as; bs]
    frob(kind) = atomS(funatom(:hyp3t, Sum[t; constS(Q(kind)); params]))
    rem(cap) = atomS(funatom(:hyp3rem, Sum[t; constS(Q(cap)); params]))
    shift(v, k) = Sum[addS(p, constS(Q(k))) for p in v]
    ratio = prod(qa) / prod(qb)
    if !isinteger(s)
        A0 = hyp3_one(as, bs)
        A1 = scaleS(hyp3_one(shift(as, 1), shift(bs, 1)), -ratio)
        C = gratio([bs; constS(-s)], as)
        return addS(addS(mulS(A0, frob(0)), mulS(A1, frob(1))), mulS(C, mulS(mkpow(t, constS(s)), frob(2))))
    end
    m = Int(s)
    if m < 0
        coef = hyp3_frob(qa, qb, 2)
        poly = foldl(addS, (scaleS(powS(t, Q(k)), coef(k)) for k in 0:-m-1))
        return addS(mulS(gratio([bs; constS(Q(-m))], as), mulS(powS(t, Q(m)), poly)), rem(0))
    end
    K = scaleS(gratio(bs, as), Q(isodd(m) ? 1 : -1) / factorial(big(m)))
    fp(v) = atomS(funatom(:hypfp, Sum[constS(Q(3)); v]))
    m == 0 && return addS(addS(mulS(K, mklog(t)), fp(params)), rem(1))
    A0 = mkhyp(as, bs, oneS())
    A1 = scaleS(m >= 2 ? mkhyp(shift(as, 1), shift(bs, 1), oneS()) : zeroS(), -ratio)
    u, w = hyp3_frob(qa, qb, 0), hyp3_frob(qa, qb, 1)
    poly = foldl(addS, (mulS(addS(scaleS(A0, u(k)), scaleS(A1, w(k))), powS(t, Q(k))) for k in 0:m-1))
    P = prod(prod(r + j for r in qa) / prod(r + j for r in qb) for j in 0:m-1)
    Am = subS(scaleS(fp(Sum[shift(as, m); shift(bs, m)]), (isodd(m) ? -P : P) / factorial(big(m))),
              scaleS(K, sum(Q(1, j) for j in 1:m)))
    tm = powS(t, Q(m))
    addS(addS(poly, mulS(tm, addS(mulS(K, mklog(t)), Am))), rem(m + 1))
end

# --- ₍q₊₁₎F_q at 1: the series summed with Richardson's extrapolation ---------
# The partial sums S_N of Σ_(n >= n0) T(n), T(n) ~ n^(-e-1) (1 + c1/n + ...), are
# S + N^(-e) (d0 + d1/N + ...): S is solved for from S_N at N = N0, 2N0, ..., (J+1) N0.
# For e < 0 not an integer this is the continuation in the parameters.
function hyp_extrap(term, e; n0::Int = 0, N0::Int = 200, J::Int = 60)
    ys = BigFloat[]
    s, n = zero(BigFloat), n0
    for k in 1:J+1
        while n < N0 * k
            s += term(n)
            n += 1
        end
        push!(ys, s)
    end
    E = BigFloat(e)
    M = [j == 0 ? one(BigFloat) : (one(BigFloat) / k)^(E + j - 1) for k in 1:J+1, j in 0:J]
    (M \ ys)[1]
end
function hyp_terms(as::Vector{BigFloat}, bs::Vector{BigFloat})
    T = BigFloat[1]
    function term(n::Int)
        while length(T) <= n
            j = length(T) - 1
            push!(T, T[end] * prod(as .+ j) / prod(bs .+ j) / (j + 1))
        end
        T[n+1]
    end
end
bigparam(s::Sum) = (r = ratconst(s); r === nothing ? numval(s) : BigFloat(r))
# ₍q₊₁₎F_q(a; b; 1), of excess s > 0; with fp, the finite part of an excess-0 series
# (Σ T_n = T_0 + Σ_(n>=1) (T_n - κ/n) + κ Σ_(n>=1) 1/n, and Σ z^n/n = -log(1 - z))
function hyp_one_big(as::Vector{Sum}, bs::Vector{Sum}; fp::Bool = false)
    prec = precision(BigFloat)
    BigFloat(setprecision(BigFloat, 8prec) do
        A, B = bigparam.(as), bigparam.(bs)
        T = hyp_terms(A, B)
        fp || return hyp_extrap(T, sum(B) - sum(A))
        κ = prod(SpecialFunctions.gamma.(B)) / prod(SpecialFunctions.gamma.(A))
        1 + hyp_extrap(n -> T(n) - κ / n, 1; n0 = 1)
    end)
end
function hypfp_numval(a::Atom)
    p = Int(ratconst(a.args[1]::Sum)::Q)
    hyp_one_big(Sum[a.args[2:1+p]...], Sum[a.args[2+p:end]...]; fp = true)
end
