# Usage

```julia
gruntz_limit(f, x, x0 = Inf; dir = :+, build = nothing, lift = nothing, signs = ())
gruntz_cases(f, x, x0 = Inf; dir = :+, build = nothing, lift = nothing, signs = ())
```

computes ``\lim_{x \to x_0} f(x)``. The limit point `x0` may be `Inf`, `-Inf`, a number, or an
expression that does not contain `x`. For a finite `x0`, `dir` chooses the side the limit is
taken from: `:+` (from the right, the default), `:-` (from the left), or `:both` (both
one-sided limits are computed and must agree).

Rational limits come back as `Int` or `Rational`, and infinite limits as `Inf` or `-Inf`,
whatever the input type. Other answers, such as ``e`` or ``\pi/2``, are rebuilt in the input's
term type.

## SymEngine

With SymEngine, create the variable (and any parameters) with `@vars`. Then write the
expression as you normally would.

```@example sym
using GruntzLimit
using SymEngine
@vars x a

gruntz_limit(sin(x)/x, x, 0)
```

Limits at infinity are the default:

```@example sym
gruntz_limit(x^2 * exp(-x), x)
```

```@example sym
gruntz_limit(sqrt(x^2 + x) - x, x)
```

Answers that are not rational are returned as exact `Basic` values:

```@example sym
gruntz_limit((1 + 1/x)^x, x)
```

```@example sym
gruntz_limit(atan(x), x, -Inf)
```

```@example sym
gruntz_limit((sin(x)/x)^(1/x^2), x, 0)
```

Parameters can appear in the expression and in the limit point:

```@example sym
gruntz_limit((1 + a/x)^x, x)
```

```@example sym
gruntz_limit((x^x - x^a)/(a^x - a^a), x, a)
```

One-sided limits:

```@example sym
gruntz_limit(1/x, x, 0; dir = :-)
```

```@example sym
gruntz_limit(sqrt(1 - cos(2x))/x, x, 0; dir = :-)
```

Cancellation between exponentials, the kind of limit Gruntz's algorithm handles well:

```@example sym
gruntz_limit(exp(x + exp(-x)) - exp(x), x)
```

```@example sym
gruntz_limit(1/x^2 - 1/sin(x)^2, x, 0)
```

SymEngine's own infinity, `oo`, can be used as the limit point:

```@example sym
gruntz_limit(x^x / exp(x), x, oo)
```

## SymbolicUtils

With [SymbolicUtils.jl](https://github.com/JuliaSymbolics/SymbolicUtils.jl), create the
variable (and any parameters) with `@syms`, declaring them `Real`:

```@example su
using GruntzLimit
using SymbolicUtils
using SymbolicUtils: @syms
@syms x::Real a::Real

gruntz_limit(sin(x)/x, x, 0)
```

```@example su
gruntz_limit((x^2 + 1) / (2x^2 - 3), x)
```

Answers that are not rational are built as SymbolicUtils terms with TermInterface's
`maketerm`, so constants stay exact rather than becoming floating point numbers:

```@example su
gruntz_limit((1 + 1/x)^x, x)
```

```@example su
gruntz_limit(atan(1/x), x, 0; dir = :-)
```

```@example su
gruntz_limit(sqrt(1 - cos(2x))/x, x, 0; dir = :+)
```

Parameters may appear in the expression and in the limit point:

```@example su
gruntz_limit((1 + a/x)^x, x)
```

```@example su
gruntz_limit(sqrt(x^2 + a*x) - x, x)
```

```@example su
gruntz_limit((x^x - x^a)/(a^x - a^a), x, a)
```

A symbolic answer can be evaluated with SymbolicUtils' `substitute`:

```@example su
L = gruntz_limit((sin(x)/x)^(1/x^2), x, 0)
```

```@example su
SymbolicUtils.substitute(L, Dict(); fold = Val(true))
```

### Constants in SymbolicUtils input

SymbolicUtils turns some constants into floating point numbers when an expression is built.
`π*x` keeps `π` exact, but `atan(x) - π/2` becomes `atan(x) - 1.5707963267948966`. The limit
is then taken for that floating point number, which changes the answer:

```@example su
gruntz_limit(x * (atan(x) - π/2), x)       # exact answer: -1
```

To keep `π` exact in such an expression, build it the way SymbolicUtils represents it in
`π*x`:

```@example su
PI = SymbolicUtils.maketerm(typeof(x), identity, Any[π], nothing)
gruntz_limit(x * (atan(x) - PI/2), x)
```

## Julia `Expr`

TermInterface.jl defines `iscall`, `operation` and `arguments` for Julia's `Expr`, so a quoted
expression works without any symbolic package. The variable is passed as a `Symbol`:

```@example expr
using GruntzLimit

gruntz_limit(:(sin(x)/x), :x, 0)
```

```@example expr
gruntz_limit(:(1/x^2 - 1/sin(x)^2), :x, 0)
```

```@example expr
gruntz_limit(:(x/abs(x)), :x, 0; dir = :-)
```

```@example expr
gruntz_limit(:(floor(x)), :x, 2; dir = :-)
```

A parameter is just another `Symbol`, and it can also be the limit point:

```@example expr
gruntz_limit(:((x^x - x^a)/(a^x - a^a)), :x, :a)
```

### `Expr` answers

For `Expr` input, a non-rational answer is returned as an unevaluated `Expr`, so it stays exact
and may contain parameters:

```@example expr
gruntz_limit(:((1 + 1/x)^x), :x)
```

```@example expr
gruntz_limit(:((1 + a/x)^x), :x)
```

```@example expr
gruntz_limit(:(sqrt(x^2 + a*x) - x), :x)
```

```@example expr
L = gruntz_limit(:(atan(1/x)), :x, 0; dir = :-)
```

The result is an ordinary expression, so it can be evaluated:

```@example expr
eval(L)
```

The answer is assembled by a `build` function, which receives an operation (a Julia
`Function` such as `+`, `*`, `^`, `exp`, `log`, `sin`, `cos`, `atan`, `sqrt`) and its
arguments. For `Expr` input the default is `(op, args...) -> Expr(:call, nameof(op), args...)`.
Pass a different `build` to change this. For example, calling the operations evaluates
constant answers to floating point:

```@example expr
gruntz_limit(:((1 + 1/x)^x), :x; build = (op, args...) -> op(args...))
```

## Supported functions

The operations understood are

* arithmetic: `+`, `-`, `*`, `/`, `^`, `inv`, `sqrt`, `cbrt`, `abs`, `sign`, and `min`, `max`
  of any number of arguments. A power `c^u` of a negative constant `c`, or of a base such as
  `-x/(x + 1)` that is negative near the limit point, is real only for an integer `u`: where
  `u` tends to `±∞` it is taken as a sequence is, so `(-1)^x` and `(-x/(x + 1))^x` have no
  limit and `(-1/2)^x` tends to 0. The `abs` of a power is the power of the `abs`
  (`|b^u| = |b|^u`, for a negative `b` too), so `abs((-x/(x + 1))^x)` tends to `1/e` and
  `abs(sqrt(x^2 - 1))` is real for `|x| < 1`. `cbrt` is the real cube root, so `cbrt(x)`
  tends to `-2` at `-8`. A square root of a perfect square, `sqrt(c p^2)` with `p` a
  polynomial in the parameters, is `sqrt(c) |p|`, with the sign of `p` taken from `signs`:
  `m + 1 - sqrt(m^2 + 2m + 1)` is 0 for `m > -1`. A `log` or fractional power of an
  argument in `x` that is negative near the limit point takes its principal value
  (`log(u) = log|u| + iπ`, `u^q = |u|^q exp(iqπ)`, for a rational or irrational constant `q`:
  `x^(-√2)` at `0⁻` is infinite in a direction of the complex plane), so `(x - 5)^(1//3)` tends to `1 + √3 i`
  at `-3`, `(t + 1)*cos(log(-t - 1))` to 0 at `-1⁺`, and `x*log(x)` to 0 from both sides;
* `floor` and `ceil`, and `trunc`, `mod` and `rem` written with them
  (`mod(u, v) = u - v*floor(u/v)`): where the argument has a finite limit, by its side of
  the integer; where it tends to `±∞`, as `u - frac(u)`, `frac(u)` bounded in `[0, 1)`, so
  `x*floor(1/x)` tends to 1 at 0 and `floor(x) - x` has no limit;
* `exp`, and `log` (one or two arguments);
* trigonometric: `sin`, `cos`, `tan`, `sec`, `csc`, `cot`;
* inverse trigonometric: `asin`, `acos`, `atan`, `asec`, `acsc`, `acot`; `asin`, `acos`,
  `asec` and `acsc` of an argument in `x` take their principal values where it leaves
  their real domain, `acos(u) = -i acosh(u)` for `u > 1` (the value of Julia's `acos` at
  `u + 0im`), so `acos(1 + x)` tends to 0 at `0⁺`;
* hyperbolic: `sinh`, `cosh`, `tanh`, `sech`, `csch`, `coth`;
* inverse hyperbolic: `asinh`, `acosh`, `atanh`, `asech`, `acsch`, `acoth`; `acosh`,
  `atanh`, `asech` and `acoth` of an argument in `x` take their principal values,
  `acosh(u) = i acos(u)` for `-1 < u < 1`, so `asech(x)` tends to `-iπ/2` at `+∞`. On a
  branch cut, the inverse trigonometric and hyperbolic functions take the values of
  Julia's functions at `u + 0im` (`asech(2 + 0im) = -iπ/3`, as Julia computes it from
  `1/(2 + 0im) = 1/2 - 0im`);
* the error function `erf` and `erfc`, as in SpecialFunctions.jl, and `erf(u, v) = erf(v) - erf(u)`;
* `lambertw`, the principal branch of Lambert's W function (also written `lambertw(u, 0)`),
  for an argument that tends to `+∞` (`W(u) = log(u) - log(log(u)) + …`) or to a limit at or
  above the branch point `-1/e` (`W(-1/e + t) = -1 + √(2et) - ⋯`); the lower branch
  `lambertw(u, -1)`, for `-1/e ≤ u < 0` (it tends to `-∞` as `u → 0⁻`); and
  `lambertwbp(u, k) = lambertw(-1/e + u, k) + 1`, as in LambertW.jl. An answer such as
  `lambertw(1)` is built with LambertW.jl's `lambertw`, or the input package's own;
* the polylogarithms of PolyLog.jl: `li0`, …, `li6` and `li(n, u)` for any integer order `n`
  (also `polylog(n, u)`), real for `u ≤ 1` (a rational function of `u` for `n ≤ 0`), for an
  argument that tends to `-∞` (by the inversion formula, `li3(u) = -log(-u)^3/6 - ⋯`), to 1
  from below (`li3(u) = ζ(3) + ζ(2) μ + μ² (3/2 - log(-μ))/2 + ⋯`, `μ = log(u)`), or to a
  limit below 1; and their real parts, `reli1`, …, `reli4` and `reli(n, u)`, for any real
  argument. An answer such as `li3(1//2)` is built with the function as the input writes it
  (`li3`, `li(3, ⋅)` or `polylog(3, ⋅)`), else with PolyLog.jl's;
* the hypergeometric functions of HypergeometricFunctions.jl, `_₁F₁(a, b, z)`,
  `_₂F₁(a, b, c, z)`, `_₃F₂(a₁, a₂, a₃, b₁, b₂, z)` and `pFq((a₁, …), (b₁, …), z)`, with
  parameters free of `x`. A series that terminates is a polynomial, equal upper and lower
  parameters cancel (`_₁F₁(a, a, z) = exp(z)`), and at a point where the function is analytic
  the limit is taken by its Taylor series (coefficients such as `_₂F₁(3//2, 4//3, 7//2, 1//2)`).
  `_₁F₁` is taken at `±∞` by its asymptotic series (DLMF 13.7.2, with the real part of the
  exponentially smaller term, so that `_₁F₁(1, 2, x) = (exp(x) - 1)/x` is exact); `_₂F₁` at
  `1` from below and at `-∞` by the connection formulas, with their logarithmic forms when
  `c - a - b` (at 1) or `a - b` (at `-∞`) is an integer (`_₂F₁(1, 1, 2, -x) = log(1 + x)/x`).
  `_₂F₁(a, b, c, 1)` is Gauss's sum. `_₃F₂` with rational parameters is taken at `1` from
  below by its local (Frobenius) series in `1 - x`, of the exponents 0, 1 and the excess
  `s = b₁ + b₂ - a₁ - a₂ - a₃`, its constants being values `_₃F₂(…, 1)` (continued by
  Thomae's relations for `s < 0`). For an integer `s >= 0` a logarithm enters, and the
  constant term after it, the finite part of a divergent series, has no closed form: a limit
  that needs it fails. (HypergeometricFunctions.jl does not evaluate `_₃F₂` at `1`
  accurately; GruntzLimit uses its own summation there.)
  `_₀F₁(b, z)` (rational `b`) is taken at `±∞` as `Γ(b) z^((1-b)/2) besseli(b - 1, 2√z)`, and
  as the oscillating `Γ(b) y^((1-b)/2) besselj(b - 1, 2√y)` at `z = -y`.
  On the branch cut `z > 1` of `_₂F₁` and `_₃F₂` the function is not real;
* `gamma`, `loggamma` and `factorial`, for an argument that tends to `+∞` (by Stirling's
  series), to a finite limit (by its Taylor series, or its Laurent series at a pole, so that
  `x*gamma(x)` tends to 1 at 0), or is constant. Coefficients such as `ψ(1/2)` come back as
  `polygamma(0, 1//2)`. `gamma(x + k)`, with `k` an integer, is reduced to
  `x (x + 1) ⋯ (x + k - 1) gamma(x)`, so that ratios such as `factorial(n + 1)/factorial(n)`
  cancel;
* `digamma`, `trigamma` and `polygamma(k, u)` (an integer `k ≥ 0`), for an argument that
  tends to `+∞` (`ψ(u) = log(u) - 1/(2u) - ⋯`), to a finite limit (by Taylor's series, or
  at a pole by `ψ(u) = ψ(u + 1) - 1/u`, so that `digamma(y) + 1/y` tends to `-γ` at 0), or
  is constant; exact at the positive integers (`polygamma(2, 3) = 9/4 - 2ζ(3)`). An order
  in `x` that tends to an integer `m ≥ 0` is allowed at an argument with a finite limit
  that is not a pole, as `polygamma(m, u) + O(ν - m)`: `polygamma(2 + 1/x, 3 + exp(-x))`
  tends to `9/4 - 2ζ(3)`, while a limit that needs the dependence on the order fails;
* `sinint`, `cosint` and `erfi`, as in SpecialFunctions.jl; `cosint` of a negative argument
  is its principal value `cosint(-u) = cosint(u) + iπ`, so that `cosint(3x) - cosint(x)`
  tends to `log(3)` from both sides of 0. At finite points by their Taylor series
  (`cosint(u) = γ + log(u) + …` near 0), and at `±∞` with their asymptotic expansions, as
  `sinint(u) = π/2 - f(u) cos(u) - g(u) sin(u)`, so that `sinint(x)` tends to `π/2` while
  `x*(π/2 - sinint(x))` has no limit;
* `expinti`, the exponential integral Ei, as in SpecialFunctions.jl: at `±∞` by
  `Ei(u) = exp(u)/u (1 + 1/u + 2/u^2 + …)`, and at finite points by its Taylor series
  (`Ei(u) = γ + log|u| + …` near 0);
* `besselj(ν, u)` (also `besselj0`, `besselj1`), at a finite limit: at 0 as
  `(u/2)^ν/Γ(ν + 1) (1 + O(u²))`, for a parameter order too (`besselj(7, z)/z^7` tends to
  `1/645120`), elsewhere by Taylor's series; at `+∞` (rational `ν`) by Hankel's expansion
  `sqrt(2/(πu)) (cos(ω) P(u) - sin(ω) Q(u))`, `ω = u - νπ/2 - π/4`, the oscillation then
  decided as for `sin` (`besselj(0, x)` tends to 0), and at `-∞` for an integer order;
* `besselk(ν, u)` and `besseli(ν, u)`, for a rational order `ν`: at `+∞` by Hankel's
  expansions `K_ν(u) = sqrt(π/(2u)) exp(-u) (1 + (4ν^2 - 1)/(8u) + …)` and
  `I_ν(u) = exp(u)/sqrt(2πu) (1 - (4ν^2 - 1)/(8u) + …)`, by their Taylor series at finite
  points, and at 0 by their series there (`K_1(u) = 1/u + …`, so `x*besselk(1, x)` tends to 1).
  For a negative argument, their principal values: `K_ν(-v) = exp(-iνπ) K_ν(v) - iπ I_ν(v)`;
* `zeta(u)`, Riemann's zeta function (also SymJ's `_zeta_num`), for an argument with a finite
  limit: exact at the integers (`ζ(2) = π²/6`, `ζ(0) = -1/2`, `ζ(-1) = -1/12`), otherwise
  `zeta(c)`; at the pole 1 as `1/(u - 1) + γ + O(u - 1)`, so `(x - 1)*zeta(x)` tends to 1.
  Its derivatives are not known, so a limit that needs them (`(zeta(x) - zeta(2))/(x - 2)`)
  fails, as does `zeta(u)` for `u` tending to `±∞`;
* `airyai`, `airybi`, `airyaiprime` and `airybiprime`, for an argument that is positive near
  the limit point (`+∞` included), through `Ai(u) = sqrt(u/3) K_{1/3}(ζ)/π`,
  `Bi(u) = sqrt(u/3) (I_{-1/3}(ζ) + I_{1/3}(ζ))`, `Ai'(u) = -u K_{2/3}(ζ)/(π√3)` and
  `Bi'(u) = u/√3 (I_{-2/3}(ζ) + I_{2/3}(ζ))`, `ζ = 2u^(3/2)/3`, so that
  `airybi(x)*x^(1//4)*exp(-2x^(3//2)/3)` tends to `1/√π`. Answers at finite points come back
  in terms of `besselk` and `besseli`, whose orders for a constant argument are brought into
  `[-1, 1]` by the recurrences. For an argument that tends to `-∞` they oscillate, as
  `Ai(-v) ~ sin(ζ + π/4)/(√π v^(1/4))`: `airyai(-x)` tends to 0 and `x^(1//4)*airyai(-x)`
  has no limit. Other arguments that are not positive near the limit point are not
  supported;
* complex values: an expression with the imaginary unit (`im`, or a complex number) is split
  into its real and imaginary parts, whose limits are taken separately. Arithmetic, `exp`,
  `log`, powers, `sin`, `cos`, `atan` and the functions written with them (`tan`, `sinh`, ...),
  `abs`, `real`, `imag`, `conj` and `angle` are understood for complex arguments (`log`
  and fractional powers on their principal branch, so `sqrt(-1 + im*x)` tends to `im`
  from the right and to `-im` from the left); other functions only for real ones. So
  `exp(-(2 + 3im)*x)` tends to 0 at `+∞` and `sqrt(2 + im*x)` to `sqrt(2)` at 0. A
  rational answer comes back as a `Complex`. The limit point and the variable are real.

Inside the package, most of these are rewritten in terms of `sin`, `cos`, `atan`, `erf`, `exp` and `log`.
An answer involving them is correct, but it may be written differently from the input.
For example, ``\arcsin(1/2)`` comes back in terms of `atan`:

```@example expr
L = gruntz_limit(:(asin(x)), :x, 1//2)
```

```@example expr
eval(L) ≈ π/6
```

SymEngine simplifies the same answer when it is rebuilt:

```@example sym
gruntz_limit(asin(x), x, 1//2)
```

Each operation can be given as a Julia `Function` or as its `Symbol` name. The named constants `pi`/`π`, `E`/`ℯ`,
`EulerGamma`, `Catalan` and `GoldenRatio` are recognised. In an `Expr`, the bare symbols
`pi`, `π` and `ℯ` are treated as these constants, not as parameters:

```@example expr
gruntz_limit(:(x * (atan(x) - pi/2)), :x)
```

Anything else gives a
[`GruntzError`](@ref):

```@example expr
try
    gruntz_limit(:(zeta(x)), :x)
catch err
    err
end
```

### Unknown functions

A function that the package does not know is an error, unless the keyword `functions` says
how the input writes unknown functions and their derivatives (see
[`GruntzLimit.UnknownFunctions`](@ref)). They are then taken to be smooth near the finite
point where their arguments tend, and are expanded by Taylor's formula, so that limits of
difference quotients are derivatives: `(u(c + h) - u(c))/h` tends to `u'(c)` and
`(u(c + h) - 2u(c) + u(c - h))/h^2` to `u''(c)`. Functions of several arguments give partial
derivatives. Their values and derivatives at a point are parameters: signs can be given for
them, and `gruntz_cases` splits on them. Nothing is known of them at infinity.

## Parameters and cases

A parameter is taken to be a real number of unknown sign. `gruntz_limit` answers when the
limit does not depend on the sign, as for

```@example expr
gruntz_limit(:(x^a / exp(x)), :x)
```

which is 0 whatever `a` is. A constant in the parameters that vanishes identically as a
rational function (with `cos(a)^2 = 1 - sin(a)^2`), such as `(1 + n)^-1 + n (1 + n)^-1 - 1`
or `sin(a)^2 + cos(a)^2 - 1`, is recognised as 0, and such rational functions are reduced to
lowest terms, so `(n + 1) x^(n + 1)/(x^(n + 1) - 1) - x/(x - 1)` tends to `n/2` at 1.
When the limit depends on the sign of a constant, a
[`GruntzError`](@ref) names the constant:

```@example expr
try
    gruntz_limit(:(x^(a - 2)), :x)
catch err
    err
end
```

### A limit for each case

[`gruntz_cases`](@ref) computes the limit for each case of the parameters. When the limit
depends on the sign of a constant such as `a - 2`, it is computed for `a < 2`, `a == 2`
and `a > 2`. The case `a == 2` is computed by substituting `a = 2`. Cases with the same
limit are merged:

```@example expr
gruntz_cases(:(x^(a - 2)), :x)
```

```@example expr
gruntz_cases(:(x^a * log(x)), :x, 0)
```

A limit can be `:undefined` for some parameters (`a^x` needs `a > 0`), or `:nolimit`
(the one-sided limits differ):

```@example expr
gruntz_cases(:(a^x), :x)
```

```@example expr
gruntz_cases(:(1/(x - a)), :x, 0; dir = :both)
```

`gruntz_limit` takes a constant that it cannot decide to be nonzero, and so gives the
generic answer `a/b` here. `gruntz_cases` also gives the cases `b == 0`:

```@example expr
gruntz_limit(:((a*x^2 + x)/(b*x^2 + 1)), :x)
```

```@example expr
gruntz_cases(:((a*x^2 + x)/(b*x^2 + 1)), :x)
```

The result is a [`GruntzLimit.LimitCases`](@ref), a vector of `conditions => limit` pairs.
Each condition is a [`GruntzLimit.CaseCondition`](@ref), with terms of the input's type:

```@example expr
cs = gruntz_cases(:(sqrt(x^2 + a*x) - b*x), :x)
[(string.(conds), v) for (conds, v) in cs]
```

A `LimitCases` is a vector, so `cs[1]`, `cs[end]` and `filter` work. Calling it with
values of the parameters gives the limit for those values. The values are given as pairs
`parameter => value` (or a `Dict`), with the parameters written as in `signs` below.
Indexing with them gives the case, `conditions => limit`:

```@example expr
cs = gruntz_cases(:((a^x + b^x)^(1/x)), :x)
cs(:a => 2, :b => 3), cs(:a => -1, :b => 2)
```

```@example expr
cs[:a => 2, :b => 3]
```

A condition `c == 0` is solved for a parameter when it is linear in one, also with other
parameters as coefficients (`a*b + 1 == 0` as `a = -1/b`, with `b != 0`), and `exp(u) - 1 == 0`
is solved as `u == 0`. A case whose condition cannot be solved (`a^3 + a + 1 == 0`, say) is
computed with the condition kept: quantities that are 0 under it are taken as 0, and a
division by one makes the limit `:undefined`. Merging is pairwise, so a union of several
cases may be listed in parts.

### Giving signs

TermInterface has no way to state assumptions, so signs are given with the `signs` keyword,
to `gruntz_limit` or `gruntz_cases`. They are pairs `c => s`. Here `c` is a parameter or an
expression in the parameters. `s` is one of `:positive`, `:negative`, `:nonnegative`,
`:nonpositive`, `:nonzero` or `:zero`. For `:zero`, the equation `c = 0` is solved for a
parameter, which is substituted:

```@example expr
gruntz_limit(:(x^a), :x; signs = Dict(:a => :positive))
```

```@example expr
gruntz_limit(:(x^(a - 2)), :x; signs = Dict(:(a - 2) => :negative))
```

```@example expr
gruntz_cases(:(x^a / (1 + x^b)), :x; signs = Dict(:b => :positive))
```

```@example expr
gruntz_cases(:(x^a), :x; signs = Dict(:a => :nonnegative))
```

Write the keys the way `f` is written: `Symbol`s and `Expr`s for an `Expr`, and terms of
the same package otherwise:

```@example sym
@vars b
gruntz_limit(exp(a*b*x), x; signs = Dict(a => :positive, b => :negative))
```

```@example sym
gruntz_limit(x^(a - 2), x; signs = Dict(a - 2 => :negative))
```

Signs that follow from those given are used. Linear consequences (`a > 2` from `a - 2 > 0`)
are found by Fourier–Motzkin elimination. Products, quotients, powers and logarithms of
parameters take their signs from their factors (`log(a)` has the sign of `a - 1`).

Signs that leave a logarithm or a fractional power of the parameters without a valid
argument (`log(a*x)` or `sqrt(a)` with `a` negative) make the limit undefined: a
`GruntzError` of kind `:undefined`. Without such signs, `gruntz_limit` takes the
parameters to be values for which `f` is defined, as it takes them to be nonzero.

## When there is no limit

A [`GruntzError`](@ref) is also thrown when the limit does not exist. For example, bounded
oscillation:

```@example sym
try
    gruntz_limit(sin(x), x)
catch err
    err
end
```

An oscillating subexpression does not prevent a limit, when bounds decide it: a bounded
factor times something that tends to 0, a bounded term next to one that tends to ±∞, or
something that tends to ±∞ times a factor bounded away from 0:

```@example sym
gruntz_limit(sin(x)/x, x), gruntz_limit(x + cos(x), x), gruntz_limit(x*(2 + sin(x)), x)
```

A term that dominates a bounded one is kept (`x + 2cos(x)` behaves as `x`), so
`x/(x + 2cos(x))` tends to 1. A fractional power of a bounded factor that changes sign
is complex, and only its modulus is bounded: `sqrt(x*sin(1/x))` tends to 0 at `0⁺`, and
`log(2 + sqrt(atan(x)*sin(1/x)))` to `log(2)`. When the bounds do not decide, the error
is of kind `:fail` (`sin(x)^2 + cos(x)^2`: `sin` and `cos` are bounded independently), and of kind
`:nolimit` only where the limit is known not to exist, as for `sin(x)`. An infinite limit in
a direction of the complex plane other than `±∞`, as of `cosint(x)` at `0⁻`, is a
`GruntzError` of kind `:complex_infinity` (in `gruntz_cases`, that error is the case's value).

Or one-sided limits that disagree, with `dir = :both`:

```@example sym
try
    gruntz_limit(x/abs(x), x, 0; dir = :both)
catch err
    err
end
```
