# Julia `Expr` input: the variable (and any parameter) is a `Symbol`. Rational
# and infinite limits come back as numbers; others as unevaluated `Expr`s.

# evaluate a returned expression, binding the parameters `a` and `b`
ev(r; a = 2.0, b = 3.0) = eval(:(let a = $a, b = $b; $r end))

@testset "Expr" begin
    @testset "limits at Inf" begin
        @test gruntz_limit(:(x), :x) == Inf
        @test gruntz_limit(:(1/x), :x) == 0
        @test gruntz_limit(:(inv(x)), :x) == 0
        @test gruntz_limit(:(x^2 * exp(-x)), :x) == 0
        @test gruntz_limit(:(log(x)/x), :x) == 0
        @test gruntz_limit(:((x^2 + 1) / (2x^2 - 3)), :x) == 1//2
        @test gruntz_limit(:(sqrt(x^2 + x) - x), :x) == 1//2
        @test gruntz_limit(:(cbrt(x^3 + x^2) - x), :x) == 1//3
        @test gruntz_limit(:(exp(x + exp(-x)) - exp(x)), :x) == 1
        @test gruntz_limit(:(exp(x) / x^100), :x) == Inf
        @test gruntz_limit(:(-exp(x)), :x) == -Inf
        @test gruntz_limit(:(x * sin(1/x)), :x) == 1
        @test gruntz_limit(:(log(x + 1) - log(x)), :x, Inf) == 0
        @test gruntz_limit(:(x^x / exp(x)), :x) == Inf
        @test gruntz_limit(:(x^(1/x)), :x) == 1
        @test gruntz_limit(:(x - x), :x) == 0
        @test gruntz_limit(:(2.5x / x), :x) == 5//2
        @test gruntz_limit(:(x^2), :x, -Inf) == Inf
    end

    @testset "finite points and one-sided limits" begin
        @test gruntz_limit(:(sin(x)/x), :x, 0) == 1
        @test gruntz_limit(:((exp(x) - 1)/x), :x, 0) == 1
        @test gruntz_limit(:(1/x), :x, 0; dir = :+) == Inf
        @test gruntz_limit(:(1/x), :x, 0; dir = :-) == -Inf
        @test gruntz_limit(:(exp(1/x)), :x, 0; dir = :+) == Inf
        @test gruntz_limit(:(exp(1/x)), :x, 0; dir = :-) == 0
        @test gruntz_limit(:(x * log(x)), :x, 0) == 0
        @test gruntz_limit(:(x^x), :x, 0) == 1
        @test gruntz_limit(:(x + 1/x), :x, 3) == 10//3
        @test gruntz_limit(:((cos(sin(x)) - cos(x))/x^4), :x, 0) == 1//6
        @test gruntz_limit(:(1/x^2 - 1/sin(x)^2), :x, 0) == -1//3
    end

    @testset "hyperbolic and other functions" begin
        @test gruntz_limit(:(tan(x)/x), :x, 0) == 1
        @test gruntz_limit(:(sinh(x)/x), :x, 0) == 1
        @test gruntz_limit(:(tanh(x)), :x) == 1
        @test gruntz_limit(:(cosh(x)/exp(x)), :x) == 1//2
        r = gruntz_limit(:(log(2, x)/log(x)), :x)
        @test r isa Expr && ev(r) ≈ 1/log(2)
    end

    @testset "reciprocal and inverse trigonometric/hyperbolic functions" begin
        @test gruntz_limit(:(x * cot(x)), :x, 0) == 1
        @test gruntz_limit(:(sec(x)), :x, 0) == 1
        @test gruntz_limit(:(x * csc(x)), :x, 0) == 1
        @test gruntz_limit(:(cot(x) - 1/x), :x, 0) == 0
        @test gruntz_limit(:(coth(x)), :x) == 1
        @test gruntz_limit(:(x * coth(x)), :x, 0) == 1
        @test gruntz_limit(:(exp(x) * sech(x)), :x) == 2
        @test gruntz_limit(:(asin(x)/x), :x, 0) == 1
        @test gruntz_limit(:(asin(1/x) * x), :x) == 1
        @test gruntz_limit(:(asin(sin(x))/x), :x, 0) == 1
        @test gruntz_limit(:(acos(x)), :x, 1; dir = :-) == 0
        @test gruntz_limit(:(acos(x)), :x, -1; dir = :+) === π
        @test gruntz_limit(:(asec(x)), :x, 1; dir = :+) == 0
        @test gruntz_limit(:(acot(x)), :x) == 0
        @test gruntz_limit(:(acot(x)), :x, 0; dir = :+) == :($(1//2) * $π)
        @test gruntz_limit(:(asinh(x)/x), :x, 0) == 1
        @test gruntz_limit(:(sinh(asinh(x))/x), :x) == 1
        @test gruntz_limit(:(acosh(x) - log(x)), :x) == :(log(2))

        # constant answers are correct, though written in terms of atan, log, sqrt
        for (f, x0, val) in [(:(asin(x)), 1//2, π/6), (:(acos(x)), 1//2, π/3),
                             (:(acsc(x)), 2, π/6), (:(tanh(atanh(x))), 1//2, 1/2)]
            @test ev(gruntz_limit(f, :x, x0)) ≈ val
        end

        # complex-valued near the limit point, on the principal branch
        @test eval(gruntz_limit(:(asin(x)), :x, 1; dir = :+)) ≈ π/2
        @test eval(gruntz_limit(:(acosh(x)), :x, 0)) ≈ π/2*im   # i acos(x) on the principal branch
    end

    @testset "exact Expr results" begin
        @test gruntz_limit(:((1 + 1/x)^x), :x) == :(exp(1))
        @test gruntz_limit(:(atan(x)), :x) == :($(1//2) * $π)
        @test gruntz_limit(:(atan(x)), :x, -Inf) == :($(-1//2) * $π)
        @test gruntz_limit(:(atan(1/x)), :x, 0; dir = :-) == :($(-1//2) * $π)
        @test gruntz_limit(:(sqrt(x)), :x, 2) == :(sqrt(2))

        for (f, x0, kw, val) in [
                (:(atan(exp(x))), Inf, (;), π/2),
                (:(atan(x^2 - x)), Inf, (;), π/2),
                (:(atan(1/x)), 0, (dir = :+,), π/2),
                (:((sin(x)/x)^(1/x^2)), 0, (;), exp(-1/6)),
                (:(sqrt(1 - cos(2x))/x), 0, (dir = :+,), sqrt(2)),
                (:(sqrt(1 - cos(2x))/x), 0, (dir = :-,), -sqrt(2)),
            ]
            r = gruntz_limit(f, :x, x0; kw...)
            @test r isa Expr
            @test ev(r) ≈ val
        end
        @test eval(gruntz_limit(:(atan(x)), :x)) ≈ π/2
    end

    @testset "arctangent" begin
        @test gruntz_limit(:(atan(x)/x), :x) == 0
        @test gruntz_limit(:(x * atan(1/x)), :x) == 1
        @test gruntz_limit(:(x^2 * (atan(x + 1) - atan(x))), :x) == 1
        @test gruntz_limit(:(atan(x)/x), :x, 0) == 1
        @test gruntz_limit(:((atan(x) - x)/x^3), :x, 0) == -1//3
    end

    @testset "error function" begin
        @test gruntz_limit(:(erf(x)), :x) == 1
        @test gruntz_limit(:(erf(x)), :x, -Inf) == -1
        @test gruntz_limit(:(erfc(x)), :x) == 0
        @test gruntz_limit(:(erf(x)), :x, 1) == :(erf(1))
        @test ev(gruntz_limit(:(erf(x)/x), :x, 0)) ≈ 2/sqrt(π)
        @test ev(gruntz_limit(:((erf(x) - 2x/sqrt(pi))/x^3), :x, 0)) ≈ -2/(3sqrt(π))
        @test ev(gruntz_limit(:((erf(x + 1) - erf(1))/x), :x, 0)) ≈ 2/(sqrt(π)*ℯ)
        @test ev(gruntz_limit(:(erf(1/x)*x), :x)) ≈ 2/sqrt(π)
        # erf(u) = 1 - exp(-u^2) erfs(u) for u -> oo: the exponential is in the mrv set
        @test ev(gruntz_limit(:(x*exp(x^2)*erfc(x)), :x)) ≈ 1/sqrt(π)
        @test ev(gruntz_limit(:(x*exp(x^2)*(1 + erf(x))), :x, -Inf)) ≈ -1/sqrt(π)
        @test ev(gruntz_limit(:(x^2*exp(x^4)*(1 - erf(x^2))), :x)) ≈ 1/sqrt(π)
        @test ev(gruntz_limit(:(x^3*(exp(x^2)*erfc(x) - 1/(sqrt(pi)*x))), :x)) ≈ -1/(2sqrt(π))
        @test gruntz_limit(:(log(erfc(x))/x^2), :x) == -1
        @test gruntz_limit(:(erf(exp(x))^exp(x^2)), :x) == 1
        # erfs of an argument that is a constant for w but tends to infinity with x
        @test ev(gruntz_limit(:((erf(x - exp(-x)) - erf(x))*exp(x^2 + x)), :x)) ≈ -2/sqrt(π)
        @test gruntz_limit(:(erf(a*x)), :x; signs = Dict(:a => :negative)) == -1
        @test [join(string.(c.first), ", ") => c.second for c in gruntz_cases(:(erf(a*x)), :x)] ==
              ["a < 0" => -1, "a == 0" => 0, "a > 0" => 1]
    end

    @testset "absolute value" begin
        @test gruntz_limit(:(x/abs(x)), :x, 0; dir = :+) == 1
        @test gruntz_limit(:(x/abs(x)), :x, 0; dir = :-) == -1
        @test_throws GruntzError gruntz_limit(:(x/abs(x)), :x, 0; dir = :both)
        @test gruntz_limit(:(abs(x)), :x, 0) == 0
        @test gruntz_limit(:(abs(x)), :x, -Inf) == Inf
        @test gruntz_limit(:(abs(x)/x), :x, -Inf) == -1
        @test gruntz_limit(:(abs(x - 1)/(x - 1)), :x, 1; dir = :-) == -1
        @test gruntz_limit(:(abs(sin(x))/x), :x, 0; dir = :+) == 1
        @test gruntz_limit(:(abs(x^2 - 4)/(x - 2)), :x, 2; dir = :+) == 4
        @test gruntz_limit(:(abs(x^2 - 4)/(x - 2)), :x, 2; dir = :-) == -4
    end

    @testset "floor and ceil" begin
        @test gruntz_limit(:(floor(x)), :x, 0; dir = :+) == 0
        @test gruntz_limit(:(floor(x)), :x, 0; dir = :-) == -1
        @test_throws GruntzError gruntz_limit(:(floor(x)), :x, 0; dir = :both)
        @test gruntz_limit(:(ceil(x)), :x, 0; dir = :+) == 1
        @test gruntz_limit(:(ceil(x)), :x, 0; dir = :-) == 0
        @test gruntz_limit(:(floor(x)), :x, 2; dir = :-) == 1
        @test gruntz_limit(:(ceil(x)), :x, 2; dir = :+) == 3
        @test gruntz_limit(:(floor(x)), :x, 1//2) == 0
        @test gruntz_limit(:(floor(x)), :x, π) == 3
        @test gruntz_limit(:(floor(cos(x))), :x, 0) == 0
        @test gruntz_limit(:(floor(1 - exp(-x))), :x) == 0
        # mod(u, v) = u - v floor(u/v), rem with trunc (SymPy #25230)
        @test gruntz_limit(:(mod(x, 3)), :x, 3; dir = :-) == 3
        @test gruntz_limit(:(mod(x, 3)), :x, 3; dir = :+) == 0
        @test_throws GruntzError gruntz_limit(:(mod(x, 3)), :x, 3; dir = :both)
        @test gruntz_limit(:(mod(x, -3)), :x, 3; dir = :+) == -3
        @test gruntz_limit(:(rem(x, 3)), :x, -3; dir = :+) == -3
        @test gruntz_limit(:(rem(x, 3)), :x, -3; dir = :-) == 0
        @test gruntz_limit(:(trunc(x)), :x, -1; dir = :+) == 0
        @test gruntz_limit(:(trunc(x)), :x, -1; dir = :-) == -1
        @test gruntz_limit(:(trunc(x)), :x, 0) == 0
        @test_throws GruntzError gruntz_limit(:(mod(x, 0)), :x, 1)
        @test gruntz_limit(:(floor(exp(-x) + 1)), :x) == 1
        # an integer limit recognised numerically, approached from above
        @test gruntz_limit(:(floor(log(8)/log(2) + 1/x)), :x) == 3
        # nested, and inside abs
        @test gruntz_limit(:(floor(floor(x)/2 + x)), :x, 1; dir = :-) == 0
        @test gruntz_limit(:(abs(floor(x) - 1/2)), :x, 0; dir = :-) == 3//2
        @test gruntz_limit(:(floor(7//2) + floor(x)), :x, 0; dir = :+) == 3
        # a constant with a parameter stays; a limit point with one is an error
        @test gruntz_limit(:(floor(a) * x / x), :x) == :(floor(a))
        @test_throws GruntzError gruntz_limit(:(floor(a + 1/x)), :x)
        # the side of the jump depends on the sign of a parameter
        @test gruntz_limit(:(floor(1 + a/x)), :x; signs = Dict(:a => :negative)) == 0
        cs = gruntz_cases(:(floor(1 + a/x)), :x)
        @test [string(only(c.first)) => c.second for c in cs] == ["a < 0" => 0, "a >= 0" => 1]
        # a diverging argument: floor(u) = u - fracpart(u), fracpart bounded in [0, 1)
        # (SymPy #21310)
        @test gruntz_limit(:(floor(x)), :x) == Inf
        @test gruntz_limit(:(x * floor(1/x)), :x, 0; dir = :+) == 1
        @test gruntz_limit(:(x * floor(1/x)), :x, 0; dir = :-) == 1
        @test gruntz_limit(:(floor(x)/x), :x) == 1
        @test gruntz_limit(:(ceil(x^2)/x^2), :x) == 1
        @test gruntz_limit(:(floor(-x)), :x) == -Inf
        @test_throws GruntzError gruntz_limit(:(floor(x) - x), :x)
    end

    @testset "sign" begin
        @test gruntz_limit(:(sign(x)), :x, 0; dir = :+) == 1
        @test gruntz_limit(:(sign(x)), :x, 0; dir = :-) == -1
        @test_throws GruntzError gruntz_limit(:(sign(x)), :x, 0; dir = :both)
        # the argument may diverge; only its eventual sign matters
        @test gruntz_limit(:(sign(x^2 - x)), :x) == 1
        @test gruntz_limit(:(sign(exp(-x) - exp(-2x))), :x) == 1
        @test gruntz_limit(:(sign(x - 1) / sign(x - 2)), :x, 3//2) == -1
        @test_throws GruntzError gruntz_limit(:(sign(sin(x))), :x)      # no eventual sign
        # constants
        @test gruntz_limit(:(sign(pi - 3) * x / x), :x) == 1
        @test gruntz_limit(:(sign(-2) + sign(0)), :x) == -1
        # nested, with abs and floor
        @test gruntz_limit(:(abs(sign(x - 1))), :x, 1; dir = :-) == 1
        @test gruntz_limit(:(sign(floor(x) - 1/2)), :x, 1; dir = :-) == -1
        # parameters: a constant sign stays; otherwise cases on the sign of the parameter
        @test gruntz_limit(:(sign(a) * x / x), :x) == :(sign(a))
        @test gruntz_limit(:(sign(a*x)), :x; signs = Dict(:a => :negative)) == -1
        @test_throws GruntzError gruntz_limit(:(sign(a*x)), :x)
        shown(cs) = [join(string.(c.first), ", ") => c.second for c in cs]
        @test shown(gruntz_cases(:(sign(a*x)), :x)) == ["a < 0" => -1, "a == 0" => 0, "a > 0" => 1]
        @test shown(gruntz_cases(:(x^sign(a)), :x)) == ["a < 0" => 0, "a == 0" => 1, "a > 0" => Inf]
    end

    @testset "parameters" begin
        @test gruntz_limit(:((1 + a/x)^x), :x) == :(exp(a))
        @test gruntz_limit(:(sqrt(x^2 + a*x) - x), :x) == :($(1//2) * a)
        @test gruntz_limit(:(sin(a*x)/x), :x, 0) == :a
        @test gruntz_limit(:((x^x - x^a)/(a^x - a^a)), :x, :a) == 1

        # parameter or expression as the limit point
        r = gruntz_limit(:(x^2 + a*x), :x, :a)
        @test r isa Expr && ev(r; a = 3) ≈ 18
        r = gruntz_limit(:(exp(x)/x), :x, :b)
        @test r isa Expr && ev(r; b = 3) ≈ exp(3)/3
        r = gruntz_limit(:(x^2), :x, :(a + 1))
        @test r isa Expr && ev(r; a = 3) ≈ 16

        # a = -(-a): powers of a and of -a are joined, so these zeros are recognised
        @test gruntz_limit(:(a/sqrt(-a) + sqrt(-a)), :x) == 0
        @test gruntz_limit(:((a/sqrt(-a) + sqrt(-a))*exp(x) + 1), :x) == 1
        @test gruntz_limit(:((a/sqrt(-2a) + sqrt(-2a)/2)*x), :x) == 0
        @test gruntz_limit(:((a*b/sqrt(-a*b) + sqrt(-a*b))*x), :x) == 0
        @test gruntz_limit(:((a/cbrt(-a) + cbrt(-a)^2)*x), :x) == 0
        @test gruntz_limit(:((1/sqrt(2) - sqrt(2)/2)*a*x), :x) == 0
        @test gruntz_limit(:((a/sqrt(-a))*x), :x) == -Inf
    end

    @testset "signs of parameters (experimental)" begin
        @test gruntz_limit(:(x^a * exp(-b*x)), :x; signs = Dict(:a => :positive, :b => :positive)) == 0
        @test gruntz_limit(:(exp(a*b*x)), :x; signs = Dict(:a => :positive, :b => :negative)) == 0
        @test gruntz_limit(:(x^a), :x, 0; signs = [:a => :positive]) == 0
        @test_throws GruntzError gruntz_limit(:(x^a), :x, 0)
        @test (try gruntz_limit(:(x^a), :x, 0) catch e; e.kind end) === :sign
        @test gruntz_limit(:(x^a - x^b), :x; signs = Dict(:(a - b) => :positive, :b => :positive)) == Inf
        # signs that rule out a log or a fractional power make the limit undefined;
        # without them, a parameter is generic
        neg = Dict(:a => :negative)
        @test_throws GruntzError gruntz_limit(:(log(a*x)/x), :x; signs = neg)
        @test_throws GruntzError gruntz_limit(:(log(-a*x)*x), :x, 0; dir = :-, signs = neg)
        @test gruntz_limit(:(log(-a*x)*x), :x, 0; dir = :-, signs = Dict(:a => :positive)) == 0
        @test_throws GruntzError gruntz_limit(:(sqrt(a)*x + x), :x; signs = neg)
        @test_throws GruntzError gruntz_limit(:(x/sqrt(a - 1)), :x; signs = Dict(:(a - 1) => :negative))
        @test gruntz_limit(:(sqrt(a)*x), :x; signs = Dict(:a => :nonnegative)) == Inf
        @test gruntz_limit(:(sqrt(a)*x + x), :x) == Inf
        @test (try gruntz_limit(:(log(a*x)/x), :x; signs = neg) catch e; e.kind end) === :undefined
        # a product of parameters is split into logs and powers of positive factors
        nn = Dict(:a => :negative, :b => :negative)
        @test gruntz_limit(:(log(a*b*x) - log(x)), :x; signs = nn) == :(log(-1a) + log(-1b))
        @test gruntz_limit(:(log(a*b*x) - log(x)), :x) == :(log(a) + log(b))
        @test gruntz_limit(:(log(-a*b) + 0*x), :x; signs = Dict(:a => :negative, :b => :positive)) == :(log(-1a) + log(b))
        @test gruntz_limit(:(log(a^2*x) - log(x)), :x; signs = neg) == :(2 * log(-1a))
        @test gruntz_limit(:(sqrt(a*b)*x), :x; signs = nn) == Inf
        @test_throws GruntzError gruntz_limit(:(log(a*b*x)/x), :x; signs = Dict(:a => :negative, :b => :positive))
    end

    @testset "cases of parameters (experimental)" begin
        shown(cs) = Set((isempty(conds) ? "always" : join(string.(conds), " && ")) =>
                        (v isa Expr ? string(v) : v) for (conds, v) in cs)
        @test shown(gruntz_cases(:(x^(a - 2)), :x)) == Set(["a < 2" => 0, "a == 2" => 1, "a > 2" => Inf])
        # a condition linear in a parameter, or exp(u) - 1 = 0, is solved (SymPy #25298):
        # with ρ x = -1, exp(-x - y - ρ x y) = exp(-x)
        f = :(1 - exp(-x) - exp(-y) - exp(-x - y - r*x*y))
        # (checked at points: how the cases are grouped depends on the order of hashing,
        # which differs between Julia versions)
        at(cs, pts...) = (v = cs[Dict(pts)].second; v isa Expr ? string(v) : v)
        cs = gruntz_cases(f, :y)
        @test at(cs, :r => 1, :x => 1) == "1 + -1 * exp(x) ^ -1"
        @test at(cs, :r => -1//2, :x => 2) == "1 + -2 * exp(x) ^ -1"
        @test at(cs, :r => -1, :x => 2) == -Inf
        @test at(cs, :r => 0, :x => -3) == "1 + -1 * exp(x) ^ -1"
        @test gruntz_limit(f, :y; signs = Dict(:x => :positive, :r => :positive)) == :(1 + -1 * exp(x) ^ -1)
        @test shown(gruntz_cases(:(y^(a*b + 1)), :y)) ⊇ Set(["a < 0 && b > 0 && -1 + -1 * a * b == 0" => 1])
        @test gruntz_limit(:(y^(a*b + 1)), :y; signs = Dict(:(a*b + 1) => :zero)) == 1
        @test gruntz_limit(:(exp(y*(exp(a) - 1))), :y; signs = Dict(:(exp(a) - 1) => :zero)) == 1
        # one that is not solved: the limit under the condition (no error as a value)
        @test shown(gruntz_cases(:((a^3 + a + 1)*y), :y)) ==
              Set(["1 + a + a ^ 3 < 0" => -Inf, "1 + a + a ^ 3 == 0" => 0, "1 + a + a ^ 3 > 0" => Inf])
        @test shown(gruntz_cases(:(exp((a^2*b + a)*y)), :y)) ==
              Set(["a + a ^ 2 * b < 0" => 0, "a + a ^ 2 * b == 0" => 1, "a + a ^ 2 * b > 0" => Inf])
        @test shown(gruntz_cases(:(y/(a*b + 1)), :y)) ==
              Set(["1 + a * b < 0" => -Inf, "1 + a * b == 0" => :undefined, "1 + a * b > 0" => Inf])
        @test shown(gruntz_cases(:(x^a * log(x)), :x, 0)) == Set(["a <= 0" => -Inf, "a > 0" => 0])
        @test shown(gruntz_cases(:(a^x), :x)) ==
              Set(["a <= 0" => :undefined, "a > 0 && a < 1" => 0, "a == 1" => 1, "a > 1" => Inf])
        @test shown(gruntz_cases(:(1/(x - a)), :x, 0; dir = :both)) ==
              Set(["a != 0" => "-1 * a ^ -1", "a == 0" => :nolimit])
        @test shown(gruntz_cases(:((x^a + 1)^(1/log(x))), :x)) == Set(["a <= 0" => 1, "a > 0" => "exp(a)"])
        @test shown(gruntz_cases(:(sqrt(x^2 + a*x) - b*x), :x)) ==
              Set(["b < 1" => Inf, "b == 1" => "1//2 * a", "b > 1" => -Inf])
        @test shown(gruntz_cases(:(sin(a*x)/sin(b*x)), :x, 0; dir = :both)) ==
              Set(["b != 0" => "a * b ^ -1", "b == 0" => :undefined])
        @test shown(gruntz_cases(:(abs(x)/x), :x, :a; dir = :both)) ==
              Set(["a < 0" => -1, "a == 0" => :nolimit, "a > 0" => 1])
        # a negative coefficient with a parameter: the split is on the parameter's sign
        @test shown(gruntz_cases(:(log(-a*x)/x), :x)) == Set(["a < 0" => 0, "a >= 0" => :undefined])
        @test shown(gruntz_cases(:(log(-a*x)*x), :x, 0)) == Set(["a < 0" => 0, "a >= 0" => :undefined])
        @test shown(gruntz_cases(:(log(-a*x)*x), :x, 0; dir = :-)) == Set(["a <= 0" => :undefined, "a > 0" => 0])
        @test shown(gruntz_cases(:(log(a*x)*x), :x, 0; dir = :-)) == Set(["a < 0" => 0, "a >= 0" => :undefined])
        @test shown(gruntz_cases(:(log(-a*x)/x), :x, -Inf)) == Set(["a <= 0" => :undefined, "a > 0" => 0])
        @test shown(gruntz_cases(:(log(-a)*x), :x)) ==
              Set(["a < -1" => Inf, "a == -1" => 0, "a < 0 && a > -1" => -Inf, "a >= 0" => :undefined])
        @test shown(gruntz_cases(:(sqrt(-a*x)/x), :x)) == Set(["a <= 0" => 0, "a > 0" => :undefined])
        # a fractional power of a parameter needs a nonnegative base (positive, for a
        # negative exponent), and is then positive
        @test shown(gruntz_cases(:(sqrt(a)*x), :x)) == Set(["a < 0" => :undefined, "a == 0" => 0, "a > 0" => Inf])
        @test shown(gruntz_cases(:(a^(1//3)*x), :x)) == Set(["a < 0" => :undefined, "a == 0" => 0, "a > 0" => Inf])
        @test shown(gruntz_cases(:(x/sqrt(a)), :x)) == Set(["a <= 0" => :undefined, "a > 0" => Inf])
        @test shown(gruntz_cases(:(sqrt(a - 1)*x), :x)) == Set(["a < 1" => :undefined, "a == 1" => 0, "a > 1" => Inf])
        @test shown(gruntz_cases(:(sqrt(a)*x + x), :x)) == Set(["a < 0" => :undefined, "a >= 0" => Inf])
        @test shown(gruntz_cases(:(sqrt(a*x)/x), :x)) == Set(["a < 0" => :undefined, "a >= 0" => 0])
        @test shown(gruntz_cases(:(sqrt(a*x)*x), :x, 0; dir = :-)) == Set(["a <= 0" => 0, "a > 0" => :undefined])
        @test gruntz_limit(:(sqrt(a)*x + x), :x) == Inf
        @test gruntz_limit(:(log(-2a*x)/x), :x; signs = Dict(:a => :negative)) == 0
        @test gruntz_limit(:(sqrt(-a*x)/x), :x; signs = Dict(:a => :negative)) == 0
        @test_throws GruntzError gruntz_limit(:(log(-a*x)/x), :x; signs = Dict(:a => :positive))
        # a product of parameters: valid when both are negative
        @test shown(gruntz_cases(:(sqrt(a*b)*x), :x)) ==
              Set(["a < 0 && b < 0" => Inf, "a < 0 && b == 0" => 0, "a < 0 && b > 0" => :undefined, "a == 0" => 0,
                   "a > 0 && b < 0" => :undefined, "a > 0 && b == 0" => 0, "a > 0 && b > 0" => Inf])
        cs = gruntz_cases(:(log(a*b)*x), :x)
        @test cs(:a => -2, :b => -1//2) == 0 && cs(:a => -2, :b => -1) == Inf && cs(:a => -2, :b => -1//4) == -Inf
        @test cs(:a => 2, :b => 1//2) == 0 && cs(:a => -2, :b => 1) == :undefined
        # max(a, b): two cases of b merged with the point a == b == 1 of a case of a,
        # where the limits agree
        cs = gruntz_cases(:((a^x + b^x)^(1/x)), :x)
        @test length(cs) == 4
        @test cs(:a => 2, :b => 3) == 3 && cs(:a => 1//2, :b => 1//3) == 1//2 && cs(:a => 1, :b => 1) == 1
        @test cs(:a => -1, :b => 2) == :undefined
        # a polynomial in one parameter is split on its rational roots
        @test shown(gruntz_cases(:(sqrt(1 - a^2)*x), :x)) ==
              Set(["a < -1" => :undefined, "a == -1" => 0, "a > -1 && a < 1" => Inf, "a == 1" => 0, "a > 1" => :undefined])
        @test shown(gruntz_cases(:(x^(a^3 - a)), :x)) ==
              Set(["a < -1" => 0, "a == -1" => 1, "a > -1 && a < 0" => Inf, "a == 0" => 1,
                   "a > 0 && a < 1" => 0, "a == 1" => 1, "a > 1" => Inf])
        # cases merged across conditions on logs of parameters (a < b held as log(b) - log(a) > 0),
        # each stating where its logs are real
        cs = gruntz_cases(:((a^x - b^x)/(a^x + b^x)), :x)
        @test length(cs) == 5
        @test cs(:a => 1//2, :b => 3) == -1 && cs(:a => 2, :b => 2) == 0 && cs(:a => 3, :b => 1//3) == 1
        @test cs(:a => -1, :b => 2) == :undefined && cs(:a => 2, :b => -1) == :undefined
        @test all(c -> any(d -> string(d) in ("a > 0", "b > 0"), c.first) || c.second === :undefined, cs)
        @test shown(gruntz_cases(:(log(-a) - 1 + 0*x), :x)) == Set(["a < 0" => "-1 + log(-1a)", "a >= 0" => :undefined])
        # signs restrict the cases; a limit without parameters has one case
        @test shown(gruntz_cases(:(x^(a - 2)), :x; signs = Dict(:a => :negative))) == Set(["always" => 0])
        @test shown(gruntz_cases(:(sin(x)/x), :x, 0)) == Set(["always" => 1])
        @test shown(gruntz_cases(:(x^a), :x; signs = Dict(:a => :nonnegative))) == Set(["a == 0" => 1, "a > 0" => Inf])
        @test shown(gruntz_cases(:(x^a), :x; signs = Dict(:a => :nonzero))) == Set(["a < 0" => 0, "a > 0" => Inf])
        @test shown(gruntz_cases(:(x^a), :x; signs = Dict(:a => :nonpositive))) == Set(["a < 0" => 0, "a == 0" => 1])
        # looking up a case by the values of the parameters
        cs = gruntz_cases(:((a^x + b^x)^(1/x)), :x)
        @test cs(:a => 2, :b => 3) == 3 && cs(:a => 3, :b => 2) == 3 && cs(:a => 1//2, :b => 1//4) == 1//2
        @test cs(Dict(:a => -1, :b => 2)) == :undefined
        @test cs[:a => 2, :b => 3].second == :b
        @test cs[:a => 2, :b => 3] in cs
        @test cs[Dict(:a => 3, :b => 2)].second == :a
        @test_throws ArgumentError cs(:a => 2)                       # b is needed
        cs = gruntz_cases(:(x^(a - 2)), :x; signs = Dict(:a => :negative))
        @test cs(:a => -1) == 0
        @test_throws ArgumentError cs(:a => 1)                       # outside the signs
        cs = gruntz_cases(:(x^(a - 2)), :x)
        @test cs[end].second == Inf
        @test length(filter(p -> p.second == 0, cs)) == 1
        # bounded oscillation in a case
        @test shown(gruntz_cases(:(x^a * sin(1/x)), :x, 0)) == Set(["a <= 0" => :nolimit, "a > 0" => 0])
        @test shown(gruntz_cases(:(x^a * sin(x)), :x)) == Set(["a < 0" => 0, "a >= 0" => :nolimit])
        # a GruntzError for a case that could not be computed: x^a -> oo, 1 - cos(1/x) touches 0
        cs = gruntz_cases(:(x^a * (1 - cos(1/x))), :x, 0)
        @test cs(:a => -1) isa GruntzError && cs(:a => 0) == :nolimit && cs(:a => 1) == 0
    end

    @testset "bounded oscillation" begin
        nolimit(f, args...; kw...) = try
            gruntz_limit(f, args...; kw...); false
        catch err
            err isa GruntzError && err.kind === :nolimit
        end
        failed(f, args...; kw...) = try
            gruntz_limit(f, args...; kw...); false
        catch err
            err isa GruntzError && err.kind === :fail
        end
        # bounded × (-> 0), bounded + (-> ±oo), (-> ±oo) × (bounded, of one sign)
        @test gruntz_limit(:(sin(x)/x), :x) == 0
        @test gruntz_limit(:(sin(x)/x), :x, -Inf) == 0
        @test gruntz_limit(:((1 - cos(x))/x^2), :x) == 0
        @test gruntz_limit(:(sin(x) + x), :x) == Inf
        @test gruntz_limit(:(x*(2 + sin(x))), :x) == Inf
        @test gruntz_limit(:(-x*(2 + sin(x))), :x) == -Inf
        @test gruntz_limit(:(exp(-x)*sin(exp(x))), :x) == 0
        @test gruntz_limit(:(cos(x)/x + 3), :x) == 3
        @test gruntz_limit(:(sin(sin(x))/x), :x) == 0
        @test gruntz_limit(:(sin(x + exp(-x))/x), :x) == 0
        @test gruntz_limit(:(sin(a*x)/x), :x) == 0
        @test gruntz_limit(:(sqrt(1 - cos(x))/x), :x) == 0
        # a dominant term with a bounded one: x + 2cos(x) ~ x
        @test gruntz_limit(:(2*exp(-sin(x))/(x + 2*cos(x))), :x) == 0
        @test gruntz_limit(:(x/(x + 2cos(x))), :x) == 1
        @test gruntz_limit(:((x + sin(x))/(x - cos(x))), :x) == 1
        @test gruntz_limit(:(x^2 + x*sin(x)), :x) == Inf
        @test gruntz_limit(:(log(2 + sin(x))/x), :x) == 0
        @test gruntz_limit(:(log(x + sin(x))/log(x)), :x) == 1
        # at finite points
        @test gruntz_limit(:((h/2 + h^2*sin(π/h))/h), :h, 0; dir = :both) == 1//2
        @test gruntz_limit(:(x^2*sin(1/x)/x), :x, 0; dir = :both) == 0
        # no limit
        @test nolimit(:(sin(x)), :x)
        @test nolimit(:(x*sin(x)), :x)
        @test nolimit(:(exp(sin(x))), :x)
        @test nolimit(:(sin(1/x)), :x, 0)
        @test nolimit(:(sin(1/x)/x), :x, 0)
        # Gruntz's counterexample to l'Hôpital's rule: the ratio is exp(-sin(x))
        @test nolimit(:((sin(2x)/2 + x)/(exp(sin(x))*(cos(x)*sin(x) + x))), :x)
        # undecided: an error, never a wrong answer
        @test failed(:(tan(x)), :x)
        @test failed(:(1/sin(x)), :x)
        @test failed(:(sin(x)^2 + cos(x)^2), :x)                # sin and cos taken as independent
        @test failed(:(x*(1 - cos(x)) + sqrt(x)), :x)           # -> oo: 1 - cos(x) only touches 0
        @test failed(:(x + x*sin(x)), :x)
        @test failed(:(exp(x*sin(x))), :x)
    end

    @testset "Clausen's function clausen2" begin
        # Cl₂ is continuous: its value at a finite point (SymPy #19864: ∫ log(cos x) on
        # [0, π/2] from an antiderivative with clausen2(2x - π))
        @test gruntz_limit(:(clausen2(x)), :x, 1) == :(clausen2(1))
        @test gruntz_limit(:(clausen2(2x - π)), :x, :(π/2)) == 0
        @test string(gruntz_limit(:(x*log(2) + clausen2(2x - π)/2), :x, :(π/2))) == "1//2 * π * log(2)"
        @test gruntz_limit(:(clausen2(x)), :x, :(2π)) == 0
        @test string(gruntz_limit(:(clausen2(π/3 + 1/x)), :x)) == "clausen2(1//3 * π)"
        @test string(gruntz_limit(:(clausen2(a*x)), :x, 1)) == "clausen2(a)"
        # near 2πk, θ (1 - log|θ|)
        @test gruntz_limit(:(clausen2(x)/x), :x, 0) == Inf
        @test gruntz_limit(:(clausen2(x)/x), :x, 0; dir = :-) == Inf
        @test gruntz_limit(:((clausen2(x) - x)/(x*log(x))), :x, 0) == -1
        @test gruntz_limit(:(clausen2(2π + x)/x), :x, 0) == Inf
        # Taylor's series: Cl₂' = -log(2 sin(θ/2)), Cl₂'' = -cot(θ/2)/2
        @test string(gruntz_limit(:((clausen2(x) - clausen2(1))/(x - 1)), :x, 1)) ==
              string(gruntz_limit(:(-log(2sin(x/2))), :x, 1))
        v = gruntz_limit(:((clausen2(x) - clausen2(1) + log(2sin(1//2))*(x - 1))/(x - 1)^2), :x, 1)
        @test eval(v) ≈ -cot(0.5)/4
        # bounded and oscillating at ±∞
        @test_throws GruntzError gruntz_limit(:(clausen2(x)), :x)
        @test gruntz_limit(:(clausen2(x)/x), :x) == 0
        @test gruntz_limit(:(clausen2(x) - x), :x, -Inf) == Inf
        @test GruntzLimit.clausen2(π/3) ≈ 1.0149416064096536
        @test GruntzLimit.clausen2(7.0) ≈ GruntzLimit.clausen2(7.0 - 2π)
    end

    @testset "binomial" begin
        # SymPy #16722: binomial(n + z, n) n^(-z) -> 1/gamma(z + 1), as a gamma ratio
        @test string(gruntz_limit(:(binomial(n + z, n)*n^(-z)), :n)) == "gamma(1 + z) ^ -1"
        # an integer b (or a - b): a polynomial
        @test gruntz_limit(:(binomial(n + 2, n)/n^2), :n) == 1//2
        @test gruntz_limit(:(binomial(n, 3)/n^3), :n) == 1//6
        @test gruntz_limit(:(binomial(n, -1)), :n) == 0
        @test string(gruntz_limit(:(binomial(2n, n)*sqrt(n)/4^n), :n)) == "π ^ -1//2"
        @test string(gruntz_limit(:(binomial(x, 1//2)), :x, 0)) == "2 * π ^ -1"
    end

    @testset "large integer exponents" begin
        # SymPy #16222: exp(n) at a large integer stays exp(1)^n, not an exponent error
        @test string(gruntz_limit(:(exp(x)), :x, 10^6)) == "exp(1) ^ 1000000"
        @test string(gruntz_limit(:(x^2 + exp(x)), :x, 10^7)) == "100000000000000 + exp(1) ^ 10000000"
        @test string(gruntz_limit(:(exp(x)/x), :x, 10^6)) == "1//1000000 * exp(1) ^ 1000000"
        @test gruntz_limit(:(exp(x) - exp(1000000)), :x, 10^6) == 0
        # a tiny exp(-n) is not a numeric zero
        @test string(gruntz_limit(:(exp(-x)), :x, 1000)) == "exp(1) ^ -1000"
        @test string(gruntz_limit(:(exp(-x)), :x, 10^6)) == "exp(1) ^ -1000000"
        @test string(gruntz_limit(:((exp(-x) - exp(-1000))/(x - 1000)), :x, 1000)) == "-1 * exp(1) ^ -1000"
        @test gruntz_limit(:(2^x), :x, 10^6) == big(2)^(10^6)
    end

    @testset "erf of a complex argument" begin
        # SymPy #15486: ∫ exp(-2x²) cos(3x) over ℝ = sqrt(π/2) exp(-9/8), from the
        # antiderivative's erf(sqrt(2) x ± 3i/(2 sqrt(2))) at ±∞
        F = :(sqrt(2)*sqrt(pi)*exp(-9/8)*(erf(sqrt(2)*x - 3*sqrt(2)*im/4) + erf(sqrt(2)*x + 3*sqrt(2)*im/4))/8)
        @test string(gruntz_limit(F, :x)) == "1//4 * sqrt(2) * sqrt(π) * exp(1) ^ -9//8"
        @test string(gruntz_limit(F, :x, -Inf)) == "-1//4 * sqrt(2) * sqrt(π) * exp(1) ^ -9//8"
        @test gruntz_limit(:(erf(x + im)), :x) == 1
        @test gruntz_limit(:(erf(x + im)), :x, -Inf) == -1
        @test gruntz_limit(:(erf(x + im*x/2)), :x) == 1
        @test gruntz_limit(:(x*(erf(x + im) - 1)), :x) == 0
        @test gruntz_limit(:(erfc(x - 3im)), :x) == 0
        @test_throws GruntzError gruntz_limit(:(erf(x + 2im*x)), :x)     # |arg z| > π/4
        @test_throws GruntzError gruntz_limit(:(erf(x + im)), :x, 0)
    end

    @testset "a constant that is numerically zero" begin
        # SymPy #14411: 4πx - x/3 is π/2 at x = 3π/(24π - 2), not reduced by the simplifier
        p = :(3π/(-2 + 24π))
        @test gruntz_limit(:(3*sec(4π*x - x/3)), :x, p) == -Inf
        @test gruntz_limit(:(3*sec(4π*x - x/3)), :x, p; dir = :-) == Inf
        @test_throws GruntzError gruntz_limit(:(3*sec(4π*x - x/3)), :x, p; dir = :both)
    end

    @testset "exponentials with irrational exponent ratios" begin
        # SymPy #14811: exp((4/3)^x (2/3 - 3/4 log 2)) -> oo
        @test gruntz_limit(:((1 + (2//3)^(x + 1))^(2^x) / 2^((4//3)^(x - 1))), :x) == Inf
        @test gruntz_limit(:((1 + (2//3)^(x + 1))^(2^x) / 2^((4//3)^(x - 1)) * exp(-(4//3)^x)), :x) == 0
        @test gruntz_limit(:((1 + (2//3)^(x + 1))^(2^x) / 2^((4//3)^(x - 1)) * exp(-(4//3)^x/10)), :x) == Inf
        # equal powers of w written differently cancel (this gave Inf)
        @test gruntz_limit(:(2^x*log(1 + (2//3)^(x + 1)) - (2//3)*(4//3)^x), :x) == 0
        @test gruntz_limit(:(2^x*(2//3)^x - (4//3)^x), :x) == 0
        @test gruntz_limit(:(2^x*(2//3)^x*x - (4//3)^x*x + 1), :x) == 1
        @test gruntz_limit(:((4//3)^x*(1 - log(2))), :x) == Inf
        @test gruntz_limit(:(3^x*(4//3)^x - 4^x - 2^x), :x) == -Inf
        # a fractional power of a vanishing oscillating product: complex, its modulus -> 0
        # (SymPy #4131)
        @test gruntz_limit(:(log(2 + sqrt(atan(x)*sin(1/x)))), :x, 0; dir = :+) == :(log(2))
        @test gruntz_limit(:(sqrt(x*sin(1/x))), :x, 0; dir = :+) == 0
        @test gruntz_limit(:((x*sin(1/x))^(2//3)), :x, 0; dir = :+) == 0
        @test gruntz_limit(:(exp(sqrt(x*sin(1/x)))), :x, 0; dir = :+) == 1
        @test gruntz_limit(:(sqrt(sin(x))/x), :x) == 0
        # no sign or limit is read off a complex bounded factor
        @test_throws GruntzError gruntz_limit(:(sqrt(sin(1/x))), :x, 0; dir = :+)
        @test_throws GruntzError gruntz_limit(:(sqrt(sin(1/x))/x), :x, 0; dir = :+)
        @test_throws GruntzError gruntz_limit(:(x + x*sqrt(sin(x))/2), :x)
        @test_throws GruntzError gruntz_limit(:(log(2 + sqrt(sin(x)))), :x)
        @test_throws GruntzError gruntz_limit(:(sin(x*sqrt(sin(x)))), :x)
    end

    @testset "dominated oscillating terms under powers and logs" begin
        # SymPy #14503 and #14298
        @test gruntz_limit(:(x - sqrt(x^2 + sin(x))), :x) == 0
        @test gruntz_limit(:(x - sqrt(x^2 + cos(x))), :x) == 0
        @test gruntz_limit(:((n^2 + n)*log(1 + 1/(n^2 + cos(n)))), :n) == 1
        @test gruntz_limit(:(x^2*log(1 + 1/(x^2 + sin(x)))), :x) == 1
        @test gruntz_limit(:(log(x + sin(x)) - log(x)), :x) == 0
        @test gruntz_limit(:(sqrt(x + sin(x)) - sqrt(x)), :x) == 0
        # -sin(x)/2 and sin(x) in the limit: no limit
        @test_throws GruntzError gruntz_limit(:(x*(x - sqrt(x^2 + sin(x)))), :x)
        @test_throws GruntzError gruntz_limit(:(x*(log(x + sin(x)) - log(x))), :x)
    end

    @testset "the upper incomplete gamma function" begin
        # SymPy #13571
        @test gruntz_limit(:(gamma(n, 1)/gamma(n)), :n) == 1
        @test gruntz_limit(:((gamma(n) - gamma(n, 1))*n*exp(1)), :n) == 1
        @test gruntz_limit(:((gamma(n) - gamma(n, 2))*n*exp(2)/2^n), :n) == 1
        @test gruntz_limit(:(gamma(1//2, x)*exp(x)*sqrt(x)), :x) == 1
        @test gruntz_limit(:((gamma(3, x)*exp(x) - x^2)/x), :x) == 2
        @test gruntz_limit(:(gamma(s, x)*exp(x)*x^(1 - s)), :x) == 1
        @test string(gruntz_limit(:(gamma(1, x)), :x, 2)) == "exp(1) ^ -2"
        @test_throws GruntzError gruntz_limit(:(gamma(2, x)), :x, 1)
    end

    @testset "products of powers u^u with like exponents" begin
        # SymPy #13332: a ratio of Stirling approximations; L/L, L = log(5/6), is 1
        st(m) = :(sqrt(2π*$m)*($m/exp(1))^$m)
        @test gruntz_limit(:($(st(:(6k)))*$(st(:(5k+2)))/($(st(:(5k)))*$(st(:(6k+2))))), :k) == 25//36
        @test gruntz_limit(:((5k+2)^(5k+2)/(5k)^(5k)*(6k)^(6k)/(6k+2)^(6k+2)), :k) == 25//36
        @test gruntz_limit(:((3k+1)^(3k+1)/(3k)^(3k)*(2k)^(2k)/(2k+1)^(2k+1)), :k) == 3//2
        @test gruntz_limit(:(k*((5k+2)^(5k+2)/(5k)^(5k)*(6k)^(6k)/(6k+2)^(6k+2) - 25//36)), :k) == 5//108
        # roots of constants combine: sqrt(10) sqrt(3) sqrt(5) sqrt(6) = 30 (as SymJ splits them)
        @test gruntz_limit(:(sqrt(10)*sqrt(3)*sqrt(5)*sqrt(6)*k/(216k)), :k) == 5//36
        @test string(gruntz_limit(:(sqrt(2)*sqrt(3)*k/k), :k)) == "sqrt(6)"
    end

    @testset "the dilogarithm li2" begin
        # SymPy #17109: ∫ log(x)/(1 - x²) on (0, ∞) = -π²/4, on (0, 1) = -π²/8, from this
        # antiderivative
        F = :(li2(1 - x)/2 + li2(1/(x + 1))/2 + log(x + 1)^2/4)
        @test string(gruntz_limit(F, :x)) == "-1//12 * π ^ 2"
        @test string(gruntz_limit(F, :x, 1)) == "1//24 * π ^ 2"
        @test string(gruntz_limit(F, :x, 0)) == "1//6 * π ^ 2"
        # at 1 (reflection), at -∞ (inversion), and Taylor's series below 1
        @test string(gruntz_limit(:(li2(x)), :x, 1; dir = :-)) == "1//6 * π ^ 2"
        @test_throws GruntzError gruntz_limit(:(li2(x)), :x, 1; dir = :+)
        @test_throws GruntzError gruntz_limit(:(li2(x)), :x, Inf)
        @test gruntz_limit(:(li2(x)), :x, -Inf) == -Inf
        @test gruntz_limit(:(li2(x)/log(-x)^2), :x, -Inf) == -1//2
        @test string(gruntz_limit(:(li2(-1 + 1/x)), :x)) == "-1//12 * π ^ 2"
        @test string(gruntz_limit(:(li2(1//2 + 1/x)), :x)) == "1//12 * π ^ 2 + -1//2 * log(2) ^ 2"
        @test gruntz_limit(:((li2(x) - x)/x^2), :x, 0) == 1//4
        @test string(gruntz_limit(:((li2(x) - li2(1//3))/(x - 1//3)), :x, 1//3)) == "-3 * log(2) + 3 * log(3)"
        @test gruntz_limit(:((li2(1 - x) - pi^2/6)/(x*log(x))), :x, 0) == 1
        @test string(gruntz_limit(:(polylog(2, x)), :x, -1)) == "-1//12 * π ^ 2"
        @test gruntz_limit(:(polylog(1, x)/x), :x, 0) == 1
        @test gruntz_limit(:(li1(x)/x), :x, 0) == 1
        @test gruntz_limit(:(li0(x)*(1 - x)), :x, 1) == 1
        @test string(gruntz_limit(:(li(2, x)), :x, 1; dir = :-)) == "1//6 * π ^ 2"
        @test [join(string.(c.first), ", ") => string(c.second) for c in gruntz_cases(:(li2(a*x)), :x, 1)] ==
              ["a < 1" => "li2(a)", "a >= 1" => "undefined"]
        @test GruntzLimit.li2(-3.0) ≈ -1.9393754207667089
        @test GruntzLimit.li2(0.9) ≈ 1.2997147230049588
        @test GruntzLimit.li2(-0.7) ≈ -0.6051584023377052
    end

    @testset "polylogarithms of any order (PolyLog)" begin
        # at a finite point: Li_n(c e^μ) = Σ Li_(n-k)(c) μ^k/k!
        @test string(gruntz_limit(:(li3(x)), :x, 1//2)) == "li3(1//2)"
        @test string(gruntz_limit(:((li3(x) - li3(1//2))/(x - 1//2)), :x, 1//2)) == "1//6 * π ^ 2 + -1 * log(2) ^ 2"
        @test gruntz_limit(:((li5(x) - x)/x^2), :x, 0) == 1//32
        @test gruntz_limit(:(li3(sin(x))/x), :x, 0) == 1
        @test gruntz_limit(:(polylog(3, x)/x), :x, 0) == 1
        @test string(gruntz_limit(:(li3(x)), :x, -1)) == "-3//4 * zeta(3)"
        # at 1: ζ(n), with the singular term μ^(n-1) log(-μ)/(n-1)!
        @test gruntz_limit(:(li(3, x)), :x, 1; dir = :-) == :(zeta(3))
        @test string(gruntz_limit(:((li3(x) - zeta(3))/(1 - x)), :x, 1; dir = :-)) == "-1//6 * π ^ 2"
        @test gruntz_limit(:((li3(x) - zeta(3) - (x - 1)*pi^2/6)/((1 - x)^2*log(1 - x))), :x, 1; dir = :-) == -1//2
        @test gruntz_limit(:(li3(1 - exp(-x))), :x) == :(zeta(3))
        @test string(gruntz_limit(:(li6(1 - 1/x)), :x)) == "1//945 * π ^ 6"
        # at -oo, by the inversion formula
        @test gruntz_limit(:(li3(x)/log(-x)^3), :x, -Inf) == -1//6
        @test string(gruntz_limit(:(li4(-x) + log(x)^4/24 + pi^2*log(x)^2/12), :x)) == "-7//360 * π ^ 4"
        @test gruntz_limit(:(li(7, -x)/log(x)^7), :x) == -1//5040
        @test gruntz_limit(:(li3(exp(-x))*exp(x)), :x) == 1
        # not real above 1
        @test_throws GruntzError gruntz_limit(:(li3(x)), :x, 1; dir = :+)
        @test_throws GruntzError gruntz_limit(:(li3(x)), :x)
        @test [join(string.(c.first), ", ") => string(c.second) for c in gruntz_cases(:(li3(a*x)), :x, 1)] ==
              ["a < 1" => "li3(a)", "a >= 1" => "undefined"]
        # negative orders: rational functions
        @test gruntz_limit(:(li(-2, x)), :x, 1//2) == 6
        @test gruntz_limit(:(li(-1, x)*(1 - x)^2), :x, 1; dir = :-) == 1
        @test gruntz_limit(:(li(-3, 1 - 1/x)/x^4), :x) == 6
        # the real part, reli, defined above 1 too
        @test gruntz_limit(:(reli3(x)/log(x)^3), :x) == -1//6
        @test string(gruntz_limit(:(reli2(x)), :x, 1; dir = :+)) == "1//6 * π ^ 2"
        @test gruntz_limit(:(reli3(x)), :x, 1) == :(zeta(3))
        @test string(gruntz_limit(:((reli3(x) - zeta(3))/(x - 1)), :x, 1)) == "1//6 * π ^ 2"
        @test gruntz_limit(:(reli1(x)), :x, 2) == 0
        r = gruntz_limit(:(reli(4, x)), :x, 2)
        @test eval(:(let li4 = PolyLog.li4; $r end)) ≈ PolyLog.reli4(2.0)
    end

    @testset "digamma and polygamma" begin
        g = Base.MathConstants.eulergamma
        val(r) = eval(:(let γ = $g; $r end))
        # at the pole 0, from ψ(y) = ψ(y + 1) - 1/y
        @test val(gruntz_limit(:(digamma(y) + 1/y), :y, 0; dir = :both)) ≈ -g
        @test string(gruntz_limit(:(polygamma(1, y) - 1/y^2), :y, 0; dir = :both)) == "1//6 * π ^ 2"
        @test string(gruntz_limit(:(trigamma(y) - 1/y^2), :y, 0)) == "1//6 * π ^ 2"
        @test gruntz_limit(:(digamma(y)*(y + 2)), :y, -2; dir = :both) == -1
        @test gruntz_limit(:(polygamma(1, y)*(y + 1)^2), :y, -1; dir = :both) == 1
        # Taylor's series at a finite point; exact at an integer
        @test val(gruntz_limit(:(digamma(y + 1)), :y, 0)) ≈ -g
        @test string(gruntz_limit(:((digamma(2 + y) - digamma(2))/y), :y, 0; dir = :both)) == "-1 + 1//6 * π ^ 2"
        # at +oo, ψ(y) = log(y) - 1/(2y) + ..., ψ^(k)(y) ~ (-1)^(k+1) (k-1)!/y^k
        @test gruntz_limit(:((digamma(y) - log(y))*y), :y) == -1//2
        @test gruntz_limit(:(polygamma(1, y)*y), :y) == 1
        @test gruntz_limit(:(polygamma(2, y)*y^2), :y) == -1
        @test gruntz_limit(:(digamma(exp(y)) - y), :y) == 0
        @test_throws GruntzError gruntz_limit(:(digamma(1/y)*y), :y, 0; dir = :-)
        # exact at the integers for every order, with zeta: ψ''(3) = 9/4 - 2ζ(3)
        @test string(gruntz_limit(:(polygamma(2, 3 + exp(-x))), :x)) == "9//4 + -2 * zeta(3)"
        @test string(gruntz_limit(:(polygamma(4, 2 + 1/x)), :x)) == "24 + -24 * zeta(5)"
        # an order that tends to an integer, at a regular point: polygamma(m, u) + O(ν - m)
        # (SymPy #5415)
        @test string(gruntz_limit(:(polygamma(2 + 1/x, 3 + exp(-x))), :x)) == "9//4 + -2 * zeta(3)"
        @test val(gruntz_limit(:(polygamma(1/x, 2 + 1/x)), :x)) ≈ 1 - g
        @test val(gruntz_limit(:(polygamma(x, 1 + x)), :x, 0)) ≈ -g
        @test_throws "leading term" gruntz_limit(:(x*(polygamma(2 + 1/x, 3) - polygamma(2, 3))), :x)
        @test_throws "tends to infinity" gruntz_limit(:(polygamma(2 + 1/x, x)), :x)
        @test_throws "nonnegative integer" gruntz_limit(:(polygamma(1//2 + 1/x, 3)), :x)
        @test_throws "pole at 0" gruntz_limit(:(polygamma(2 + 1/x, 1/x)), :x)
    end

    @testset "sin and cos of inverse trigonometric constants" begin
        # cos(acos(c)) = c, so the expansion of cos(acos(c) + h) has no constant term
        @test eval(gruntz_limit(:(h/(cos(acos(1//3) + h) - 1//3)), :h, 0; dir = :both)) ≈ -3/(2sqrt(2))
        @test eval(gruntz_limit(:((x - acos(1//3))/(cos(x) - 1//3)), :x, :(acos(1//3)); dir = :both)) ≈ -3/(2sqrt(2))
        @test eval(gruntz_limit(:(h/(sin(asin(1//3) + h) - 1//3)), :h, 0)) ≈ 3/(2sqrt(2))
        @test gruntz_limit(:(h/(tan(atan(1//3) + h) - 1//3)), :h, 0) == 9//10
        r = gruntz_limit(:((x - acos(-C))/(C + cos(x))), :x, :(acos(-C)); dir = :both)
        @test eval(:(let C = 1//2; $r end)) ≈ -1/sqrt(3/4)
    end

    @testset "gamma and factorial" begin
        # x^x/x!, c^x/x!, and ratio tests a(n+1)/a(n)
        @test gruntz_limit(:(x^x/factorial(x)), :x) == Inf
        @test gruntz_limit(:(x^x/gamma(x + 1)), :x) == Inf
        @test gruntz_limit(:((1 + a)^x/factorial(x)), :x; signs = Dict(:a => :positive)) == 0
        @test gruntz_limit(:(factorial(x + 1)/factorial(x)/(x + 1)), :x) == 1
        @test eval(gruntz_limit(:((factorial(x + 1)/(x + 1)^(x + 1))/(factorial(x)/x^x)), :x)) ≈ exp(-1)
        @test gruntz_limit(:((a^(2x + 3)/factorial(2x + 3))/(a^(2x + 1)/factorial(2x + 1))), :x) == 0
        # Stirling's formula, and its next term
        @test gruntz_limit(:(factorial(x)/(sqrt(2*π*x)*(x/ℯ)^x)), :x) == 1
        @test gruntz_limit(:(x*(factorial(x)/(sqrt(2*π*x)*(x/ℯ)^x) - 1)), :x) == 1//12
        @test eval(gruntz_limit(:(gamma(x)*exp(x)/x^(x - 1//2)), :x)) ≈ sqrt(2π)
        @test eval(gruntz_limit(:(loggamma(x) - (x - 1//2)*log(x) + x), :x)) ≈ log(2π)/2
        @test gruntz_limit(:(log(gamma(x))/(x*log(x))), :x) == 1
        @test gruntz_limit(:(gamma(x + 1//2)/(gamma(x)*sqrt(x))), :x) == 1
        @test gruntz_limit(:(gamma(x)/gamma(x + 1//3)*x^(1//3)), :x) == 1
        @test gruntz_limit(:(gamma(log(x))/x), :x) == Inf
        @test gruntz_limit(:(exp(x)/gamma(x)), :x) == 0
        @test gruntz_limit(:(factorial(x)/exp(x^2)), :x) == 0
        @test gruntz_limit(:(sin(x)/factorial(x)), :x) == 0
        @test gruntz_limit(:(x*gamma(1/x)), :x, 0; dir = :+) == Inf
        # constant arguments
        @test gruntz_limit(:(factorial(5) + 1/x), :x) == 120
        @test_throws GruntzError gruntz_limit(:(gamma(0) + x), :x, 1)
        # at a finite limit by Taylor's series, at a pole by its Laurent series (SymPy #23635)
        @test gruntz_limit(:(gamma(x)), :x, 2) == 1
        @test gruntz_limit(:(y*gamma(y)), :y, 0; dir = :both) == 1
        @test gruntz_limit(:(1/gamma(x)), :x, 0; dir = :both) == 0
        @test gruntz_limit(:(gamma(x)), :x, 0; dir = :-) == -Inf
        @test string(gruntz_limit(:(gamma(x) - 1/x), :x, 0; dir = :both)) == "-1 * γ"
        @test gruntz_limit(:((x + 2)*gamma(x)), :x, -2; dir = :both) == 1//2
        @test string(gruntz_limit(:((gamma(x) - 1)/(x - 2)), :x, 2; dir = :both)) == "1 + -1 * γ"
        @test eval(gruntz_limit(:((gamma(1 + x) + gamma(1 - x) - 2)/x^2), :x, 0)) ≈
              Base.MathConstants.eulergamma^2 + π^2/6
        @test string(gruntz_limit(:((gamma(x) - gamma(1//2))/(x - 1//2)), :x, 1//2; dir = :both)) ==
              "sqrt(π) * polygamma(0, 1//2)"
        @test string(gruntz_limit(:(gamma(1//2) + 1/x), :x)) == "sqrt(π)"
        # not supported: an argument that tends to -oo
        @test_throws GruntzError gruntz_limit(:(gamma(-x)), :x)
    end

    @testset "sinint, cosint and erfi" begin
        nolimit(f, args...) = try
            gruntz_limit(f, args...); false
        catch err
            err isa GruntzError && err.kind === :nolimit
        end
        @test eval(gruntz_limit(:(sinint(x)), :x)) ≈ π/2
        @test eval(gruntz_limit(:(sinint(x)), :x, -Inf)) ≈ -π/2
        @test eval(gruntz_limit(:(sinint(-x)), :x)) ≈ -π/2
        @test eval(gruntz_limit(:(sinint(2x + 1)), :x)) ≈ π/2
        @test eval(gruntz_limit(:(sinint(1/x)), :x, 0; dir = :+)) ≈ π/2
        @test eval(gruntz_limit(:(sinint(log(x))), :x)) ≈ π/2
        @test eval(gruntz_limit(:(sinint(exp(x))), :x)) ≈ π/2
        @test gruntz_limit(:(sinint(x) - sinint(x + 1)), :x) == 0
        @test gruntz_limit(:(sinint(x)/x), :x) == 0
        @test gruntz_limit(:(cosint(x)), :x) == 0
        @test gruntz_limit(:(cosint(x)*log(x)), :x) == 0
        # the remainders oscillate: π/2 - sinint(x) ~ cos(x)/x, cosint(x) ~ sin(x)/x
        @test nolimit(:(x*(π/2 - sinint(x))), :x)
        @test nolimit(:(x*cosint(x)), :x)
        @test nolimit(:(x^2*(π/2 - sinint(x) - cos(x)/x)), :x)     # ~ sin(x)
        # erfi(x) ~ exp(x^2)/(x sqrt(π))
        @test gruntz_limit(:(erfi(x)), :x) == Inf
        @test gruntz_limit(:(erfi(x)), :x, -Inf) == -Inf
        @test eval(gruntz_limit(:(erfi(x)*x*exp(-x^2)), :x)) ≈ 1/sqrt(π)
        @test gruntz_limit(:(erfi(x)/exp(x^2)), :x) == 0
        # constants; cosint has a singularity at 0, and of a negative number it is
        # Ci(|u|) + iπ, its principal value (SymPy #22787)
        @test gruntz_limit(:(sinint(2) + 1/x), :x) == :(sinint(2))
        @test_throws GruntzError gruntz_limit(:(cosint(0) + x), :x, 1)
        @test_throws "direction of the complex plane" gruntz_limit(:(cosint(x)), :x, 0; dir = :-)  # -oo + iπ
        @test string(gruntz_limit(:(cosint(x)), :x, -Inf)) == "(im) * π"
        @test string(gruntz_limit(:(cosint(x)), :x, -1)) == "(im) * π + cosint(1)"
        @test gruntz_limit(:(cosint(3x) - cosint(x)), :x, 0; dir = :both) == :(log(3))
        @test gruntz_limit(:(cosint(3x) - cosint(x)), :x, 0; dir = :-) == :(log(3))
        @test eval(gruntz_limit(:(cosint(-x) - log(x)), :x, 0)) ≈ Base.MathConstants.eulergamma + im*π
        # at finite points, by Taylor's series
        @test gruntz_limit(:(sinint(x)), :x, 0) == 0
        @test gruntz_limit(:(sinint(x)/x), :x, 0; dir = :both) == 1
        @test gruntz_limit(:((sinint(x) - x)/x^3), :x, 0; dir = :both) == -1//18
        @test gruntz_limit(:(sinint(sin(x))/x), :x, 0; dir = :both) == 1
        @test gruntz_limit(:(sinint(a*x)/x), :x, 0; dir = :both) == :a
        @test gruntz_limit(:(sinint(x)), :x, 1) == :(sinint(1))
        @test eval(gruntz_limit(:((sinint(x) - sinint(1))/(x - 1)), :x, 1; dir = :both)) ≈ sin(1)
        @test eval(gruntz_limit(:((sinint(x) - sinint(1) - sin(1)*(x - 1))/(x - 1)^2), :x, 1; dir = :both)) ≈
              (cos(1) - sin(1))/2
        @test eval(gruntz_limit(:(cosint(x) - log(x)), :x, 0)) ≈ Base.MathConstants.eulergamma
        @test gruntz_limit(:((cosint(x) - log(x) - $(Base.MathConstants.eulergamma))/x^2), :x, 0) == -1//4
        @test gruntz_limit(:(cosint(x)), :x, 0) == -Inf
        @test gruntz_limit(:(x*cosint(x)), :x, 0) == 0
        @test eval(gruntz_limit(:((cosint(x) - cosint(2))/(x - 2)), :x, 2; dir = :both)) ≈ cos(2)/2
        @test eval(gruntz_limit(:(erfi(x)/x), :x, 0; dir = :both)) ≈ 2/sqrt(π)
        @test eval(gruntz_limit(:((erfi(x) - 2x/sqrt(π))/x^3), :x, 0; dir = :both)) ≈ 2/(3sqrt(π))
        @test eval(gruntz_limit(:((erfi(x) - erfi(1))/(x - 1)), :x, 1; dir = :both)) ≈ 2ℯ/sqrt(π)
    end

    @testset "min and max" begin
        @test gruntz_limit(:(min(x, x^2, x^3)), :x, 0; dir = :+) == 0
        @test gruntz_limit(:(min(x, x^2)), :x, 0) == 0
        @test gruntz_limit(:(max(x, sin(x))), :x, 0; dir = :both) == 0
        @test gruntz_limit(:(min(exp(x), exp(2x))), :x) == Inf
        @test gruntz_limit(:(min(x, x^2, x^3)), :x) == Inf
        @test gruntz_limit(:(min(x, 1/x)), :x) == 0
        @test gruntz_limit(:(max(x, x^2)/x), :x, 0; dir = :+) == 1
        @test gruntz_limit(:(min(x, x^2)/x^2), :x, 0; dir = :+) == 1
        @test gruntz_limit(:(min(x, x^2)/x), :x, 0; dir = :-) == 1
        @test gruntz_limit(:(max(x^2, x^3)/x^3), :x) == 1
        @test gruntz_limit(:(max(-x, 1 - x)), :x) == -Inf
        @test_throws GruntzError gruntz_limit(:(min(x, x^2)/x), :x, 0; dir = :both)
    end

    @testset "lambertw" begin
        @test gruntz_limit(:(exp(lambertw(x))), :x) == Inf
        @test gruntz_limit(:(lambertw(x)/log(x)), :x) == 1
        @test gruntz_limit(:(lambertw(x) - log(x) + log(log(x))), :x) == 0
        @test gruntz_limit(:((lambertw(x) - log(x) + log(log(x)))*log(x)/log(log(x))), :x) == 1
        @test gruntz_limit(:(exp(lambertw(x))*lambertw(x)/x), :x) == 1
        @test gruntz_limit(:(lambertw(exp(x))/x), :x) == 1
        @test gruntz_limit(:(lambertw(x*exp(x))/x), :x) == 1
        @test gruntz_limit(:(lambertw(x^2)/lambertw(x)), :x) == 2
        @test gruntz_limit(:(lambertw(x)/x), :x, 0; dir = :both) == 1
        @test gruntz_limit(:((lambertw(x) - x)/x^2), :x, 0; dir = :both) == -1
        @test gruntz_limit(:(lambertw(1/x)), :x, 0; dir = :+) == Inf
        @test gruntz_limit(:(lambertw(x)), :x, 1) == :(lambertw(1))
        @test gruntz_limit(:(lambertw(x, 0)), :x, 1) == :(lambertw(1))
        @test gruntz_limit(:(lambertw(2) + 1/x), :x) == :(lambertw(2))
        @test gruntz_limit(:(lambertw(x)), :x, :(exp(1))) == 1
        # the derivative W/(x (1 + W)) at 1
        r = gruntz_limit(:((lambertw(x) - lambertw(1))/(x - 1)), :x, 1; dir = :both)
        W1 = 0.5671432904097838                                 # W(1), the omega constant
        @test eval(:(let lambertw = _ -> $W1; $r end)) ≈ W1/(1 + W1)
        @test_throws GruntzError gruntz_limit(:(lambertw(x)), :x, -Inf)
        @test_throws GruntzError gruntz_limit(:(lambertw(x)), :x, -1)
        # at the branch point -1/e: W(-1/e + p²/(2e)) = -1 + p - p²/3 + ...
        @test gruntz_limit(:(lambertw(x)), :x, :(-exp(-1)); dir = :+) == -1
        @test string(gruntz_limit(:((lambertw(x - exp(-1)) + 1)/sqrt(x)), :x, 0; dir = :+)) == "sqrt(2) * sqrt(exp(1))"
        @test string(gruntz_limit(:(lambertwbp(x)/sqrt(x)), :x, 0; dir = :+)) == "sqrt(2) * sqrt(exp(1))"
        @test string(gruntz_limit(:((lambertwbp(x) - sqrt(2*exp(1)*x))/x), :x, 0; dir = :+)) == "-2//3 * exp(1)"
        @test_throws GruntzError gruntz_limit(:(lambertw(x - exp(-1))), :x, 0; dir = :-)
        @test GruntzLimit.wbp_coef.(2:5) == [-1//3, 11//72, -43//540, 769//17280]
    end

    @testset "hypergeometric functions (HypergeometricFunctions)" begin
        # reductions: terminating series, equal parameters, 0F0 and 1F0
        @test gruntz_limit(:(_₁F₁(-2, 1, x)/x^2), :x) == 1//2
        @test gruntz_limit(:(_₁F₁(a, a, x)*exp(-x)), :x) == 1
        @test gruntz_limit(:(_₂F₁(1, 2, 2, x)*(1 - x)), :x, 1; dir = :-) == 1
        @test gruntz_limit(:(pFq((), (), x)*exp(-x)), :x) == 1
        @test_throws GruntzError gruntz_limit(:(_₁F₁(1, -2, x)), :x, 0)
        # at a finite point, by Taylor's series
        @test gruntz_limit(:((_₂F₁(1, 1, 2, x) - 1)/x), :x, 0) == 1//2
        @test gruntz_limit(:((_₃F₂(1, 1, 1, 2, 2, x) - 1)/x), :x, 0) == 1//4
        @test gruntz_limit(:(pFq((1, 1), (2,), x)), :x, 0) == 1
        @test string(gruntz_limit(:(_₂F₁(1//2, 1//3, 5//2, x)), :x, 1//2)) == "_₂F₁(1//2, 1//3, 5//2, 1//2)"
        @test string(gruntz_limit(:((_₂F₁(1//2, 1//3, 5//2, x) - _₂F₁(1//2, 1//3, 5//2, 1//2))/(x - 1//2)), :x, 1//2)) ==
              "1//15 * _₂F₁(3//2, 4//3, 7//2, 1//2)"
        @test string(gruntz_limit(:(_₃F₂(1, 1, 1, 2, 2, x)), :x, 1//2)) == "_₃F₂(1, 1, 1, 2, 2, 1//2)"
        # ₁F₁ at ±oo
        @test gruntz_limit(:(_₁F₁(1, 2, x)*x*exp(-x)), :x) == 1
        @test string(gruntz_limit(:(_₁F₁(1//2, 3//2, -x^2)*x), :x)) == "1//2 * sqrt(π)"     # √π/2 erf(x)
        @test gruntz_limit(:(_₁F₁(2, 3, -x)*x^2), :x) == 2
        @test gruntz_limit(:((_₁F₁(1, 2, x)*x*exp(-x) - 1)*exp(x)), :x) == -1             # (e^x - 1)/x
        @test gruntz_limit(:((_₁F₁(1, 2, -x)*x - 1)*exp(x)), :x) == -1                    # (1 - e^(-x))/x
        @test string(gruntz_limit(:(_₁F₁(1//2, 3//2, x)*exp(-x)*x), :x)) == "1//2"
        # ₂F₁ at 1-: Gauss's value, and the logarithmic cases
        @test string(gruntz_limit(:(_₂F₁(1//2, 1//2, 3//2, x)), :x, 1; dir = :-)) == "1//2 * π"   # asin(√x)/√x
        @test gruntz_limit(:((_₂F₁(1//2, 1//2, 3//2, x) - pi/2)/sqrt(1 - x)), :x, 1; dir = :-) == -1
        @test string(gruntz_limit(:(_₂F₁(1//3, 2//3, 1//2, x)*sqrt(1 - x)), :x, 1; dir = :-)) ==
              "π * gamma(1//3) ^ -1 * gamma(2//3) ^ -1"
        @test gruntz_limit(:(_₂F₁(1, 1, 2, x)/log(1 - x)), :x, 1; dir = :-) == -1          # -log(1 - x)/x
        @test gruntz_limit(:((_₂F₁(1, 1, 2, x) + log(1 - x))/((1 - x)*log(1 - x))), :x, 1; dir = :-) == -1
        @test gruntz_limit(:(_₂F₁(2, 2, 3, x)*(1 - x)), :x, 1; dir = :-) == 2
        r = gruntz_limit(:(_₂F₁(1//2, 1//2, 1, x) + log(1 - x)/pi), :x, 1; dir = :-)        # 2K(√x)/π
        @test eval(:(let γ = Base.MathConstants.eulergamma, polygamma = SpecialFunctions.polygamma; $r end)) ≈ 4log(2)/π
        # ₂F₁ at -oo: the connection formula, and by Pfaff's transformation for a - b an integer
        @test string(gruntz_limit(:(_₂F₁(1//2, 1//3, 5//2, -x)*x^(1//3)), :x)) == "3//4 * gamma(1//6) * gamma(13//6) ^ -1"
        @test string(gruntz_limit(:(_₂F₁(1//2, 1, 3//2, -x)*sqrt(x)), :x)) == "1//2 * π"   # atan(√x)/√x
        @test gruntz_limit(:((_₂F₁(1//2, 1, 3//2, -x)*sqrt(x) - pi/2)*sqrt(x)), :x) == -1
        @test gruntz_limit(:(_₂F₁(1, 1, 2, -x)*x/log(x)), :x) == 1                         # log(1 + x)/x
        @test gruntz_limit(:((_₂F₁(1, 1, 2, -x)*x - log(x))*x), :x) == 1
        # not real on the branch cut
        @test_throws GruntzError gruntz_limit(:(_₂F₁(1//2, 1//3, 5//2, x)), :x, 2)
        @test_throws GruntzError gruntz_limit(:(_₂F₁(1//2, 1//3, 5//2, x)), :x)
        @test_throws GruntzError gruntz_limit(:(_₂F₁(1, 1, 2, x)), :x, 1; dir = :+)
        @test_throws GruntzError gruntz_limit(:(_₁F₁(1, x, 1)), :x)                         # a parameter in x
        # ₂F₁ at 1 by Gauss's sum; ₃F₂ at 1-: Frobenius series at t = 1 - x, constants
        # continued by Thomae's relations, and logarithms for an integer excess
        @test string(gruntz_limit(:(_₂F₁(1//3, 1//2, 3//2, 1)), :x)) == "1//2 * sqrt(π) * gamma(2//3) * gamma(7//6) ^ -1"
        @test_throws GruntzError gruntz_limit(:(_₂F₁(1, 1, 2, 1)), :x)                      # divergent
        @test string(gruntz_limit(:(_₃F₂(1, 1, 1, 2, 2, x)), :x, 1; dir = :-)) == "_₃F₂(1, 1, 1, 2, 2, 1)"
        @test gruntz_limit(:((_₃F₂(1, 1, 1, 2, 2, x) - _₃F₂(1, 1, 1, 2, 2, 1))/((1 - x)*log(1 - x))), :x, 1; dir = :-) == 1
        @test string(gruntz_limit(:((_₃F₂(1//3, 1//2, 1//5, 3//2, 7//4, x) - _₃F₂(1//3, 1//2, 1//5, 3//2, 7//4, 1))/(1 - x)),
                                  :x, 1; dir = :-)) == "-4//315 * _₃F₂(4//3, 3//2, 6//5, 5//2, 11//4, 1)"
        @test string(gruntz_limit(:((_₃F₂(1//3, 1//2, 1//5, 3//2, 7//4, x) - _₃F₂(1//3, 1//2, 1//5, 3//2, 7//4, 1) +
                                     4//315*_₃F₂(4//3, 3//2, 6//5, 5//2, 11//4, 1)*(1 - x))/(1 - x)^2), :x, 1; dir = :-)) ==
              "1//13 * _₃F₂(1//3, 1//2, 1//5, 3//2, 7//4, 1) + -31//4095 * _₃F₂(4//3, 3//2, 6//5, 5//2, 11//4, 1)"
        @test string(gruntz_limit(:(_₃F₂(4//3, 3//2, 6//5, 3//4, 7//4, x)*(1 - x)^(23//15)), :x, 1; dir = :-)) ==
              "2 * π ^ -1//2 * gamma(23//15) * gamma(3//4) * gamma(4//3) ^ -1 * gamma(6//5) ^ -1 * gamma(7//4)"
        r = gruntz_limit(:(_₃F₂(4//3, 1//2, 6//5, 3//4, 7//4, x) -
                           gamma(3//4)*gamma(7//4)*gamma(8//15)/(gamma(4//3)*gamma(1//2)*gamma(6//5))*(1 - x)^(-8//15)), :x, 1; dir = :-)
        @test string(r) == "gamma(-1//30) ^ -1 * gamma(-8//15) * gamma(2//3) ^ -1 * gamma(3//4) * gamma(4//3) ^ -1 * " *
                           "gamma(7//4) * _₃F₂(-7//12, 5//12, -8//15, -1//30, 2//3, 1)"            # Thomae
        Sq(r) = GruntzLimit.constS(GruntzLimit.Q(r))
        F32(a...) = Float64(GruntzLimit.hyp_one_big(Sq.(collect(a[1:3])), Sq.(collect(a[4:5]))))
        @test F32(4//3, 1//2, 6//5, 3//4, 7//4) ≈                                                # the continuation
              eval(:(let _₃F₂ = $F32, gamma = SpecialFunctions.gamma; $r end))
        @test string(gruntz_limit(:(_₃F₂(1//2, 1//3, 2, 3//2, 4//3, x)/log(1 - x)), :x, 1; dir = :-)) ==
              "-1//2 * gamma(1//3) ^ -1 * gamma(4//3)"                                          # excess 0
        @test string(gruntz_limit(:(_₃F₂(1//2, 1//3, 3, 3//2, 4//3, x)*(1 - x)), :x, 1; dir = :-)) ==
              "1//4 * gamma(1//3) ^ -1 * gamma(4//3)"                                           # excess -1
        @test_throws GruntzError gruntz_limit(:((_₃F₂(1, 1, 1, 2, 2, x) - pi^2/6 - (1 - x)*log(1 - x))/(1 - x)), :x, 1; dir = :-)
        @test_throws GruntzError gruntz_limit(:(_₃F₂(1, 1, 1, 2, 2, x)), :x, 1; dir = :+)
        @test Float64(GruntzLimit.hyp_one_big(Sq.([1, 1, 1]), Sq.([2, 2])) - big(pi)^2/6) ≈ 0 atol = 1e-70     # ζ(2)
        @test Float64(GruntzLimit.hyp_one_big(Sq.([2, 2, 2]), Sq.([3, 3]); fp = true) + 4big(pi)^2/6) ≈ 0 atol = 1e-70
        # ₀F₁ at ±oo, by besseli and besselj (Hankel's expansion)
        @test gruntz_limit(:(_₀F₁(3//2, x)*4*sqrt(x)*exp(-2*sqrt(x))), :x) == 1             # sinh(2√x)/(2√x)
        @test string(gruntz_limit(:(_₀F₁(2, x)*x^(3//4)*exp(-2*sqrt(x))), :x)) == "1//2 * π ^ -1//2"
        @test gruntz_limit(:(_₀F₁(2, x)/_₀F₁(3, x)/sqrt(x)), :x) == 1//2
        @test gruntz_limit(:(_₀F₁(1, -x)), :x) == 0
        @test gruntz_limit(:(_₀F₁(5//2, -x)*sqrt(x)), :x) == 0
        @test gruntz_limit(:((_₀F₁(1//2, -x) - cos(2*sqrt(x)))*x), :x) == 0
        @test gruntz_limit(:((_₀F₁(3//2, -x)*2*sqrt(x) - sin(2*sqrt(x)))*x), :x) == 0
        @test_throws "oscillates" gruntz_limit(:(_₀F₁(1//2, -x)), :x)
        @test_throws "oscillates" gruntz_limit(:(pFq((), (1//3,), -x^2)), :x)
        # numerical values, for signs
        @test Float64(GruntzLimit.hyp_big(BigFloat[1/2, 1/3], BigFloat[5/2], big"0.5")) ≈
              HypergeometricFunctions._₂F₁(1/2, 1/3, 5/2, 1/2)
        @test Float64(GruntzLimit.hyp_big(BigFloat[1/2, 1/3], BigFloat[5/2], big"-2.0")) ≈
              HypergeometricFunctions._₂F₁(1/2, 1/3, 5/2, -2)
    end

    @testset "lambertw, the branch k = -1" begin
        @test gruntz_limit(:(lambertw(x, -1)), :x, 0; dir = :-) == -Inf
        @test gruntz_limit(:(lambertw(x, -1)/log(-x)), :x, 0; dir = :-) == 1
        @test gruntz_limit(:(lambertw(x, -1) - log(-x) + log(-log(-x))), :x, 0; dir = :-) == 0
        @test gruntz_limit(:(lambertw(x, -1)*exp(lambertw(x, -1))/x), :x, 0; dir = :-) == 1
        @test string(gruntz_limit(:(lambertw(x, -1)), :x, -1//5)) == "lambertw(-1//5, -1)"
        r = gruntz_limit(:((lambertw(x, -1) - lambertw(-1//5, -1))/(x + 1//5)), :x, -1//5; dir = :both)
        W = LambertW.lambertw(-0.2, -1)
        @test eval(:(let lambertw = (z, k) -> $W; $r end)) ≈ W/(-0.2*(1 + W))
        @test gruntz_limit(:(lambertw(x, -1)), :x, :(-exp(-1)); dir = :+) == -1
        @test string(gruntz_limit(:((lambertw(x - exp(-1), -1) + 1)/sqrt(x)), :x, 0; dir = :+)) == "-1 * sqrt(2) * sqrt(exp(1))"
        @test string(gruntz_limit(:(lambertwbp(x, -1)/sqrt(x)), :x, 0; dir = :+)) == "-1 * sqrt(2) * sqrt(exp(1))"
        @test gruntz_limit(:(lambertw(x*exp(x), -1)), :x, -2) == -2
        @test_throws GruntzError gruntz_limit(:(lambertw(x, -1)), :x, 0; dir = :+)
        @test_throws GruntzError gruntz_limit(:(lambertw(x, -1)), :x, -1)
    end

    @testset "erf with two arguments" begin
        @test eval(gruntz_limit(:(exp(x)*erf(exp(-x), 2exp(-x))), :x)) ≈ 2/sqrt(π)
        @test gruntz_limit(:(erf(-x, x)), :x) == 2
        @test eval(gruntz_limit(:(erf(x, 2x)/x), :x, 0; dir = :both)) ≈ 2/sqrt(π)
    end

    @testset "oscillating differences" begin
        nolimit(f, args...) = try
            gruntz_limit(f, args...); false
        catch err
            err isa GruntzError && err.kind === :nolimit
        end
        @test gruntz_limit(:(sin(x + 1/x) - sin(x)), :x) == 0
        @test gruntz_limit(:(cos(x + 1/x) - cos(x)), :x) == 0
        @test gruntz_limit(:(sin(-x + 1/x) + sin(x)), :x) == 0
        @test gruntz_limit(:(sin(x + exp(-x)) - sin(x)), :x) == 0
        @test gruntz_limit(:(sin(sqrt(x^2 + 1)) - sin(x)), :x) == 0
        @test gruntz_limit(:(sin(x^2 + 1/x) - sin(x^2)), :x) == 0
        @test gruntz_limit(:(sin(x + 1/x)^2 - sin(x)^2), :x) == 0
        @test gruntz_limit(:(exp(sin(x + 1/x) - sin(x))), :x) == 1
        @test gruntz_limit(:(x*(sin(x + 1/x) - sin(x)) - cos(x)), :x) == 0
        # x (sin(x + 1/x) - sin(x)) ~ cos(x)
        @test nolimit(:(x*(sin(x + 1/x) - sin(x))), :x)
        @test nolimit(:(x*(cos(x + 1/x) - cos(x))), :x)
        @test nolimit(:(x^2*(sin(x + 1/x) - sin(x) - cos(x)/x)), :x)     # ~ -sin(x)/2
    end

    @testset "powers of a negative number" begin
        nolimit(f, args...) = try
            gruntz_limit(f, args...); false
        catch err
            err isa GruntzError && err.kind === :nolimit
        end
        undefined(f, args...) = try
            gruntz_limit(f, args...); false
        catch err
            err isa GruntzError && err.kind === :undefined
        end
        # (-1)^x as the sign of a sequence when x -> ±oo
        @test nolimit(:((-1)^x), :x)
        @test nolimit(:((-1)^x * 2^x), :x)
        @test nolimit(:((-1)^x * x^2), :x)
        @test gruntz_limit(:((-1)^x * (1//2)^x), :x) == 0
        @test gruntz_limit(:((-1//2)^x), :x) == 0
        @test gruntz_limit(:((-1)^x/x), :x) == 0
        @test gruntz_limit(:((-2)^x), :x, -Inf) == 0
        @test undefined(:((-1)^x), :x, 0)
    end

    @testset "even powers of a negative quantity" begin
        # sqrt(u^2) = |u|: u = log(x) is negative for x < 1
        @test gruntz_limit(:(sqrt(log(x)^2)/log(x)), :x, 1; dir = :-) == -1
        @test gruntz_limit(:(sqrt(log(x)^2)/log(x)), :x, 1; dir = :+) == 1
        @test gruntz_limit(:(1/(x*sqrt(log(x)^2))), :x, 1; dir = :-) == Inf
        @test gruntz_limit(:(sqrt(log(x)^2)/log(x)), :x, 1//2) == -1
        @test gruntz_limit(:((log(x)^2)^(1//2)/log(x)), :x, 1//2) == -1
        @test gruntz_limit(:(sqrt(log(x)^2)/log(x)), :x, 0) == -1
        @test gruntz_limit(:(sqrt(log(x)^2)/log(x)), :x) == 1
        @test gruntz_limit(:(sqrt(log(x)^2)), :x, 1//2) == :(log(2))
        @test gruntz_limit(:(sqrt(sin(x)^2)/sin(x)), :x, 0; dir = :-) == -1
        @test gruntz_limit(:(sqrt(atan(x)^2)/atan(x)), :x, -Inf) == -1
        @test gruntz_limit(:((x - 1)*sqrt(1/(x - 1)^2)), :x, 1; dir = :-) == -1
        @test gruntz_limit(:(sqrt(log(x)^4)/log(x)^2), :x, 1//2) == 1
        # fractional powers and logs of a positive -log(x), for x < 1
        @test gruntz_limit(:(log(-log(x))), :x, 1//2) == :(log(log(2)))
        @test gruntz_limit(:(sqrt(-log(x))), :x, 1//2) == :(sqrt(log(2)))
        @test eval(gruntz_limit(:((log(x)^2)^(1//3)), :x, 1//2)) ≈ log(2)^(2/3)
        # abs of an oscillating quantity is bounded
        @test gruntz_limit(:(sqrt(sin(x)^2)/x), :x) == 0
        @test gruntz_limit(:(abs(sin(x))/x), :x) == 0
        @test gruntz_limit(:(x*(2 + abs(sin(x)))), :x) == Inf
        @test_throws GruntzError gruntz_limit(:(abs(cos(x))), :x)
    end

    @testset "expinti and besselk" begin
        # Ei(u) ~ exp(u)/u (1 + 1/u + 2/u^2 + ...) at ±oo
        @test gruntz_limit(:(expinti(-x)*exp(x)), :x) == 0
        @test gruntz_limit(:(expinti(x)*exp(-x)), :x) == 0
        @test gruntz_limit(:(expinti(x)*exp(-x)), :x, -Inf) == 0
        @test gruntz_limit(:(x*exp(-x)*expinti(x)), :x) == 1
        @test gruntz_limit(:(x*exp(x)*expinti(-x)), :x) == -1
        @test gruntz_limit(:(x*(x*exp(-x)*expinti(x) - 1)), :x) == 1
        @test gruntz_limit(:(expinti(x)), :x) == Inf
        # at finite points: Ei(u) = γ + log|u| + ... near 0
        @test eval(gruntz_limit(:(expinti(x) - log(x)), :x, 0)) ≈ Base.MathConstants.eulergamma
        @test eval(gruntz_limit(:(expinti(x) - log(-x)), :x, 0; dir = :-)) ≈ Base.MathConstants.eulergamma
        @test gruntz_limit(:(expinti(x)), :x, 0) == -Inf
        @test gruntz_limit(:((expinti(x) - expinti(1))/(x - 1)), :x, 1; dir = :both) == :(exp(1))
        @test gruntz_limit(:(expinti(x)), :x, 2) == :(expinti(2))
        # besselk(ν, u): by continuity (Taylor's series) at u > 0, Hankel's expansion at +oo
        @test gruntz_limit(:(besselk(1, cos(x))), :x, 0) == :(besselk(1, 1))
        @test gruntz_limit(:((besselk(0, x) - besselk(0, 1))/(x - 1)), :x, 1; dir = :both) == :(-1 * besselk(1, 1))
        @test eval(gruntz_limit(:(besselk(1, x)*exp(x)*sqrt(x)), :x)) ≈ sqrt(π/2)
        @test gruntz_limit(:(besselk(2, x)/besselk(1, x)), :x) == 1
        @test gruntz_limit(:(x*(besselk(1, x)/besselk(0, x) - 1)), :x) == 1//2
        # at 0+, by the expansion of K_ν there (SymPy #22911)
        @test gruntz_limit(:(x*besselk(1, x)), :x, 0) == 1
        @test gruntz_limit(:(x^3*besselk(1, x)), :x, 0) == 0
        @test gruntz_limit(:(besselk(1, x)), :x, 0) == Inf
        @test gruntz_limit(:(x^3*besselk(3, x)), :x, 0) == 8
        @test string(gruntz_limit(:(besselk(0, x) + log(x)), :x, 0)) == "-1 * γ + log(2)"
        @test gruntz_limit(:((x*besselk(1, x) - 1)/(x^2*log(x))), :x, 0) == 1//2
        @test string(gruntz_limit(:(sqrt(x)*besselk(1//2, x)), :x, 0)) == "sqrt(1//2) * sqrt(π)"
        r = gruntz_limit(:(x^(1//3)*besselk(1//3, x)), :x, 0)                      # Γ(1/3) 2^(1/3)/2
        @test eval(:(let gamma = GruntzLimit.SpecialFunctions.gamma; $r end)) ≈ 2.678938534707747*2^(1/3)/2
        # for u < 0, its principal value K_ν(-v) = exp(-iνπ) K_ν(v) - iπ I_ν(v)
        @test gruntz_limit(:(x*besselk(1, x)), :x, 0; dir = :both) == 1
        @test gruntz_limit(:(x^3*besselk(1, x)), :x, 0; dir = :both) == 0
        @test string(gruntz_limit(:(besselk(1, x)), :x, -1)) == "-1 * (im) * π * besseli(1, 1) + -1 * besselk(1, 1)"
        @test_throws GruntzError gruntz_limit(:(besselk(0, x)), :x, 0; dir = :both)
        @test_throws GruntzError gruntz_limit(:(besselk(1, 0) + x), :x)
        # besselj(ν, u): (u/2)^ν/Γ(ν + 1) (1 + O(u²)) at 0, a parameter order too; Taylor's
        # series elsewhere (SymPy #21701)
        @test gruntz_limit(:(besselj(7, z)/z^7), :z, 0; dir = :both) == 1//645120
        @test gruntz_limit(:(besselj(-1, z)/z), :z, 0; dir = :both) == -1//2
        @test gruntz_limit(:((besselj(0, z) - 1)/z^2), :z, 0; dir = :both) == -1//4
        @test gruntz_limit(:(besselj0(z) + besselj1(z)/z), :z, 0) == 3//2
        @test eval(gruntz_limit(:(besselj(1//2, z)/sqrt(z)), :z, 0)) ≈ sqrt(2/π)
        @test string(gruntz_limit(:((besselj(1, 2 + z) - besselj(1, 2))/z), :z, 0; dir = :both)) ==
              "1//2 * besselj(0, 2) + -1//2 * besselj(2, 2)"
        r = gruntz_limit(:(besselj(m, z)/z^m), :z, 0)
        @test eval(:(let m = 3, gamma = GruntzLimit.SpecialFunctions.gamma; $r end)) ≈ 1/48
        @test gruntz_limit(:(besselj(0, z)), :z) == 0                                          # Hankel's expansion
        @test gruntz_limit(:(besselj(1, -z)), :z) == 0
        @test gruntz_limit(:(besselj(1//3, z)*z^(1//3)), :z) == 0
        @test gruntz_limit(:((besselj(1//2, z) - sqrt(2/(pi*z))*sin(z))*z), :z) == 0
        @test_throws "oscillates" gruntz_limit(:(besselj(0, z)*sqrt(z)), :z)
        @test_throws GruntzError gruntz_limit(:(besselj(1//3, -z)), :z)                       # not real
        @test_throws "rational order" gruntz_limit(:(besselj(m, z)), :z)
        # besseli(ν, u): I_ν(u) ~ exp(u)/sqrt(2πu) at +oo; Taylor's series, and its series at 0
        @test gruntz_limit(:(besseli(0, x)), :x) == Inf
        @test eval(gruntz_limit(:(besseli(1, x)*exp(-x)*sqrt(x)), :x)) ≈ 1/sqrt(2π)
        @test gruntz_limit(:(besseli(1, x)/besseli(0, x)), :x) == 1
        @test gruntz_limit(:(x*(1 - besseli(1, x)/besseli(0, x))), :x) == 1//2
        @test gruntz_limit(:(besseli(1, x)/x), :x, 0; dir = :both) == 1//2
        @test gruntz_limit(:(besseli(1, x)), :x, -Inf) == -Inf
        @test string(gruntz_limit(:((besseli(0, x) - besseli(0, 1))/(x - 1)), :x, 1; dir = :both)) == "besseli(1, 1)"
        @test eval(gruntz_limit(:(besseli(-1//2, x)*sqrt(x)), :x, 0)) ≈ sqrt(2/π)
        @test_throws GruntzError gruntz_limit(:(besselk(a, x)), :x)
        # airyai, airybi: through besselk and besseli for a positive argument (SymPy #10804)
        @test eval(gruntz_limit(:(airybi(x)*x^(1//4)*exp(-2x^(3//2)/3)), :x)) ≈ 1/sqrt(π)
        @test eval(gruntz_limit(:(airyai(x)*x^(1//4)*exp(2x^(3//2)/3)), :x)) ≈ 1/(2sqrt(π))
        @test gruntz_limit(:(airyai(x)), :x) == 0
        @test gruntz_limit(:(airybi(x)), :x) == Inf
        @test gruntz_limit(:(airyai(x)/airyai(x + 1)), :x) == Inf
        @test gruntz_limit(:(x^(5//4)*exp(2x^(3//2)/3)*airyai(x)*2*sqrt(π) - x), :x) == 0
        SF = GruntzLimit.SpecialFunctions
        ev(r) = eval(:(let gamma = $(SF.gamma), besselk = $(SF.besselk); $r end))
        @test ev(gruntz_limit(:(airyai(x)), :x, 0; dir = :+)) ≈ 3^(-2/3)/SF.gamma(2/3)
        @test ev(gruntz_limit(:((airybi(x) - airybi(0))/x), :x, 0; dir = :+)) ≈ 3^(1/6)/SF.gamma(1/3)
        @test ev(gruntz_limit(:((airyai(x) - airyai(1))/(x - 1)), :x, 1; dir = :both)) ≈ SF.airyaiprime(1.0)
        @test gruntz_limit(:(airyai(-1) + x), :x, 0) == :(airyai(-1))
        @test_throws "positive near the limit point" gruntz_limit(:(airyai(x)), :x, -1)
        # at -oo, (cos θ P(ζ) + sin θ Q(ζ))/(√π v^(1/4)), θ = ζ - π/4, ζ = 2/3 v^(3/2), v = -u
        @test gruntz_limit(:(airyai(-x)), :x) == 0
        @test gruntz_limit(:(airybi(x)), :x, -Inf) == 0
        @test gruntz_limit(:(airybi(-x^2)/x), :x) == 0
        @test_throws "oscillates" gruntz_limit(:(x^(1//4)*airyai(-x)), :x)
        @test_throws "oscillates" gruntz_limit(:(x^(1//4)*airybi(-x)), :x)
        @test_throws "oscillates" gruntz_limit(:(airyaiprime(-x)), :x)
        @test gruntz_limit(:(airybiprime(-x)/x), :x) == 0
        # airyaiprime, airybiprime: through besselk and besseli of order 2/3
        @test eval(gruntz_limit(:(airyaiprime(x)*x^(-1//4)*exp(2x^(3//2)/3)), :x)) ≈ -1/(2sqrt(π))
        @test eval(gruntz_limit(:(airybiprime(x)*x^(-1//4)*exp(-2x^(3//2)/3)), :x)) ≈ 1/sqrt(π)
        @test gruntz_limit(:(airyaiprime(x)/airyai(x) + sqrt(x)), :x) == 0
        @test ev(gruntz_limit(:(airyaiprime(x)), :x, 0; dir = :+)) ≈ SF.airyaiprime(0.0)
        @test ev(gruntz_limit(:(airybiprime(x)), :x, 0; dir = :+)) ≈ SF.airybiprime(0.0)
        # Bessel functions of constant arguments with orders in [-1, 1], so that these cancel
        @test gruntz_limit(:((airyai(x) - airyai(1))/(x - 1) - airyaiprime(1)), :x, 1; dir = :both) == 0
        @test gruntz_limit(:((airybi(x) - airybi(1))/(x - 1) - airybiprime(1)), :x, 1; dir = :both) == 0
        @test string(gruntz_limit(:(besselk(4//3, 2) + x), :x, 0)) == "1//3 * besselk(1//3, 2) + besselk(2//3, 2)"
    end

    @testset "complex values" begin
        # |(x - i)/(-x - i)|² = 1 recognised, so its log is iπ at the cut (SymPy #22220)
        @test eval(gruntz_limit(:(log((x - im)/(-x - im))), :x)) ≈ π*im
        @test eval(gruntz_limit(:(log((x - im)/(-x - im))), :x, -Inf)) ≈ -π*im
        # a real expression whose log or fractional power meets a negative argument, on
        # the principal branches (SymPy #21899, #21733)
        @test gruntz_limit(:((t + 1)*cos(log(-t - 1))), :t, -1; dir = :+) == 0
        @test gruntz_limit(:((sqrt(1 - x) - 2)/(2 + (x - 5)^(1//3))), :x, -3; dir = :both) == 0
        @test eval(gruntz_limit(:((x - 5)^(1//3)), :x, -3)) ≈ 1 + sqrt(3)*im
        @test eval(gruntz_limit(:(log(x)), :x, -1)) ≈ π*im
        @test eval(gruntz_limit(:(sqrt(x - 1)), :x, 0)) ≈ im
        # acosh(u) = i acos(u) for -1 < u < 1 (SymPy #10868); asech(u) at u + 0i is
        # acosh(1/u - 0i), as in Julia: asech(2 + 0im) = -iπ/3
        @test eval(gruntz_limit(:(asech(x)), :x)) ≈ -π/2*im
        @test eval(gruntz_limit(:(acosh(x)), :x, 0; dir = :+)) ≈ π/2*im
        @test eval(gruntz_limit(:(asech(-x)), :x)) ≈ -π/2*im
        @test eval(gruntz_limit(:(acosh(x/2)), :x, 1)) ≈ π/3*im
        @test eval(gruntz_limit(:(log(x) + asech(x)), :x, 0; dir = :+)) ≈ log(2)
        @test_throws "direction of the complex plane" gruntz_limit(:(log(x) + asech(x)), :x)   # oo + iπ/2
        @test_throws "direction of the complex plane" gruntz_limit(:(acosh(-x)), :x)          # oo + iπ
        # asin(u) = -i log(iu + sqrt(1 - u) sqrt(1 + u)), acos(u) = π/2 - asin(u), with
        # Julia's values on the cuts, at u + 0i: acos(2 + 0im) = -i acosh(2) (SymPy #4004)
        @test gruntz_limit(:(acos(1/(1 - x))), :x, 0; dir = :+) == 0
        @test gruntz_limit(:(acos(1/(1 - x))), :x, 0; dir = :both) == 0
        @test gruntz_limit(:(acos(1 + x)), :x, 0; dir = :+) == 0
        @test eval(gruntz_limit(:(acos(1 + x)/sqrt(x)), :x, 0; dir = :+)) ≈ -sqrt(2)*im
        @test eval(gruntz_limit(:((asin(1 + x) - π/2)/sqrt(x)), :x, 0; dir = :+)) ≈ sqrt(2)*im
        @test eval(gruntz_limit(:(acos(-1 - x)), :x, 0; dir = :+)) ≈ π
        @test eval(gruntz_limit(:((acos(-1 - x) - π)/sqrt(x)), :x, 0; dir = :+)) ≈ -sqrt(2)*im
        # the inverse functions on their cuts are Julia's at complex(u, 0.0), as SymJ's N
        for f in (:asin, :acos, :asec, :acsc, :acosh, :asech, :atanh, :acoth),
            u in (3, 2, 3//2, 1//2, -1//2, -3//2, -2, -5//2)
            @test eval(gruntz_limit(:($f($u + x)), :x, 0)) ≈ getfield(Base, f)(complex(float(u), 0.0))
        end
        @test eval(gruntz_limit(:(acoth(1/x)), :x)) ≈ -π/2*im
        @test eval(gruntz_limit(:(atanh(1 + x) + log(x)/2), :x, 0; dir = :+)) ≈ log(2)/2 + π/2*im
        @test eval(gruntz_limit(:(asec(1 - x)/sqrt(x)), :x, 0; dir = :+)) ≈ sqrt(2)*im
        # log of a quantity that tends to an irrational negative constant
        @test eval(gruntz_limit(:(log(x - 2 + sqrt(3))), :x, 0)) ≈ log(complex(sqrt(3) - 2))
        @test eval(gruntz_limit(:(sqrt(x - 2 + sqrt(3))), :x, 0)) ≈ sqrt(complex(sqrt(3) - 2))
        # atan(z) = i/2 (log(1 - i*z) - log(1 + i*z)) (SymPy #23760)
        @test eval(gruntz_limit(:(atan(x - im)), :x)) ≈ π/2
        @test eval(gruntz_limit(:(atan(x + 2im)), :x)) ≈ π/2
        @test eval(gruntz_limit(:(atan(x + 2im)), :x, -Inf)) ≈ -π/2
        @test gruntz_limit(:(x*(atan(x - im) - π/2)), :x) == -1
        @test gruntz_limit(:(x^2*(atan(x - im) - π/2 + 1/x)), :x) == -im
        @test gruntz_limit(:(atan(im*x)/x), :x, 0) == im
        @test gruntz_limit(:(exp(-(2 + 3im)*x)), :x) == 0
        @test gruntz_limit(:(exp(-$(2 + 3im)*x)), :x) == 0          # a Complex in the Expr
        @test gruntz_limit(:(-exp(-(2 + 3im)*x)/(2 + 3im)), :x, 0) == -2//13 + 3//13*im
        @test gruntz_limit(:(sqrt(2 + im*x)), :x, 0) == :(sqrt(2))
        @test gruntz_limit(:((exp(im*x) - 1)/x), :x, 0) === 0 + 1im
        @test gruntz_limit(:(sin(im*x)/x), :x, 0) == im
        @test gruntz_limit(:(exp(im*x) + exp(-im*x)), :x, 0) == 2
        @test gruntz_limit(:(real(exp(im*x))), :x, 0) == 1
        @test gruntz_limit(:(exp(im*x)/x), :x) == 0
        @test eval(gruntz_limit(:((1 + im/x)^x), :x)) ≈ exp(im)
        @test gruntz_limit(:((x + im)/(x - im)), :x) == 1
        # i written as (-1)^(1/2), as SymJ does
        @test gruntz_limit(:(exp(-(2 + 3*(-1)^(1//2))*x)), :x) == 0
        @test gruntz_limit(:((exp((-1)^(1//2)*x) - 1)/x), :x, 0) == im
        # principal branch: the sides of the cut along the negative reals
        @test gruntz_limit(:(sqrt(-1 + im*x)), :x, 0; dir = :+) == im
        @test gruntz_limit(:(sqrt(-1 + im*x)), :x, 0; dir = :-) == -im
        @test_throws GruntzError gruntz_limit(:(sqrt(-1 + im*x)), :x, 0; dir = :both)
        @test eval(gruntz_limit(:(log(-1 + im*x)), :x, 0)) ≈ im*π
        # parameters
        @test gruntz_limit(:(exp(-(a + im*b)*x)), :x; signs = Dict(:a => :positive)) == 0
        cs = gruntz_cases(:(exp(-(a + im)*x)), :x)
        @test cs(:a => 1) == 0 && cs(:a => -1) === :nolimit
        # no limit, or not finite
        @test_throws GruntzError gruntz_limit(:(exp(im*x)), :x)
        @test_throws GruntzError gruntz_limit(:(im/x), :x, 0)
        @test_throws GruntzError gruntz_limit(:(erf(im*x)), :x, 0)
    end

    @testset "fractional powers of w" begin
        # exp(-x/100) is w^(1/100) for w = exp(-x): the series are taken in w^(1/100)
        # (these did not finish in minutes)
        @test eval(gruntz_limit(:(x/((x - 6)*sinh(tanh(3x/100)) + tanh(x) - 1//2)), :x)) ≈ 1/sinh(1)
        @test eval(gruntz_limit(:(x/((x - 6)*sinh(tanh(0.03x)) + tanh(x) - 0.5)), :x)) ≈ 1/sinh(1)
        @test eval(gruntz_limit(:(sinh(tanh(x/100))), :x)) ≈ sinh(1)
        @test gruntz_limit(:(x*sinh(tanh(x/100)) - x), :x) == Inf
        # terms of a higher order in w are still reached
        @test gruntz_limit(:(exp(2x)*(tanh(x) - 1) + tanh(x/50)), :x) == -1
        @test gruntz_limit(:(exp(2x)*(tanh(x) - 1 + exp(-x/50)) - exp(2x - x/50)), :x) == -2
    end

    @testset "powers of a complex constant" begin
        # b^x = |b|^x exp(i x arg b) (SymPy #23915)
        @test gruntz_limit(:((1//10 + im/10)^x), :x) == 0
        @test gruntz_limit(:((0.1 + 0.1im)^x), :x) == 0
        @test gruntz_limit(:((1//10 + im/10)^x/x), :x) == 0
        @test gruntz_limit(:((1 - (1//10 + im/10)^x)/(1 - (1//10 + im/10))), :x) == 45//41 + 5//41*im
        @test_throws "oscillates" gruntz_limit(:((1 + im)^x), :x)
        @test_throws "oscillates" gruntz_limit(:(((3 + 4im)/5)^x), :x)
    end

    @testset "a negative base with a symbolic exponent" begin
        # (SymPy #24067) x^n for x < 0 is real only for an integer n
        sg = Dict(:n => :positive)
        @test gruntz_limit(:(x^n), :x, 0; signs = sg) == 0
        @test_throws "symbolic exponent" gruntz_limit(:(x^n), :x, 0; dir = :-, signs = sg)
        @test_throws "symbolic exponent" gruntz_limit(:(x^n), :x, 0; dir = :both, signs = sg)
        @test gruntz_limit(:((5x)^(n + 2)/x^2), :x, 0; signs = sg) == 0
        @test_throws "symbolic exponent" gruntz_limit(:((5x)^(n + 2)/x^2), :x, 0; dir = :-, signs = sg)
        # a real constant exponent that is not rational: on the principal branch (SymPy #7096)
        @test_throws "direction of the complex plane" gruntz_limit(:(x^(-sqrt(2))), :x, 0; dir = :-)
        @test_throws "direction of the complex plane" gruntz_limit(:(x^(-pi)), :x, 0; dir = :-)
        @test gruntz_limit(:(x^(-sqrt(2))), :x, 0; dir = :+) == Inf
        @test gruntz_limit(:(x^sqrt(2)), :x, 0; dir = :-) == 0
        @test eval(gruntz_limit(:(x^sqrt(2)), :x, -1)) ≈ cis(π*sqrt(2))
    end

    @testset "parameter constants that vanish identically" begin
        # sin(a)^2 + cos(a)^2 - 1 is 0, not a generic nonzero coefficient (SymPy #6364)
        f = :(z/(sqrt(1 + z)*sin(a)^2 + sqrt(1 - z)*cos(a)^2 - 1))
        r = gruntz_limit(f, :z, 0)
        @test eval(:(let a = 0.3; $r end)) ≈ -2/cos(0.6)
        @test eval(gruntz_limit(:(z/(sqrt(1 + z)*sin(3//10)^2 + sqrt(1 - z)*cos(3//10)^2 - 1)), :z, 0; dir = :both)) ≈ -2/cos(0.6)
        r = gruntz_limit(:(z/(sqrt(1 + z)*sin(a)^2 + sqrt(1 - z)*(1 - sin(a)^2) - 1)), :z, 0; dir = :both)
        @test eval(:(let a = 0.3; $r end)) ≈ -2/cos(0.6)
        # (1 + n)^-1 + n (1 + n)^-1 - 1 is 0, and the answer is in lowest terms (SymPy #6843, #6366)
        R = :((n + 1)*x^(n + 1)/(x^(n + 1) - 1) - x/(x - 1))
        @test string(gruntz_limit(R, :x, 1; signs = Dict(:n => :positive))) == "1//2 * n"
        @test string(gruntz_limit(R, :x, 1; dir = :both, signs = Dict(:n => :positive))) == "1//2 * n"
        @test string(gruntz_limit(R, :x, 1; dir = :-, signs = Dict(:n => :positive))) == "1//2 * n"
        cs = gruntz_cases(R, :x, 1)
        @test [join(string.(c.first), ", ") => string(c.second) for c in cs] == ["n == -1" => "undefined", "n != -1" => "1//2 * n"]
        @test cs(:n => 3) == 3//2
    end

    @testset "a symbolic exponent whose leading coefficient can vanish" begin
        # SymPy #5172: the case tree ends; where the leading coefficient vanishes
        # (r = 1 - 2^c) the series coefficients, polynomials in c, grow without end, and
        # the computation stops with an error instead of hanging
        F = :(((2n*(n - r + 1)/(n + r*(n - r + 1)))^c + (r - 1)*(n*(n - r + 2)/(n + r*(n - r + 1)))^c - n)/(n^c - n))
        L = gruntz_limit(F, :n; signs = Dict(:(c - 1) => :positive, :(r + 1) => :positive))
        @test eval(:(let c = 2, r = 1; $L end)) ≈ 1                  # (r + 3)/(r + 1)^2
        @test eval(:(let c = 3, r = 2; $L end)) ≈ 9/27                # (2^c + r - 1)/(r + 1)^c
        cs = gruntz_cases(F, :n)
        @test cs(:c => -1, :r => 2) == 1
        @test cs(:c => 1//2, :r => 2) == 1
        @test cs(:c => 1, :r => 2) === :undefined
        @test cs(:c => 3, :r => 2) ≈ 1/3
        G = Meta.parse(replace(string(F), r"\br\b" => "(1 - 2^c)"))
        @test_throws "too complicated" gruntz_limit(G, :n; signs = Dict(:(c - 1) => :positive))
    end

    @testset "zeta" begin
        # exact at the integers, by continuity elsewhere, its pole at 1 (SymPy #6909)
        @test string(gruntz_limit(:(zeta(x)), :x, 2; dir = :both)) == "1//6 * π ^ 2"
        @test string(gruntz_limit(:(zeta(2x)), :x, 2; dir = :both)) == "1//90 * π ^ 4"
        @test gruntz_limit(:(zeta(x)), :x, 0) == -1//2
        @test gruntz_limit(:(zeta(x)), :x, -1) == -1//12
        @test gruntz_limit(:(zeta(x)), :x, 3) == :(zeta(3))
        @test gruntz_limit(:(zeta(x)), :x, 1; dir = :+) == Inf
        @test gruntz_limit(:(zeta(x)), :x, 1; dir = :-) == -Inf
        @test gruntz_limit(:((x - 1)*zeta(x)), :x, 1; dir = :both) == 1
        @test string(gruntz_limit(:(zeta(x) - 1/(x - 1)), :x, 1; dir = :both)) == "γ"
        @test string(gruntz_limit(:(zeta(x)*sin(x - 2)/(x - 2)), :x, 2)) == "1//6 * π ^ 2"
        @test string(gruntz_limit(:(_zeta_num(x)), :x, 2)) == "1//6 * π ^ 2"   # SymJ's name
        # its derivatives are not known: such limits fail rather than guess
        @test_throws "leading term" gruntz_limit(:((zeta(x) - zeta(2))/(x - 2)), :x, 2)
        @test_throws "tends to infinity" gruntz_limit(:(zeta(x)), :x)
    end

    @testset "abs of a power of a negative quantity" begin
        # |sqrt(u)| = sqrt(|u|), u < 0 included (SymPy #25681)
        @test gruntz_limit(:(x/abs(sqrt(x^2 - 1))), :x, -1; dir = :+) == -Inf
        @test gruntz_limit(:(x/abs(sqrt(x^2 - 1))), :x, -1; dir = :-) == -Inf
        @test gruntz_limit(:(x/abs(sqrt(x^2 - 1))), :x, 1; dir = :-) == Inf
        @test gruntz_limit(:(x/abs(sqrt(x^2 - 1))), :x, 1; dir = :+) == Inf
        @test gruntz_limit(:(abs(sqrt(-x))), :x, 0; dir = :+) == 0
        @test eval(gruntz_limit(:(abs(x^(1//2) - 2)*abs((x - 4)^(3//2))), :x, 1)) ≈ 3*sqrt(3)
        # |b^n| = |b|^n; b^n for b < 0 oscillates (SymPy #26513)
        @test eval(gruntz_limit(:(abs((-x/(x + 1))^x)), :x)) ≈ exp(-1)
        @test eval(gruntz_limit(:(abs(-2*(-x/(x + 1))^x)), :x)) ≈ 2exp(-1)
        @test_throws "oscillates" gruntz_limit(:((-x/(x + 1))^x), :x)
        @test_throws "oscillates" gruntz_limit(:((-x)^x/x^x), :x)
        # abs of an oscillating factor in the expansion variable
        @test gruntz_limit(:(abs((-2)^x/3^x)), :x) == 0
        @test gruntz_limit(:(abs(cos(x)*exp(-x))), :x) == 0
        @test gruntz_limit(:(abs((x - exp(x))*exp(-x))), :x) == 1
        @test_throws "oscillates" gruntz_limit(:(abs(cos(x)*exp(-x))*exp(x)), :x)
    end

    @testset "constants pi, π and ℯ" begin
        # bare symbols are constants, not free parameters, so their sign is known
        @test gruntz_limit(:(exp(pi*x)), :x) == Inf
        @test gruntz_limit(:(exp(-π*x)), :x) == 0
        @test gruntz_limit(:(x^ℯ / exp(x)), :x) == 0
        @test gruntz_limit(:(log(ℯ*x) - log(x)), :x) == 1
        @test gruntz_limit(:(atan(x) - pi/2), :x) == 0
        @test gruntz_limit(:(x * (atan(x) - pi/2)), :x) == -1
        @test gruntz_limit(:(x/(x - pi)), :x, :pi) == Inf
        @test gruntz_limit(:(pi*x/x), :x, 0) === π
        @test gruntz_limit(:(sin(π*x)/x), :x, 0) === π
        @test gruntz_limit(:((1 + ℯ/x)^x), :x) == :(exp(exp(1)))
    end

    @testset "trigonometric functions at multiples of π" begin
        @test gruntz_limit(:(tan(x)^tan(2x)), :x, :(π/4); dir = :both) == :(exp(1) ^ -1)
        @test ev(gruntz_limit(:(sin(x - π/4)/(cos(x) - sin(x))), :x, :(π/4); dir = :both)) ≈ -1/sqrt(2)
        @test gruntz_limit(:(cos(π/3) + x), :x, 0) == 1//2
    end

    @testset "irrational ratio of exponents" begin
        @test ev(gruntz_limit(:((2^x - 1)/(3^x - 1)), :x, 0; dir = :both)) ≈ log(2)/log(3)
        @test gruntz_limit(:((2^(1/x) + 3^(1/x))^x), :x, 0) == 3
        # a ratio of floats, with a large numerator and denominator (SymPy #23266)
        @test gruntz_limit(:(-0.295084971874737*exp(-18.9442719099992t) +
                             5.29508497187474*exp(-1.05572809000084t)), :t) == 0
        @test gruntz_limit(:((exp(-18.9442719099992t) + exp(-1.05572809000084t))/exp(-18.9442719099992t)), :t) == Inf
        @test gruntz_limit(:(exp(t)/(exp(t) + exp(0.99999999t))), :t) == 1
        @test gruntz_limit(:((exp(t) + exp(0.99999999t))/exp(0.99999999t)), :t) == Inf
    end

    @testset "the real cube root" begin
        # cbrt(-8) = -2, not the principal (-8)^(1/3) (SymPy #22824)
        @test gruntz_limit(:(cbrt(x)), :x, -8; dir = :both) == -2
        @test gruntz_limit(:((x^2 + 10x + 16)/(12 + 6cbrt(x))), :x, -8; dir = :both) == -12
        @test gruntz_limit(:(cbrt(x)), :x, -Inf) == -Inf
        @test gruntz_limit(:(cbrt(x)/x), :x, 0; dir = :-) == Inf
        @test gruntz_limit(:(cbrt(x^3 + x^2) - x), :x, -Inf) == 1//3
        @test gruntz_limit(:(cbrt(-8) + 1/x), :x) == -2
        # an argument with a nonzero limit needs no sign of a parameter: cbrt(a^2 x) at
        # x = a is a for either sign (SymJ's L'Hôpital example)
        @test gruntz_limit(:(cbrt(a^2*x)), :x, :a) == :a
        @test string(gruntz_limit(:(cbrt(a^2*x)), :x, 1)) == "a ^ 2//3"
        @test gruntz_limit(:(sign(a^2*x)), :x, 1) == 1     # a^2 > 0, a generic
        lh = :((sqrt(2 * a^3 * x - x^4) - a * cbrt(a^2 * x)) / (a - a^(1 // 4) * x^(3 // 4)))
        @test string(gruntz_limit(lh, :x, :a)) == "16//9 * a"
        @test string(gruntz_limit(lh, :x, :a; signs = [])) == "16//9 * a"
        @test gruntz_limit(lh, :x, 1) isa Expr                 # the generic value
        # the case split ends, without a stack overflow (a sum whose cleared factors
        # include its own base: possible_signs -> atom_sign -> possible_signs), and
        # without splitting again under a second unsolved condition
        cs = gruntz_cases(lh, :x, 1)
        @test length(cs) <= 20
        @test any(c -> string(c.second) == string(gruntz_limit(lh, :x, 1)), cs)
        @test [join(string.(c.first), ", ") => string(c.second) for c in gruntz_cases(lh, :x, :a)] ==
              ["a <= 0" => "undefined", "a > 0" => "16//9 * a"]
    end

    @testset "square roots of perfect squares" begin
        # sqrt(c p^2) = sqrt(c) |p|, decided by the signs given (SymPy #23525)
        f = :(sqrt((m + 1 - sqrt((m + 1)^2 - m*(1 - cos(k))))/m)/k)
        r = gruntz_limit(f, :k, 0; signs = Dict(:m => :positive))
        @test all(m0 -> eval(:(let m = $m0; $r end)) ≈ 1/(2sqrt(m0 + 1)), (1//2, 2, 7))
        @test_throws "one-sided limits differ" gruntz_limit(f, :k, 0; dir = :both, signs = Dict(:m => :positive))
        @test gruntz_limit(:((m + 1 - sqrt(m^2 + 2m + 1))*k), :k; signs = Dict(:m => :positive)) == 0
        @test gruntz_limit(:((sqrt(4a^2 - 12a*b + 9b^2) - 2a + 3b)*x), :x;
                           signs = Dict(:(2a - 3b) => :positive)) == 0
        @test gruntz_limit(:(sqrt(a^2 + 2a*b + b^2)*x), :x) == Inf
        cs = gruntz_cases(:((m + 1 - sqrt(m^2 + 2m + 1))*k), :k)
        @test Dict(string(c.first) => c.second for c in cs) ==
              Dict("GruntzLimit.CaseCondition[m < -1]" => -Inf, "GruntzLimit.CaseCondition[m >= -1]" => 0)
        # without signs, a leading p - |p| is not taken to be nonzero: it vanishes for all
        # p ≥ 0, so the sign of p is needed (the derivative in SymPy #23525 gave 0)
        R = :(sqrt(-(-2*cos(a*k) + 2)*M1*M2 + (M1 + M2)^2))
        d = :(C*a*sin(a*k)/(2*$R*sqrt(C*(M1 + M2 - $R)/(M1*M2))))
        @test_throws "the sign of `M1 + M2`" gruntz_limit(d, :k, 0)
        @test_throws "the sign of `M + 1`" gruntz_limit(:(sqrt(M + 1 - sqrt((M + 1)^2 - k^2))/k), :k, 0)
        r = gruntz_limit(d, :k, 0; signs = Dict(:C => :positive, :a => :positive, :(M1 + M2) => :positive))
        @test eval(:(let C = 1, a = 1, M1 = 1, M2 = 1; $r end)) ≈ 1/2
        cs = gruntz_cases(:(1/(M + 1 - sqrt((M + 1)^2 - k^2))), :k, 0)
        D = Dict(string(c.first) => c.second for c in cs)
        # split on M + 1, the root of (M + 1)^2; M = -1: 1/(-sqrt(-k^2)) = 1/(-i|k|),
        # infinite in a complex direction
        e = pop!(D, "GruntzLimit.CaseCondition[M == -1]")
        @test occursin("complex plane", e.msg)
        @test e.kind === :complex_infinity
        # the same kind when thrown; an argument of atan that tends to i
        kind(f, args...; kw...) = try gruntz_limit(f, args...; kw...); nothing catch err; err.kind end
        @test kind(:(cosint(x)), :x, 0; dir = :-) === :complex_infinity
        @test kind(:(x^(-sqrt(2))), :x, 0; dir = :-) === :complex_infinity
        @test kind(:(acosh(-x)), :x) === :complex_infinity
        @test D == Dict("GruntzLimit.CaseCondition[M < -1]" => :((2 + 2M) ^ -1),
                        "GruntzLimit.CaseCondition[M > -1]" => Inf)
        # (M1 + M2)^2 = 0 is solved as M1 = -M2
        cs = gruntz_cases(d, :k, 0; signs = Dict(:C => :positive, :a => :positive))
        @test any(c -> string(c.first) == "GruntzLimit.CaseCondition[2 * M1 * M2 + M1 ^ 2 + M2 ^ 2 == 0, M2 != 0]" &&
                       c.second == Inf, cs)
        @test length(cs) == 5          # not M1 + M2 < 0 with 1/M1 + 1/M2 = 0
        # with no signs, in seconds: C (M1 + M2) a² = 0 is split on C, then a = 0 solved
        cs = gruntz_cases(d, :k, 0)
        @test length(cs) == 14
        @test count(c -> c.second isa Expr, cs) == 1
        # an even power of a parameter of undecided sign under a root: |a|, not a (a real
        # of unknown sign, not a positive one)
        @test string(gruntz_limit(:(sqrt(a^2) + x), :x, 0)) == "abs(a)"
        @test string(gruntz_limit(:((a^2)^(3//2) + x), :x, 0)) == "abs(a) ^ 3"
        @test string(gruntz_limit(:(sqrt(4*a^2) + x), :x, 0)) == "2 * abs(a)"
        @test string(gruntz_limit(:(sqrt(a^2*x^2)/x), :x, 0; dir = :+)) == "abs(a)"
        @test string(gruntz_limit(:((a^4)^(1//2) + x), :x, 0)) == "a ^ 2"        # even: no abs
        @test string(gruntz_limit(:(cbrt(a^2) + x), :x, 0)) == "a ^ 2//3"         # real root: no abs
        @test occursin("abs(a)", string(gruntz_limit(:((a^2)^(1//6) + x), :x, 0)))
        @test gruntz_limit(:(sqrt(a^2) + x), :x, 0; signs = Dict(:a => :positive)) == :a
        @test string(gruntz_limit(:(sqrt(a^2) + x), :x, 0; signs = Dict(:a => :negative))) == string(:(-1a))
    end

    @testset "rational literals" begin
        @test gruntz_limit(:(x^(5//7)/x), :x) == 0
        @test gruntz_limit(:(sin(x)/x + 1//3), :x, 0) == 4//3
        @test gruntz_limit(:(exp(exp(5//2*x^(-5//7) + 21//8*x^(6//11) + 2*x^(-8) + 54//17*x^(49//45)))^8 /
                             log(log(-log(4//3*x^(-5//14))))^(7//6)), :x) == Inf
    end

    @testset "custom build" begin
        # calling the operations instead evaluates constant answers
        callop = (op, args...) -> op(args...)
        @test gruntz_limit(:((1 + 1/x)^x), :x; build = callop) ≈ exp(1)
        @test gruntz_limit(:(atan(x)), :x; build = callop) ≈ π/2
    end

    @testset "negative arguments that are positive where the limit is taken" begin
        # -x > 0 for x -> 0⁻ and x -> -Inf: the domain check waits for the substitution
        @test gruntz_limit(:(x*log(-x)), :x, 0; dir = :-) == 0
        @test gruntz_limit(:(log(-x)), :x, 0; dir = :-) == -Inf
        @test gruntz_limit(:(sqrt(-x)), :x, 0; dir = :-) == 0
        @test gruntz_limit(:((-x)^(1//3)*x), :x, 0; dir = :-) == 0
        @test gruntz_limit(:(log(-x)/x), :x, -Inf) == 0
        @test gruntz_limit(:(sqrt(-x)/x), :x, -Inf) == 0
        # where the argument is negative, the principal value: infinite ones in a complex
        # direction are errors
        @test_throws GruntzError gruntz_limit(:(log(-x)), :x)
        @test_throws GruntzError gruntz_limit(:(sqrt(-x)), :x)
        @test_throws GruntzError gruntz_limit(:(log(-x)), :x, 0)
        @test_throws GruntzError gruntz_limit(:(log(-x)), :x, 0; dir = :both)
        @test eval(gruntz_limit(:(x*log(-x)), :x, 1; dir = :-)) ≈ π*im
        @test_throws GruntzError gruntz_limit(:(log(-2)*x), :x)
    end

    @testset "errors" begin
        @test_throws GruntzError gruntz_limit(:(sin(x)), :x)
        @test_throws GruntzError gruntz_limit(:(sin(1/x)), :x, 0)
        @test_throws GruntzError gruntz_limit(:(zeta(x)), :x)
        @test_throws GruntzError gruntz_limit(:(log(x)), :x, 0; dir = :-)   # -oo + iπ
        @test_throws GruntzError gruntz_limit(:(sqrt(-1 - x^2)), :x)
        @test_throws GruntzError gruntz_limit(:(1/x), :x, 0; dir = :sideways)
    end
end
