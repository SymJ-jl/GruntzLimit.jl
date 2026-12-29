# unknown functions: u and v of one argument, g of two, with derivatives written
# D(u, k, x) and D(g, i, j, x, y)
@testset "unknown functions" begin
    ary = Dict(:u => 1, :v => 1, :g => 2)
    function split(t)
        t isa Expr && t.head === :call || return nothing
        f, args = t.args[1], t.args[2:end]
        haskey(ary, f) && return f, args, zeros(Int, length(args))
        f === :D || return nothing
        n = ary[args[1]]
        args[1], args[n+2:end], Int[args[2:n+1]...]
    end
    derivative(f, args, orders) = all(iszero, orders) ? Expr(:call, f, args...) :
                                  Expr(:call, :D, f, orders..., args...)
    functions = GruntzLimit.UnknownFunctions(split, derivative)
    L(f; kw...) = gruntz_limit(f, :h, 0; dir = :both, functions, kw...)

    @test L(:((u(c + h) - u(c)) / h)) == :(D(u, 1, c))
    @test L(:((u(c + h) - u(c - h)) / (2h))) == :(D(u, 1, c))
    @test L(:((u(c + h) - 2u(c) + u(c - h)) / h^2)) == :(D(u, 2, c))
    @test L(:((D(u, 1, c + h) - D(u, 1, c)) / h)) == :(D(u, 2, c))
    @test L(:((u(c + h) - u(c) - h * D(u, 1, c)) / h^2)) == :($(1 // 2) * D(u, 2, c))
    @test L(:((g(x + h, y) - g(x, y)) / h)) == :(D(g, 1, 0, x, y))
    @test L(:((g(x + h, y + h) - g(x + h, y) - g(x, y + h) + g(x, y)) / h^2)) == :(D(g, 1, 1, x, y))
    @test L(:((u(v(c + h)) - u(v(c))) / h)) == :(D(u, 1, v(c)) * D(v, 1, c))
    @test L(:(u(c + h) - u(c))) == 0
    @test gruntz_limit(:(x * (u(1 / x) - u(0))), :x; functions) == :(D(u, 1, 0))
    @test gruntz_limit(:(u(1 / log(x))), :x; functions) == :(u(0))
    # signs of values, and cases
    @test L(:(u(h) / h); signs = [:(u(0)) => :zero]) == :(D(u, 1, 0))
    @test_throws GruntzError L(:((u(c + h) - u(c)) / h^2))
    cs = gruntz_cases(:((u(c + h) - u(c)) / h^2), :h, 0; functions)
    @test last.(cs) == [-Inf, :($(1 // 2) * D(u, 2, c)), Inf]
    @test cs(:(D(u, 1, c)) => 2) == Inf
    # nothing is known at infinity, or without `functions`
    @test_throws GruntzError gruntz_limit(:(u(x)), :x; functions)
    @test_throws GruntzError L(:(u(1 / h)))
    @test_throws GruntzError gruntz_limit(:((u(c + h) - u(c)) / h), :h, 0)
end
