# A parameter's numeric conversion is tried once per limit: the host's conversion of a
# symbol can be slow, and fails by an exception (it was tried at every sign test)
struct CountingParam
    name::Symbol
end
Base.show(io::IO, p::CountingParam) = print(io, p.name)
const NCONV = Ref(0)
Base.BigFloat(p::CountingParam) = (NCONV[] += 1; throw(ArgumentError("$(p.name) has no value")))
Base.Float64(p::CountingParam) = throw(ArgumentError("$(p.name) has no value"))

@testset "numeric values memoized" begin
    a, b = CountingParam(:a), CountingParam(:b)
    NCONV[] = 0
    L = gruntz_limit(:(($a^x - $b^x) / x), :x, 0)
    @test string(L) == "log(a) + -1 * log(b)"
    @test NCONV[] <= 2                     # 66 before
    NCONV[] = 0
    L = gruntz_limit(:(x * ($a^(1 / x) - 1)), :x, Inf)
    @test string(L) == "log(a)"
    @test NCONV[] <= 1                     # 33 before
    NCONV[] = 0
    L = gruntz_limit(:((x^x - $a^$a) / (x - $a)), :x, a)
    @test string(L) == "exp(a * log(a)) + exp(a * log(a)) * log(a)"
    @test NCONV[] <= 1                     # 50 before
    # a constant leaf still evaluates
    @test string(gruntz_limit(:((π^x - 1) / x), :x, 0)) == "log(π)"
end
