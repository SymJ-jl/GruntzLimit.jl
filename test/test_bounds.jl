# Signs of constants are decided by certified bounds where they can be: a positive
# constant below 1e-60 was taken as zero by its numerical value
@testset "certified signs of constants" begin
    @test gruntz_limit(:(x * log(1 + exp(-200))), :x, Inf) == Inf
    @test gruntz_limit(:(log(1 + exp(-200)) / x), :x, 0; dir = :+) == Inf
    @test gruntz_limit(:(x * (exp(-150) - exp(-151) - exp(-152))), :x, Inf) == Inf
    @test gruntz_limit(:(-x * log(1 + exp(-200))), :x, Inf) == -Inf
    # a zero the simplifier does not recognise: the bounds cannot decide it, and its
    # numerical value is still taken as zero
    @test gruntz_limit(:(x * (atan(1 // 2) + atan(1 // 3) - π / 4)), :x, Inf) == 0
    @test gruntz_limit(:(x * (sin(π / 7)^2 + cos(π / 7)^2 - 1)), :x, Inf) == 0
    # functions without bounds here fall back to their numerical values
    @test gruntz_limit(:(x * (gamma(1 // 3) - 2)), :x, Inf) == Inf
end
