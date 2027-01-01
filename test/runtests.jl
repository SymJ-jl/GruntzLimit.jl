using GruntzLimit
using Test
using SpecialFunctions: erf, erfc
import PolyLog, LambertW, HypergeometricFunctions, SpecialFunctions

include("test_Expr.jl")
include("test_SymEngine.jl")
include("test_SymbolicUtils.jl")
include("test_SimpleExpressions.jl")
include("test_unknown.jl")
include("test_frontend.jl")
include("test_numval.jl")
include("test_bounds.jl")
include("test_threads.jl")
