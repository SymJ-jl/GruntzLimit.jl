using Documenter, MaterialDocs
using GruntzLimit
using Latexify, SymEngine, SymbolicUtils

# show symbolic answers in the examples as typeset math
Base.show(io::IO, ::MIME"text/latex", ex::SymEngine.Basic) = print(io, latexify(string(ex); mult_symbol = ""))
Base.show(io::IO, ::MIME"text/latex", ex::SymbolicUtils.BasicSymbolic) = print(io, latexify(string(ex); mult_symbol = ""))
Base.show(io::IO, ::MIME"text/latex", ex::Expr) = print(io, latexify(ex; mult_symbol = ""))

DocMeta.setdocmeta!(GruntzLimit, :DocTestSetup, :(using GruntzLimit); recursive = true)

makedocs(
    sitename = "GruntzLimit.jl",
    modules = [GruntzLimit],
    checkdocs = :exports,
    format = Material3(theme = :default, dark_mode = :toggle, prettyurls = get(ENV, "CI", nothing) == "true", edit_link = "main"),
    pages = [
        "Home" => "index.md",
        "Usage" => "usage.md",
        "How it works" => "algorithm.md",
        "Reference" => "reference.md",
    ],
)

deploydocs(repo = "github.com/SymJ-jl/GruntzLimit.jl.git", devbranch = "main", push_preview = true)
