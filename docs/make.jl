using Documenter
using ToMATo

DocMeta.setdocmeta!(ToMATo, :DocTestSetup, :(using ToMATo); recursive = true)

include("site.jl")

repo = "github.com/JuliaTDA/ToMATo.jl"
branch = "main"
publish = get(ENV, "JULIATDA_DOCS_DEPLOY", "false") == "true"
previews = false
format = julia_tda_format(repo, branch, "Find density peaks, track where populations merge and compare prominence cuts on the same graph."; publish, previews)

makedocs(;
    root=@__DIR__,
    modules = [ToMATo],
    sitename = "ToMATo.jl",
    authors = "G. Vituri and contributors",
    doctest = false,
    checkdocs = :none,
    warnonly = [:cross_references, :docs_block],
    format,
    pages = [
        "Home" => "index.md",
        "Explore prominence cuts" => "prominence_terrain.md",
        "Worked tutorial" => "tutorial.md",
        "Parameters and interpretation" => "parameters.md",
        "API reference" => "api.md",
    ],
)

build = joinpath(@__DIR__, "build")
finish_julia_tda_docs(build)

if format.deploy_decision.all_ok
    DocumenterVitepress.deploydocs(; root=@__DIR__, repo, target=build, devbranch=branch, push_preview=previews)
end
