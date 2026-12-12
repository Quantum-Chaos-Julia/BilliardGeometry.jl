using Documenter
using BilliardGeometry

DocMeta.setdocmeta!(BilliardGeometry, :DocTestSetup, :(using BilliardGeometry); recursive = true)

makedocs(
    sitename = "BilliardGeometry.jl",
    modules = [BilliardGeometry],
    pages = [
        "Home" => "index.md",
        "Manual" => [
            "Curves" => "manual/curves.md",
            "Domains" => "manual/domains.md",
            "Composite domains" => "manual/composite.md",
            "Holes and multiply connected domains" => "manual/holes.md",
            "Barriers" => "manual/barriers.md",
            "Symmetries" => "manual/symmetries.md",
            "Boundary quadrature" => "manual/quadrature.md",
            "Poincaré–Birkhoff coordinates" => "manual/poincarebirkhoff.md",
            "Creating new billiards" => "manual/new_billiards.md",
        ],
        "Billiard catalogue" => "catalogue.md",
        "API" => "api.md",
    ],
    format = Documenter.HTML(
        prettyurls = get(ENV, "CI", nothing) == "true",
        size_threshold = 1_000_000,
        size_threshold_warn = 500_000,
    ),
    warnonly = [:missing_docs, :cross_references],
)

deploydocs(
    repo = "github.com/Quantum-Chaos-Julia/BilliardGeometry.jl.git",
    push_preview = true,
)
