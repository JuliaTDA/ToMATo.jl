```@raw html
---
layout: home
title: "ToMATo.jl"
description: "Find density peaks, track where populations merge and compare prominence cuts on the same graph."
landing: {"heading": "Cluster by density prominence", "summary": "Find density peaks, track where populations merge and compare prominence cuts on the same graph.", "actions": [{"text": "Start the guide", "link": "/tutorial.html"}, {"text": "API reference", "link": "/api.html"}], "figure": {"text": "Explore the density terrain", "link": "/prominence_terrain.html", "alt": "A terrain with three density peaks and two different choices of prominence cut."}, "guides": [{"text": "Five-point saddle", "link": "/tutorial.html", "detail": "Follow a single merge on a small graph."}, {"text": "Parameters and interpretation", "link": "/parameters.html", "detail": "Choose graph radius, density and prominence cutoffs."}, {"text": "API reference", "link": "/api.html", "detail": "Look up prepared graphs, cluster labels and plotting inputs."}]}
---
```

Imagine two hills connected by a saddle. As a water level moves down from the summits, each hill first appears as its own island. When the water reaches the saddle, the islands meet. ToMATo uses this picture to cluster data: hills are density peaks, a proximity graph supplies connections, and the height of a peak above its merge saddle measures its prominence.

`ToMATo.jl` implements this density-based workflow for [JuliaTDA](https://github.com/JuliaTDA). You can compute a radius graph and densities together or supply either input yourself.


[Explore the density terrain](prominence_terrain.md) to see which basins merge
and how to scan several thresholds on one prepared graph.

| Step | Function | Output |
| :--- | :--- | :--- |
| Estimate local density | [`knn_density`](@ref) | One numeric value per point |
| Decide which points can meet | [`proximity_graph`](@ref) | An undirected graph on point IDs |
| Share a radius search with density estimation | [`proximity_graph_and_density`](@ref) | An uncapped radius graph and Euclidean k-nearest-neighbor densities |
| Merge modes below a prominence threshold | [`tomato`](@ref) | Point labels and a peak birth/death dictionary |
| Reuse the same graph across many thresholds | [`prepare_tomato`](@ref) | Prepared basins and saddle contacts |

Work through the [five-point saddle](tutorial.md) to understand an individual merge. Use [parameters and interpretation](parameters.md) to diagnose graph and density choices. The [API reference](api.md) retains source docstrings; the guides clarify implementation details that matter when interpreting results.

## Installation

Use Julia 1.9 or later. The ecosystem packages are currently unregistered, so develop both in one resolution:

```julia
using Pkg
Pkg.activate("tomato-example"; shared=false)
Pkg.develop([
    PackageSpec(url="https://github.com/JuliaTDA/MetricSpaces.jl"),
    PackageSpec(url="https://github.com/JuliaTDA/ToMATo.jl"),
])
```

For local sibling checkouts, use `PackageSpec(path="../MetricSpaces.jl")` and `PackageSpec(path="../ToMATo.jl")` instead; paths are relative to the Julia working directory. Dataset generators require an explicit import such as `using MetricSpaces.Datasets: two_clusters`.

## What the threshold means

For an eligible merge at density `d`, the shorter peak with density `b` merges when `b - d < τ`. **Increasing `τ` permits more merging.** The default `τ=Inf` merges every eligible finite-density mode; it does not keep every peak as a separate cluster. With distinct densities, disconnected graph components cannot merge with each other even at this default.

The dictionary returned from an `Inf` run records the births of detected peaks and the saddle heights of eligible merges. This makes it useful for exploring a finite threshold. A visible gap in finite prominences can suggest a choice; examine it alongside geometry and connectivity rather than treating it as a guarantee of a unique correct cluster count.

Equal-density plateaus can retain several modes even with `τ=Inf`. See [parameters and interpretation](parameters.md#Plateaus-and-other-edge-cases) for the tie rules.

## Build these docs

Clone `MetricSpaces.jl` beside this repository, then run from the ToMATo repository root:

```bash
julia --project=docs docs/setup.jl
julia --project=docs docs/make.jl
```

Setup resolves local sources and instantiates the dedicated docs environment. The build executes tutorial `@example` blocks and writes `docs/build/index.html`. Deployment is disabled unless `JULIATDA_DOCS_DEPLOY=true` is set explicitly.

## Reference

F. Chazal, L. J. Guibas, S. Y. Oudot & P. Skraba (2013), *Persistence-based clustering in Riemannian manifolds*, Journal of the ACM 60(6), 41. [DOI](https://doi.org/10.1145/2535927).

See [MetricSpaces.jl](https://github.com/JuliaTDA/MetricSpaces.jl) for geometry, [TDAplots.jl](https://github.com/JuliaTDA/TDAplots.jl) for figures, and [JuliaTDA.jl](https://github.com/JuliaTDA/JuliaTDA.jl) for the umbrella package.
