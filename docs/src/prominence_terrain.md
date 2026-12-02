# Which peaks survive a prominence cut?

A density surface can have three local peaks even when its valleys support a
coarser partition. Follow the weakest peak from a separate basin to part of a
larger one. Then scan the threshold without rebuilding the graph.

![A synthetic density terrain with three peaks, a curve of cluster count versus threshold, and two partitions on the same coordinates. At threshold 0.05 all three peaks have their own basins. At 0.20 the small central basin joins the left basin.](assets/prominence-terrain.png)

## Keep the graph and density fixed

The [Julia script](https://github.com/JuliaTDA/ToMATo.jl/blob/main/docs/src/assets/prominence-terrain.jl) samples a smooth sum of three
bumps on a grid. To run the examples locally, download it and call
`include("prominence-terrain.jl")` from the directory containing it. Treat the
values as supplied density scores. The graph uses
radius 0.15 with fallback and truncation disabled, so only nearby grid points
can connect. The preparation stores the basins and their contacts for repeated
cuts.

```@example terrain
using ToMATo
Base.include(@__MODULE__, joinpath(pkgdir(ToMATo), "docs", "src", "assets", "prominence-terrain.jl")) # hide

(; X, densities) = prominence_terrain()
graph = proximity_graph(X, 0.15; min_k_ball=0, max_k_ball=length(X))
prepared = prepare_tomato(graph, densities)

# Permit every eligible merge to inspect the saddle heights.
_, mode_records = tomato(prepared)
prominences = sort([
    birth - death for (birth, death) in values(mode_records) if isfinite(death)
])
prominences
```

The shorter saddle drop is approximately 0.098 and the larger one is
approximately 0.670. The peak that survives the unrestricted run has death
`Inf`; that entry records an unmerged mode and is omitted from the list of
finite drops. The dashed guides in the figure mark the two finite values.

## Sweep the threshold with one label buffer

Use [`tomato_labels`](@ref) for labels alone and
[`tomato_labels!`](@ref) to overwrite a buffer as you explore. Make a copy if
you need to keep a particular partition.

```@example terrain
cuts = (0.05, 0.20, 0.75)
buffer = tomato_labels(prepared, first(cuts))
cluster_counts = map(cuts) do τ
    tomato_labels!(buffer, prepared, τ)
    @assert buffer == first(tomato(X, graph, densities, τ))
    length(unique(buffer))
end

@assert cluster_counts == (3, 2, 1)
(; cuts, cluster_counts)
```

At 0.05 all three basins survive. At 0.20 the weak central peak merges and the
two main peaks survive. At 0.75 only the tallest mode remains. The plotted
colors follow the peak point IDs so a change of label number does not look like
a change of membership.

The threshold has the same units as the density scores. Change the score
function, its scale, or the graph and you will need to inspect new saddles.
For example, with Euclidean k-nearest-neighbor density, prepare directly from
the point cloud with `prepare_tomato(X, radius; k=10)`. That convenience path
uses an uncapped radius graph, as this example does, and computes its own
density values.

To reproduce the figure, add `CairoMakie` to an environment with
`ToMATo` and `MetricSpaces`, then run
`julia --project=/path/to/environment prominence-terrain.jl`. The PNG is
written next to the script. See [parameters and interpretation](parameters.md)
for strict cutoffs, disconnected graphs, and equal-density plateaus.
