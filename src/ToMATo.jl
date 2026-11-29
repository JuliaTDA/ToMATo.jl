module ToMATo

using MetricSpaces
using Distances
using NearestNeighbors
using Base.Threads
using Graphs
using ProgressMeter

include("density.jl")
export knn_density, proximity_graph_and_density

include("graph.jl")
export proximity_graph

include("tomato algorithm.jl")
export tomato

include("prepared.jl")
export prepare_tomato, tomato_labels, tomato_labels!

# Cache the common single-cut and repeated-cut entry points for 2D and 3D
# Float64 clouds. The cutoff and density values remain runtime arguments.
for dimension in (2, 3)
    space = EuclideanSpace{dimension,Float64}
    precompile(proximity_graph_and_density, (space, Float64))
    precompile(prepare_tomato, (space, Float64))
    precompile(tomato, (space, Graph{Int}, Vector{Float64}, Float64))
end
precompile(tomato_labels, (PreparedTomato{Int32,Float64}, Float64))
precompile(tomato, (PreparedTomato{Int32,Float64}, Float64))

end # module ToMATo
