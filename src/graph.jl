"""
    proximity_graph(X::EuclideanSpace, ϵ; max_k_ball=5, min_k_ball=1, k_nn=3)

Calculate the proximity graph of a metric space `X` and return a graph.

For each point, queries a Euclidean ϵ-ball including self. If the list has fewer
than `min_k_ball + 1` entries, queries `k_nn + 1` nearest samples instead. This
fallback can introduce edges longer than ϵ; it requires `k_nn < length(X)`.

The sorted neighbour list is truncated to `max_k_ball` entries before removing
self. The graph is undirected and unions all retained edges, so final vertex
degree can exceed this cap. Set `min_k_ball=0` and `max_k_ball=length(X)` for a
radius graph without fallback or truncation. Returns a `Graphs.SimpleGraph`.
"""
function proximity_graph(X::EuclideanSpace, ϵ; max_k_ball=5, min_k_ball=1, k_nn=3)
    n = length(X)
    if iszero(min_k_ball) && max_k_ball >= n
        graph = _proximity_radius_graph(X, ϵ)
        isnothing(graph) || return graph
    end
    bt = BallTree(X)

    jobs = min(nthreads(), max(1, n))
    edges = Vector{Vector{NTuple{2,Int}}}(undef, jobs)
    if jobs == 1
        edges[1] = _proximity_edges(X, bt, ϵ, 1:n, max_k_ball, min_k_ball, k_nn)
    else
        @threads for job in 1:jobs
            first = div((job - 1) * n, jobs) + 1
            last = div(job * n, jobs)
            edges[job] = _proximity_edges(X, bt, ϵ, first:last, max_k_ball, min_k_ball, k_nn)
        end
    end
    return _proximity_adjacency(n, edges)
end

_proximity_radius_graph(X, radius) = nothing

@static if isdefined(NearestNeighbors, :inrange_pairs)
    function _proximity_radius_graph(X::EuclideanSpace{D,Float64}, radius::Float64) where {D}
        n = length(X)
        1 <= D <= 4 && n >= 1024 || return nothing
        upper = sqrt(floatmax(Float64)) / 16
        sqrt(floatmin(Float64) / eps(Float64)) <= radius <= upper || return nothing
        scale = maximum(point -> maximum(abs, point), X)
        scale <= upper || return nothing

        # Allow for roundoff in the BallTree's enclosing spheres and the KD
        # boxes. Verify that no edge is close enough to the cutoff to need the
        # original per-vertex queries.
        levels = Sys.WORD_SIZE - leading_zeros(n)
        margin = 32 * levels * eps(Float64) * max(radius, scale)
        margin < radius / 16 || return nothing
        pairs = inrange_pairs(KDTree(X), radius + margin)
        interior = abs2(radius - margin)
        @inbounds for (v, w) in pairs
            SqEuclidean()(X[v], X[w]) < interior || return nothing
        end
        return _proximity_adjacency(n, (pairs,), true)
    end
end

function _proximity_edges(X, tree, radius, vertices, max_k_ball, min_k_ball, k_nn)
    edges = NTuple{2,Int}[]
    buffer = Int[]
    for v in vertices
        point = X[v]
        @static if isdefined(NearestNeighbors, :inrange!)
            close_ones = inrange!(empty!(buffer), tree, point, radius)
        else
            close_ones = inrange(tree, point, radius)
        end
        if length(close_ones) < min_k_ball + 1
            close_ones, _ = knn(tree, point, k_nn + 1, true, x -> false)
        elseif length(close_ones) > max_k_ball
            # The radius cap keeps the smallest vertex IDs.
            if max_k_ball isa Int && 0 < max_k_ball < length(close_ones) ÷ 2 &&
                    length(close_ones) > 64
                partialsort!(close_ones, 1:max_k_ball)
            else
                sort!(close_ones)
            end
        end

        retained = length(close_ones) > max_k_ball ? view(close_ones, 1:max_k_ball) : close_ones
        for w in retained
            v == w || push!(edges, (v, w))
        end
    end
    return edges
end

function _proximity_adjacency(n, edges, distinct::Bool=false)
    degree = zeros(Int, n)
    for batch in edges, (v, w) in batch
        @inbounds degree[v] += 1
        @inbounds degree[w] += 1
    end
    adjacency = [Vector{Int}(undef, d) for d in degree]
    for batch in edges, (v, w) in batch
        @inbounds begin
            adjacency[v][degree[v]] = w
            adjacency[w][degree[w]] = v
            degree[v] -= 1
            degree[w] -= 1
        end
    end
    entries = 0
    for list in adjacency
        isempty(list) && continue
        sort!(list)
        if distinct
            entries += length(list)
            continue
        end
        # Both search directions can emit the same undirected edge.
        kept = 1
        @inbounds for i in 2:length(list)
            if list[i] != list[kept]
                kept += 1
                list[kept] = list[i]
            end
        end
        resize!(list, kept)
        entries += kept
    end
    return Graph(entries ÷ 2, adjacency)
end
