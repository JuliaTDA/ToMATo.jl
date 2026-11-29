"""
    knn_density(X::MetricSpace; k=10, d=dist_euclidean)

Estimate a density score at each point as the inverse of the distance to the
k-th nearest sample, with a `1e-10` stabilizer. The query point itself counts
among the `k` samples: for distinct points, `k=2` reaches the nearest other point,
whereas `k=1` gives approximately `1e10` everywhere. Higher scores correspond
to smaller local neighbour distances; they are not normalized probabilities.

This is a simple density estimator useful for ToMATo clustering. For each point,
the k-nearest-neighbor distance is computed via `distance_to_measure`, and the
density is returned as the reciprocal.

Use `ToMATo.knn_density` explicitly when MetricSpaces is also loaded, since
that package exports a different function with the same name. The distance
argument changes the density estimate, not the metric used by `proximity_graph`.
"""
function knn_density(X::MetricSpace; k::Integer=10, d=dist_euclidean)
    dtm = distance_to_measure(X, X; d=d, k=k, summary_function=maximum)
    return 1.0 ./ (dtm .+ 1e-10)
end

"""
    proximity_graph_and_density(X::EuclideanSpace, ϵ; k::Integer=10)

Return the undirected radius graph and Euclidean k-nearest-neighbor
densities for `X`. The graph uses the same radius, no neighbor cap and no
k-nearest-neighbor fallback. The density includes the query point among the
`k` neighbors, as in [`knn_density`](@ref).

The computation can reuse the radius neighbors when they include enough
points to determine the density. Samples with fewer neighbors or a
numerically ambiguous k-th distance use an exact nearest-neighbor query.
Pass the resulting graph and densities to
[`tomato`](@ref).
"""
function proximity_graph_and_density(X::EuclideanSpace, ϵ; k::Integer=10)
    return _proximity_graph_and_density(X, ϵ, k, _proximity_grid_graph)
end

function _proximity_graph_and_density(X, ϵ, k, build_grid::B) where {B}
    @assert k > 0 "k must be a positive integer"
    n = length(X)
    result = _proximity_radius_graph(X, ϵ, build_grid) do graph, order, margin
        return graph, _radius_knn_density(X, graph, order, Int(min(n, k)), dist_euclidean, margin)
    end
    result === nothing || return result
    return _proximity_ball_graph(X, ϵ, n, 0, 3), knn_density(X; k)
end

function _radius_knn_density(X, graph, order, k, metric, margin)
    @static if !isdefined(MetricSpaces, :_dtm_neighbor_distances!)
        return knn_density(X; k, d=metric)
    end
    n = length(X)
    metric == Euclidean() || return knn_density(X; k, d=metric)
    k == 1 && return fill(1.0 / 1e-10, n)
    k <= 64 || return knn_density(X; k)
    required = k - 1
    2 * ne(graph) >= n * required || return knn_density(X; k)

    densities = Vector{Float64}(undef, n)
    jobs = min(nthreads(), n)
    if jobs == 1
        _radius_density_batch!(densities, X, graph, order, 1:n, required, metric, margin)
    else
        @threads for job in 1:jobs
            first = div((job - 1) * n, jobs) + 1
            last = div(job * n, jobs)
            _radius_density_batch!(densities, X, graph, order, first:last, required, metric, margin)
        end
    end
    missing = findall(iszero, densities)
    if !isempty(missing)
        distances = distance_to_measure(X[missing], X; k, d=metric, backend=:indexed)
        densities[missing] = 1.0 ./ (distances .+ 1e-10)
    end
    return densities
end

function _radius_density_batch!(densities, X, graph, order, indices, required, metric, margin)
    distances = Vector{Float64}(undef, required)
    @inbounds for i in indices
        v = order[i]
        adjacent = neighbors(graph, v)
        degree = length(adjacent)
        if degree < required
            densities[v] = 0.0
            continue
        end
        point = X[v]
        degree > length(distances) && resize!(distances, degree)
        MetricSpaces._dtm_neighbor_distances!(distances, point, X, adjacent, metric)
        distance = _radius_kth_distance!(distances, degree, required)
        densities[v] = _radius_density_at_rank(distances, degree, distance, margin)
    end
    return nothing
end

function _radius_density_at_rank(distances, count, distance, margin)
    # A near tie can be ordered differently by the tree's squared distances
    # and the public metric. Preserve the tree's choice in that case.
    @inbounds for j in 1:count
        other = distances[j]
        other == distance && continue
        abs(other - distance) <= margin && return 0.0
    end
    return 1.0 / (distance + 1e-10)
end

function _radius_kth_distance!(distances, count, k)
    lo, hi = 1, count
    @inbounds while lo < hi
        pivot = distances[(lo + hi) ÷ 2]
        i, j = lo, hi
        while i <= j
            while distances[i] < pivot
                i += 1
            end
            while distances[j] > pivot
                j -= 1
            end
            if i <= j
                distances[i], distances[j] = distances[j], distances[i]
                i += 1
                j -= 1
            end
        end
        if k <= j
            hi = j
        elseif i <= k
            lo = i
        else
            break
        end
    end
    return @inbounds distances[k]
end
