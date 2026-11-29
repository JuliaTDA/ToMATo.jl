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
    result = _proximity_radius_graph(X, ϵ, build_grid) do graph, order, margin, grid
        return graph, _radius_knn_density(X, graph, order, Int(min(n, k)), dist_euclidean, margin, grid, ϵ)
    end
    result === nothing || return result
    return _proximity_ball_graph(X, ϵ, n, 0, 3), knn_density(X; k)
end

function _radius_knn_density(X, graph, order, k, metric, margin, grid=nothing, radius=0.0)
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
    if grid !== nothing && n >= 16_384 && 0 < length(missing) <= n ÷ 16
        _complete_grid_densities!(densities, grid, required, metric, radius, margin)
        filter!(v -> iszero(densities[v]), missing)
    end
    if !isempty(missing)
        distances = distance_to_measure(X[missing], X; k, d=metric, backend=:indexed)
        densities[missing] = 1.0 ./ (distances .+ 1e-10)
    end
    return densities
end

function _grid_density_distances!(distances, grid, point, position, metric, radius, margin)
    empty!(distances)
    (; linear, offsets, points, origin, inverse_width) = grid
    shape = size(linear)
    # Include cells intersecting the search box, with room for rounding in
    # both the point-to-cell calculation and the distance comparison.
    reach = radius + 8 * margin
    relative = point .- origin
    lower = CartesianIndex(ntuple(d -> max(1, 1 + floor(Int,
        (relative[d] - reach) * inverse_width)), length(shape)))
    upper = CartesianIndex(ntuple(d -> min(shape[d], 1 + floor(Int,
        (relative[d] + reach) * inverse_width)), length(shape)))
    @inbounds for cell in lower:upper
        i = linear[cell]
        for j in offsets[i]:(offsets[i + 1] - 1)
            position == j && continue
            distance = MetricSpaces._dtm_neighbor_distance(metric, point, points[j])
            distance <= radius && push!(distances, distance)
        end
    end
    return length(distances)
end

function _complete_grid_densities!(densities, grid, required, metric, radius, margin)
    (; ids, points) = grid
    distances = Float64[]
    @inbounds for position in eachindex(ids)
        v = ids[position]
        iszero(densities[v]) || continue
        for bound in (1.5 * radius, 2.5 * radius)
            count = _grid_density_distances!(distances, grid, points[position], position,
                                             metric, bound, margin)
            count >= required || continue
            distance = _radius_kth_distance!(distances, count, required)
            distance < bound - margin || continue
            densities[v] = _radius_density_at_rank(distances, count, distance, margin)
            break
        end
        # A remaining query needs the tree anyway. Leave the other misses
        # to that same search and keep the ranks already certified here.
        iszero(densities[v]) && return nothing
    end
    return nothing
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
