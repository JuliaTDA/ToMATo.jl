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
    return _proximity_ball_graph(X, ϵ, max_k_ball, min_k_ball, k_nn)
end

function _proximity_ball_graph(X, ϵ, max_k_ball, min_k_ball, k_nn)
    n = length(X)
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

_proximity_radius_graph(X, radius) = _proximity_radius_graph((graph, order, margin, grid) -> graph, X, radius)
_proximity_radius_graph(f, X, radius) = _proximity_radius_graph(f, X, radius, _proximity_grid_graph)
_proximity_radius_graph(f, X, radius, build_grid) = nothing

function _proximity_radius_graph(f::F, X::EuclideanSpace{D,Float64}, radius::Float64,
                                 build_grid::B) where {F,D,B}
    n = length(X)
    1 <= D <= 4 && n >= 1024 || return nothing
    upper = sqrt(floatmax(Float64)) / 16
    sqrt(floatmin(Float64) / eps(Float64)) <= radius <= upper || return nothing
    scale = maximum(point -> maximum(abs, point), X)
    scale <= upper || return nothing

    # Retain the original point queries for pairs close to the cutoff, where
    # roundoff in enclosing spheres or axis-aligned boxes can affect inclusion.
    levels = Sys.WORD_SIZE - leading_zeros(n)
    margin = 32 * levels * eps(Float64) * max(radius, scale)
    margin < radius / 16 || return nothing
    interior = abs2(radius - margin)
    if D == 2 || D == 3
        # The extra margin covers rounding when assigning points to cells.
        grid = _proximity_grid(X, radius + 2 * margin)
        if grid !== nothing
            graph = build_grid(n, grid, interior, abs2(radius + margin))
            isnothing(graph) && return nothing
            return f(graph, grid.ids, margin, grid)
        end
    end
    @static if isdefined(NearestNeighbors, :inrange_pairs)
        pairs = inrange_pairs(KDTree(X), radius + margin)
        @inbounds for (v, w) in pairs
            SqEuclidean()(X[v], X[w]) < interior || return nothing
        end
        graph = _proximity_adjacency(n, (pairs,), true)
        return f(graph, Base.OneTo(n), margin, nothing)
    end
    return nothing
end

function _proximity_grid(X, cell_width)
    lo = first(X)
    hi = lo
    @inbounds for point in X
        lo = min.(lo, point)
        hi = max.(hi, point)
    end
    inverse_width = inv(cell_width)
    widths = (hi .- lo) .* inverse_width
    # Keep the dense index linear in the number of points even for sparse
    # clouds with widely separated components.
    budget = 4 * length(X)
    all(width -> width < budget, widths) || return nothing
    shape = floor.(Int, Tuple(widths)) .+ 1
    cells = 1
    for dimension in shape
        dimension <= budget ÷ cells || return nothing
        cells *= dimension
    end
    linear = LinearIndices(shape)
    origin = lo
    cell_id(point) = @inbounds linear[Tuple(floor.(Int, (point .- origin) .* inverse_width) .+ 1)...]
    offsets = zeros(Int, cells + 1)
    offsets[1] = 1
    @inbounds for point in X
        offsets[cell_id(point) + 1] += 1
    end
    cumsum!(offsets, offsets)
    next = copy(offsets)
    ids = Vector{Int}(undef, length(X))
    points = similar(X)
    @inbounds for (i, point) in pairs(X)
        cell = cell_id(point)
        position = next[cell]
        ids[position] = i
        points[position] = point
        next[cell] += 1
    end
    return (; linear, offsets, ids, points, origin, inverse_width)
end

function _visit_proximity_pairs!(visit::F, grid, interior, exterior) where {F}
    (; linear, offsets, ids, points) = grid
    shape = size(linear)
    one_cell = CartesianIndex(map(_ -> 1, shape))
    @inbounds for (cell, index) in enumerate(CartesianIndices(shape))
        first = offsets[cell]
        last = offsets[cell + 1] - 1
        first <= last || continue
        lower = CartesianIndex(map(max, Tuple(index - one_cell), Tuple(one_cell)))
        upper = CartesianIndex(map(min, Tuple(index + one_cell), shape))
        for neighbor in lower:upper
            other = linear[neighbor]
            other >= cell || continue
            first_other = offsets[other]
            last_other = offsets[other + 1] - 1
            first_other <= last_other || continue
            for i in first:last
                start = other == cell ? i + 1 : first_other
                for j in start:last_other
                    distance = SqEuclidean()(points[i], points[j])
                    if distance < interior
                        visit(ids[i], ids[j])
                    elseif exterior !== nothing && distance <= exterior
                        return false
                    end
                end
            end
        end
    end
    return true
end

function _proximity_grid_degrees(n, grid, interior, exterior)
    degree = zeros(Int, n)
    complete = _visit_proximity_pairs!(grid, interior, exterior) do v, w
        @inbounds degree[v] += 1
        @inbounds degree[w] += 1
    end
    return complete ? degree : nothing
end

function _proximity_grid_graph(n, grid, interior, exterior)
    degree = _proximity_grid_degrees(n, grid, interior, exterior)
    degree === nothing && return nothing
    edges = sum(degree) ÷ 2
    adjacency = [Vector{Int}(undef, d) for d in degree]
    _visit_proximity_pairs!(grid, interior, nothing) do v, w
        _write_proximity_edge!(adjacency, degree, v, w)
    end
    foreach(sort!, adjacency)
    return Graph(edges, adjacency)
end

# Temporary adjacency for algorithms that consume the graph and keep their own
# results. The public radius-graph methods still return mutable SimpleGraphs.
struct _CompactRadiusGraph{P}
    offsets::Vector{Int}
    entries::Vector{Int32}
    positions::P
end

_CompactRadiusGraph(offsets, entries) = _CompactRadiusGraph(offsets, entries, nothing)

Graphs.nv(graph::_CompactRadiusGraph) = length(graph.offsets) - 1
Graphs.ne(graph::_CompactRadiusGraph) = length(graph.entries) ÷ 2

@inline function Graphs.neighbors(graph::_CompactRadiusGraph, v::Integer)
    @inbounds position = graph.positions === nothing ? v : Int(graph.positions[v])
    @inbounds first, stop = graph.offsets[position], graph.offsets[position + 1]
    return @view graph.entries[first:(stop - 1)]
end

function _proximity_ordered_grid_graph(n, grid, interior, exterior, ::Val{SORT}) where {SORT}
    (; linear, offsets, ids, points) = grid
    nx, ny = size(linear)
    starts = Vector{Int}(undef, n + 1)
    positions = Vector{Int32}(undef, n)
    entries = Vector{Int32}(undef, 20 * n)
    cursor = 0
    @inbounds for (cell, index) in enumerate(CartesianIndices(linear))
        first = offsets[cell]
        last = offsets[cell + 1] - 1
        first <= last || continue
        x, y = Tuple(index)
        left, right = max(1, x - 1), min(nx, x + 1)
        rows = max(1, y - 1):min(ny, y + 1)
        capacity = sum(rows) do row
            start, stop = _proximity_grid_row_bounds(offsets, nx, row, left, right)
            return stop - start + 1
        end
        for i in first:last
            positions[ids[i]] = i
            point = points[i]
            starts[i] = cursor + 1
            # Consecutive cells along x occupy one interval of points.
            # Reserve the candidate capacity once for all three grid rows.
            needed = cursor + capacity
            needed > length(entries) && resize!(entries, needed)
            ambiguous = false
            for row in rows
                first_other, last_other = _proximity_grid_row_bounds(offsets, nx, row, left, right)
                for j in first_other:last_other
                    distance = SqEuclidean()(point, points[j])
                    entries[cursor + 1] = ids[j]
                    cursor += (i != j) & (distance < interior)
                    ambiguous |= (interior <= distance) & (distance <= exterior)
                end
            end
            ambiguous && return nothing
            SORT && sort!(@view entries[starts[i]:cursor])
        end
    end
    resize!(entries, cursor)
    starts[end] = cursor + 1
    return _CompactRadiusGraph(starts, entries, positions)
end

@inline function _proximity_grid_row_bounds(offsets, width, row, left, right)
    first = (row - 1) * width
    return @inbounds offsets[first + left], offsets[first + right + 1] - 1
end

_proximity_prepared_grid_graph(n, grid, interior, exterior) =
    _proximity_compact_grid_graph(n, grid, interior, exterior, Val(false))

function _proximity_compact_grid_graph(n, grid, interior, exterior, order=Val(true))
    n <= typemax(Int32) || return _proximity_grid_graph(n, grid, interior, exterior)
    # At moderate 2D occupancy, the directed pass replaces both traversals
    # with spatial reads and contiguous writes, while preserving vertex IDs.
    if ndims(grid.linear) == 2 && 131_072 <= n <= typemax(Int) ÷ 20 &&
            4 <= n ÷ length(grid.linear) <= 8
        return _proximity_ordered_grid_graph(n, grid, interior, exterior, order)
    end
    next = _proximity_grid_degrees(n, grid, interior, exterior)
    next === nothing && return nothing
    offsets = Vector{Int}(undef, n + 1)
    offsets[1] = 1
    @inbounds for v in 1:n
        offsets[v + 1] = offsets[v] + next[v]
        next[v] = offsets[v]
    end
    entries = Vector{Int32}(undef, offsets[end] - 1)
    _visit_proximity_pairs!(grid, interior, nothing) do v, w
        @inbounds begin
            entries[next[v]] = w
            entries[next[w]] = v
            next[v] += 1
            next[w] += 1
        end
    end
    graph = _CompactRadiusGraph(offsets, entries)
    for v in 1:n
        sort!(neighbors(graph, v))
    end
    return graph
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
        _write_proximity_edge!(adjacency, degree, v, w)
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

@inline function _write_proximity_edge!(adjacency, degree, v, w)
    @inbounds begin
        adjacency[v][degree[v]] = w
        adjacency[w][degree[w]] = v
        degree[v] -= 1
        degree[w] -= 1
    end
    return nothing
end
