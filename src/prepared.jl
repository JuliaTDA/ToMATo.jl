struct _TomatoContact{I,T}
    first::I
    second::I
    density::T
end

struct PreparedTomato{I,T}
    basins::Vector{I}
    peaks::Vector{Int}
    heights::Vector{T}
    contacts::Vector{_TomatoContact{I,T}}
    contact_bounds::Vector{T}
    first_vertices::Union{Nothing,Vector{Int}}
end

const _PreparedTomatoCutoff = Union{Int,Float32,Float64}
const _TOMATO_CONTACT_BLOCK = 128

"""
    prepare_tomato(g::Graph, ds::Union{Vector{Float32},Vector{Float64}})

Prepare a graph with finite Float32 or Float64 densities for repeated ToMATo
cuts. The result owns its basin and density data. Pass it to [`tomato`](@ref)
for labels and a merge diagram, or to [`tomato_labels`](@ref) for labels.
Cuts use the same vertex order and strict prominence rule as the one-shot
sweep.
"""
function prepare_tomato(g::Graph, ds::Union{Vector{Float32},Vector{Float64}})
    return _prepare_tomato(g, ds)
end

"""
    prepare_tomato(X::EuclideanSpace, ϵ; k::Integer=10, density_transform=identity)

Prepare repeated cuts directly from a Euclidean point cloud. The graph and
density use the radius and neighbor conventions of
[`proximity_graph_and_density`](@ref). The intermediate adjacency can use
compact storage and is released after preparation.

The optional `density_transform` receives the density vector and must return
one finite Float32 or Float64 density per point in a vector. Cutoffs are
expressed in the resulting density units.
"""
function prepare_tomato(X::EuclideanSpace, ϵ; k::Integer=10, density_transform=identity)
    graph, density = _proximity_graph_and_density(X, ϵ, k, _proximity_prepared_grid_graph)
    return _prepare_tomato_cloud(graph, density_transform(density))
end

function _check_prepared_densities(g, ds)
    nv(g) == length(ds) || throw(DimensionMismatch("one density is required per graph vertex"))
    all(isfinite, ds) || throw(ArgumentError("prepared cuts require finite densities"))
    return nothing
end

function _prepare_tomato(g, ds::Union{Vector{Float32},Vector{Float64}})
    _check_prepared_densities(g, ds)
    index_type = length(ds) <= typemax(Int32) ? Int32 : Int
    return _prepare_tomato(g, ds, index_type)
end

_prepare_tomato_cloud(g, ds) = _prepare_tomato(g, ds)

function _prepare_tomato_cloud(g::_CompactRadiusGraph{Vector{Int32}},
                               ds::Union{Vector{Float32},Vector{Float64}})
    _check_prepared_densities(g, ds)
    anchors = _orient_tomato_rows!(g, ds)
    spatial_graph = _CompactRadiusGraph(g.offsets, g.entries)
    return _prepare_tomato(spatial_graph, ds, Int32, anchors, g.positions)
end

function _orient_tomato_rows!(graph, ds)
    (; offsets, entries, positions) = graph
    grades = similar(ds)
    anchors = zeros(Int32, length(ds))
    @inbounds for v in eachindex(ds)
        grades[positions[v]] = ds[v]
    end
    # Only the lower endpoint uses an edge. Sort the surviving neighbors by
    # original vertex ID before choosing an anchor and storing spatial IDs.
    cursor = first = 1
    @inbounds for i in eachindex(grades)
        stop = offsets[i + 1]
        row_start = cursor
        density = tallest = grades[i]
        for slot in first:(stop - 1)
            v = entries[slot]
            grades[positions[v]] > density || continue
            entries[cursor] = v
            cursor += 1
        end
        sort!(@view entries[row_start:(cursor - 1)])
        for slot in row_start:(cursor - 1)
            j = positions[entries[slot]]
            entries[slot] = j
            grade = grades[j]
            if isless(tallest, grade)
                tallest = grade
                anchors[i] = j
            end
        end
        first = stop
        offsets[i + 1] = cursor
    end
    resize!(entries, cursor - 1)
    return anchors
end

@inline function _tomato_contact_key(a::Int32, b::Int32)
    lo, hi = minmax(a, b)
    return (UInt64(lo) << 32) | UInt64(hi)
end

@inline _tomato_contact_key(a, b) = minmax(a, b)

function _prepare_tomato(g, ds::Vector{T}, ::Type{I}, anchors=nothing, positions=nothing) where {T,I}
    basins = Vector{I}(undef, length(ds))
    peaks = Int[]
    heights = T[]
    contacts = _TomatoContact{I,T}[]
    contact_bounds = T[]
    seen = Set{typeof(_tomato_contact_key(zero(I), zero(I)))}()
    for v in _tomato_density_order(ds)
        i = positions === nothing ? v : positions[v]
        adjacent = neighbors(g, i)
        density = ds[v]
        anchor = anchors === nothing ? first(_tomato_anchor(adjacent, ds, density)) : anchors[i]
        if iszero(anchor)
            push!(peaks, v)
            push!(heights, density)
            basins[i] = I(length(peaks))
            continue
        end

        basin = basins[anchor]
        basins[i] = basin
        previous = basin
        for j in adjacent
            (anchors !== nothing || ds[j] > density) || continue
            other = basins[j]
            other == basin && continue
            other == previous && continue
            previous = other
            key = _tomato_contact_key(basin, other)
            # The first contact has the highest saddle. A rejected pair
            # cannot merge at a lower saddle as its peaks only get higher.
            Base.in!(key, seen) && continue
            if length(contacts) % _TOMATO_CONTACT_BLOCK == 0
                push!(contact_bounds, T(Inf))
            end
            lower_peak = min(heights[basin], heights[other])
            # Round the bound down. A cutoff below it cannot make the
            # rounded saddle-plus-cutoff exceed either original peak.
            gap = prevfloat(lower_peak - density)
            contact_bounds[end] = min(contact_bounds[end], gap)
            push!(contacts, _TomatoContact(basin, other, density))
        end
    end
    positions === nothing || (basins = basins[positions])
    first_vertices = nothing
    if any(i -> isequal(heights[i - 1], heights[i]), 2:length(heights))
        first_vertices = fill(typemax(Int), length(peaks))
        @inbounds for (i, basin) in enumerate(basins)
            first_vertices[basin] = min(first_vertices[basin], i)
        end
    end
    return PreparedTomato(basins, peaks, heights, contacts, contact_bounds, first_vertices)
end

"""
    tomato(prepared::PreparedTomato, τ=Inf; max_cluster_height=0)

Return point labels and accepted merges for a graph from
[`prepare_tomato`](@ref). Prepared cuts accept Int, Float32 and Float64
thresholds.
"""
function tomato(prepared::PreparedTomato, τ::_PreparedTomatoCutoff=Inf; max_cluster_height::Real=0)
    deaths = zeros(Int, length(prepared.peaks))
    parent = _tomato_replay(prepared, τ, deaths)
    labels = Vector{Int}(undef, length(prepared.basins))
    _tomato_prepared_labels!(labels, prepared, parent, max_cluster_height)
    diagram = sizehint!(Dict{Int,Vector{<:Real}}(), length(prepared.peaks))
    @inbounds for (basin, peak) in enumerate(prepared.peaks)
        interval = [prepared.heights[basin], Inf]
        death = deaths[basin]
        iszero(death) || (interval[2] = prepared.contacts[death].density)
        diagram[peak] = interval
    end
    return labels, diagram
end

"""
    tomato_labels(prepared::PreparedTomato, τ=Inf; max_cluster_height=0)

Return only the point labels for a prepared ToMATo cut. Labels follow
the same rule as [`tomato`](@ref), including background label zero.
The result uses Int32 when all vertex IDs fit in that type.
"""
function tomato_labels(prepared::PreparedTomato{I}, τ::_PreparedTomatoCutoff=Inf; max_cluster_height::Real=0) where {I}
    labels = Vector{I}(undef, length(prepared.basins))
    return tomato_labels!(labels, prepared, τ; max_cluster_height)
end

"""
    tomato_labels!(labels, prepared::PreparedTomato, τ=Inf; max_cluster_height=0)

Write a prepared cut into a caller-owned integer vector with one entry per
vertex. For repeated calls, reuse the vector to avoid allocating new point
labels.
"""
function tomato_labels!(labels::AbstractVector{<:Integer}, prepared::PreparedTomato,
                        τ::_PreparedTomatoCutoff=Inf; max_cluster_height::Real=0)
    Base.require_one_based_indexing(labels)
    length(labels) == length(prepared.basins) ||
        throw(DimensionMismatch("one label is required per vertex"))
    parent = _tomato_replay(prepared, τ, nothing)
    return _tomato_prepared_labels!(labels, prepared, parent, max_cluster_height)
end

function _tomato_replay(prepared::PreparedTomato{I,T}, τ, deaths) where {I,T}
    parent = collect(I(1):I(length(prepared.heights)))
    τ > 0 || return parent
    cutoff, _ = promote(τ, zero(T))
    @inbounds for (block, bound) in enumerate(prepared.contact_bounds)
        cutoff <= bound && continue
        first = (block - 1) * _TOMATO_CONTACT_BLOCK + 1
        last = min(block * _TOMATO_CONTACT_BLOCK, length(prepared.contacts))
        for i in first:last
            contact = prepared.contacts[i]
            a = _tomato_basin_root!(parent, contact.first)
            b = _tomato_basin_root!(parent, contact.second)
            a == b && continue
            high_a, high_b = prepared.heights[a], prepared.heights[b]
            min(high_a, high_b) < contact.density + τ || continue
            survivor, absorbed = high_a > high_b ? (a, b) : (b, a)
            parent[absorbed] = survivor
            deaths === nothing || (deaths[absorbed] = i)
        end
    end
    @inbounds for i in eachindex(parent)
        parent[i] = _tomato_basin_root!(parent, I(i))
    end
    return parent
end

function _tomato_prepared_labels!(labels, prepared::PreparedTomato{I}, parent, max_cluster_height) where {I}
    by_basin = Vector{I}(undef, length(parent))
    first_vertices = prepared.first_vertices
    if first_vertices === nothing
        # Peaks were created in descending density order.
        label = 0
        @inbounds for i in eachindex(parent)
            if parent[i] == i
                label += 1
                by_basin[i] = prepared.heights[i] < max_cluster_height ? 0 : label
            end
        end
    else
        first_in_group = fill(typemax(Int), length(parent))
        survivors = I[]
        @inbounds for i in eachindex(parent)
            root = parent[i]
            first_in_group[root] = min(first_in_group[root], first_vertices[i])
            root == i && push!(survivors, I(i))
        end
        sort!(survivors; by=i -> (-prepared.heights[i], first_in_group[i]))
        @inbounds for (label, root) in enumerate(survivors)
            by_basin[root] = prepared.heights[root] < max_cluster_height ? 0 : label
        end
    end
    @inbounds for i in eachindex(parent)
        by_basin[i] = by_basin[parent[i]]
    end
    @inbounds for i in eachindex(labels)
        labels[i] = by_basin[prepared.basins[i]]
    end
    return labels
end
