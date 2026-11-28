"""
    tomato(X::MetricSpace, g::Graph, ds::Vector{<:Real}, τ::Real=Inf;
           max_cluster_height::Real=0)

Calculate the ToMATo clustering of the metric space `X`, with proximity-graph `g`,
relative to aligned finite density values `ds` and a nonnegative threshold `τ`.
An eligible merge occurs when the shorter peak's height above the current
density is strictly less than `τ`. Increasing `τ` allows more merges; the
default `τ=Inf` applies no finite prominence cutoff, while `τ=0` retains modes
for distinct densities.

Returns two objects:

- `clusters`: a vector of integers, one for each point of `X`,
  with the corresponding cluster number.

- `births_and_deaths`: a dictionary mapping original peak point IDs to
  `[birth_density, death_density]`. A finite death is recorded only for an
  accepted merge in this run. `death_density=Inf` is the sentinel for an
  unmerged peak; do not interpret `birth_density - Inf` as a finite lifetime.
  Use the unrestricted `τ=Inf` run to inspect recorded finite prominences.

Final positive labels rank surviving peaks by descending density. Equal-density
neighbours do not automatically join. At a saddle, the component of the densest
upper neighbour is compared with the other upper components in vertex order.
Each accepted merge keeps the higher peak. On a peak-density tie, the peak from
the other component survives. Later comparisons use the surviving peak.

`max_cluster_height`: every cluster whose peak is less than
`max_cluster_height` will be fused together in a single cluster
labeled `0`. Set to `0` (default) to keep all clusters.
"""
function tomato(
    X::MetricSpace, g::Graph, ds::Vector{<:Real}, τ::Real=Inf;
    max_cluster_height::Real=0
    )
    n = length(X)
    length(ds) == n || throw(DimensionMismatch("one density is required per point"))
    index_type = n <= typemax(Int32) ? Int32 : Int
    finite_cutoff = (eltype(ds) === Float32 || eltype(ds) === Float64) &&
        τ isa Union{Float32,Float64,Int} && isfinite(τ) && τ >= 0 && all(isfinite, ds)
    order = _tomato_density_order(ds)
    unmerged = finite_cutoff && _tomato_merges_impossible(ds, order, τ)
    return _tomato_sweep(g, ds, order, τ, max_cluster_height, index_type, unmerged, finite_cutoff)
end

function _tomato_merges_impossible(ds, order, τ)
    (iszero(τ) || isempty(order)) && return true
    higher = ds[first(order)]
    for i in 2:length(order)
        lower = ds[order[i]]
        higher > lower && higher < lower + τ && return false
        higher = lower
    end
    return true
end

@inline function _tomato_anchor(adjacent, ds, density)
    anchor = zero(eltype(adjacent))
    tallest = density
    for j in adjacent
        grade = ds[j]
        if grade > density && (iszero(anchor) || isless(tallest, grade))
            anchor = j
            tallest = grade
        end
    end
    return anchor, tallest
end

function _tomato_sweep(g, ds, order, τ, max_cluster_height, ::Type{I}, unmerged, finite_cutoff) where {I}
    # Each vertex keeps its original basin. Only basins participate in unions.
    basins = Vector{I}(undef, length(ds))
    parent = I[]
    peaks = Int[]
    saddles = Int[]
    for i in order
        adjacent = neighbors(g, i)
        density = ds[i]
        anchor, tallest = _tomato_anchor(adjacent, ds, density)
        if iszero(anchor)
            push!(peaks, i)
            basin = I(length(peaks))
            basins[i] = basin
            unmerged || push!(parent, basin)
            push!(saddles, 0)
            continue
        end

        basin = basins[anchor]
        basins[i] = basin
        unmerged && continue
        cutoff = finite_cutoff ? density + τ : nothing
        if finite_cutoff && cutoff <= density
            continue
        end
        component = _tomato_basin_root!(parent, basin)
        anchor_above_cutoff = finite_cutoff && tallest >= cutoff
        for j in adjacent
            j != anchor || continue
            grade = ds[j]
            grade > density || continue
            # Peak heights can only increase after a union. Two upper
            # neighbors already at or above the cutoff cannot merge here.
            anchor_above_cutoff && grade >= cutoff && continue
            other_basin = basins[j]
            parent[other_basin] == component && continue
            other = _tomato_basin_root!(parent, other_basin)
            component == other && continue
            a, b = ds[peaks[component]], ds[peaks[other]]
            min(a, b) < (finite_cutoff ? cutoff : density + τ) || continue
            survivor, absorbed = a > b ? (component, other) : (other, component)
            saddles[absorbed] = i
            parent[absorbed] = survivor
            component = survivor
        end
    end

    births_and_deaths = sizehint!(Dict{Int,Vector{<:Real}}(), length(peaks))
    for (basin, peak) in enumerate(peaks)
        interval = [ds[peak], Inf]
        saddle = saddles[basin]
        iszero(saddle) || (interval[2] = ds[saddle])
        births_and_deaths[peak] = interval
    end

    clusters = Vector{Int}(undef, length(ds))
    surviving = I[]
    labels = fill!(saddles, 0)
    @inbounds for i in eachindex(clusters)
        basin = unmerged ? basins[i] : _tomato_basin_root!(parent, basins[i])
        clusters[i] = basin
        if iszero(labels[basin])
            push!(surviving, basin)
            labels[basin] = -1
        end
    end
    sort!(surviving; by=b -> ds[peaks[b]], rev=true)
    for (label, basin) in enumerate(surviving)
        labels[basin] = ds[peaks[basin]] < max_cluster_height ? 0 : label
    end
    @inbounds for i in eachindex(clusters)
        clusters[i] = labels[clusters[i]]
    end

    return clusters, births_and_deaths
end

@inline function _tomato_basin_root!(parent, basin)
    @inbounds while parent[basin] != basin
        parent[basin] = parent[parent[basin]]
        basin = parent[basin]
    end
    return basin
end

_tomato_density_order(ds) = sortperm(ds; rev=true)

@inline function _tomato_float_key(value)
    word = reinterpret(UInt64, Float64(value))
    signbit = UInt64(1) << 63
    return iszero(word & signbit) ? word ⊻ signbit : ~word
end

function _tomato_density_order(ds::Vector{<:Union{Float32,Float64}})
    n = length(ds)
    Sys.WORD_SIZE == 64 && 1024 <= n <= typemax(UInt32) || return sortperm(ds; rev=true)
    lo, hi = extrema(ds)
    isfinite(lo) && isfinite(hi) || return sortperm(ds; rev=true)
    lo_key, hi_key = _tomato_float_key(lo), _tomato_float_key(hi)
    id_bits = 64 - leading_zeros(UInt64(n - 1))
    shift = max(0, id_bits - leading_zeros(hi_key - lo_key))
    id_mask = (UInt64(1) << id_bits) - 1
    words = Vector{UInt64}(undef, n)
    @inbounds for i in eachindex(ds)
        grade = ((hi_key - _tomato_float_key(ds[i])) >>> shift) << id_bits
        words[i] = grade | UInt64(i - 1)
    end
    sort!(words)

    # Equal prefixes start in vertex order. Only sort those whose full
    # grades differ, preserving vertex order among exact ties.
    grade_at(word) = @inbounds ds[Int(word & id_mask) + 1]
    if !iszero(shift)
        first = 1
        @inbounds while first < n
            prefix = words[first] >>> id_bits
            last = first
            while last < n && words[last + 1] >>> id_bits == prefix
                last += 1
            end
            if first < last
                first_grade = grade_at(words[first])
                for j in (first + 1):last
                    isequal(grade_at(words[j]), first_grade) && continue
                    sort!(view(words, first:last); by=grade_at, rev=true, alg=Base.Sort.MergeSort)
                    break
                end
            end
            first = last + 1
        end
    end
    @inbounds @simd for i in eachindex(words)
        words[i] = (words[i] & id_mask) + 1
    end
    return reinterpret(Int, words)
end
