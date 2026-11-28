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
    # Roots record the negative component size. Other entries are parent IDs.
    parent = fill(-1, n)
    peaks = collect(1:n)
    modes = Int[]
    saddles = zeros(Int, n)

    for i in _tomato_density_order(ds)
        adjacent = neighbors(g, i)
        density = ds[i]
        anchor = 0
        for j in adjacent
            grade = ds[j]
            if grade > density && (iszero(anchor) || isless(ds[anchor], grade))
                anchor = j
            end
        end
        if iszero(anchor)
            push!(modes, i)
            continue
        end

        component = _tomato_root!(parent, anchor)
        parent[i] = component
        parent[component] -= 1
        for j in adjacent
            j != anchor && ds[j] > density || continue
            other = _tomato_root!(parent, j)
            component == other && continue
            a, b = peaks[component], peaks[other]
            min(ds[a], ds[b]) < density + τ || continue

            survivor, absorbed = ds[a] > ds[b] ? (a, b) : (b, a)
            saddles[absorbed] = i

            # Union by size without changing which peak labels the union.
            if parent[component] > parent[other]
                component, other = other, component
            end
            parent[component] += parent[other]
            parent[other] = component
            peaks[component] = survivor
        end
    end

    births_and_deaths = sizehint!(Dict{Int, Vector{<:Real}}(), length(modes))
    for peak in modes
        interval = [ds[peak], Inf]
        saddle = saddles[peak]
        iszero(saddle) || (interval[2] = ds[saddle])
        births_and_deaths[peak] = interval
    end

    clusters = Vector{Int}(undef, n)
    surviving_peaks = empty!(modes)
    labels = fill!(saddles, 0)
    for i in 1:n
        peak = peaks[_tomato_root!(parent, i)]
        clusters[i] = peak
        if iszero(labels[peak])
            push!(surviving_peaks, peak)
            labels[peak] = -1
        end
    end
    sort!(surviving_peaks; by=i -> ds[i], rev=true)
    for (label, peak) in enumerate(surviving_peaks)
        labels[peak] = ds[peak] < max_cluster_height ? 0 : label
    end
    for i in eachindex(clusters)
        clusters[i] = labels[clusters[i]]
    end

    return clusters, births_and_deaths
end

@inline function _tomato_root!(parent, i)
    ancestor = parent[i]
    while ancestor > 0
        grandparent = parent[ancestor]
        grandparent < 0 && return ancestor
        parent[i] = grandparent
        i = grandparent
        ancestor = parent[i]
    end
    return i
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
