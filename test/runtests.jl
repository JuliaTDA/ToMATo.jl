using Test
using Random
using ToMATo
using Aqua
using MetricSpaces.Datasets
using Graphs: nv, ne, SimpleGraph, add_edge!
using MetricSpaces: EuclideanSpace

Aqua.test_all(ToMATo)

@testset "ToMATo.jl" begin
    @testset "knn_density" begin
        X = two_clusters(200, dim=2, separation=10)
        ds = knn_density(X, k=5)
        @test length(ds) == 200
        @test all(ds .> 0)
    end

    @testset "proximity_graph" begin
        X = two_clusters(200, dim=2, separation=10)
        g = proximity_graph(X, 1.0, max_k_ball=5, k_nn=3)
        @test nv(g) == 200
        @test ne(g) > 0
    end

    @testset "tomato basic" begin
        X = two_clusters(200, dim=2, separation=10)
        g = proximity_graph(X, 1.5, max_k_ball=10, k_nn=5)
        ds = knn_density(X, k=5)
        clusters, bds = tomato(X, g, ds, 0.1)
        @test length(clusters) == 200
        @test length(unique(clusters)) >= 1
        @test isa(bds, Dict)
    end

    @testset "tomato finds two clusters" begin
        X = two_clusters(400, dim=2, separation=20)
        g = proximity_graph(X, 2.0, max_k_ball=10, k_nn=5, min_k_ball=2)
        ds = knn_density(X, k=10)
        clusters, _ = tomato(X, g, ds, Inf)
        @test length(unique(clusters)) >= 2
    end

    @testset "tomato stress: overlapping clusters" begin
        using Random
        Random.seed!(123)
        # Tight overlap: separation=2 (vs 10–20 elsewhere) puts cluster modes close
        X = two_clusters(400, dim=2, separation=2.0)
        g = proximity_graph(X, 1.5, max_k_ball=10, k_nn=5, min_k_ball=2)
        ds = knn_density(X, k=10)
        # τ=Inf merges everything connected through the proximity graph
        clusters_inf, _ = tomato(X, g, ds, Inf)
        @test length(clusters_inf) == 400
        # With strong overlap + connected graph + τ=Inf, expect ≤ 2 real clusters
        @test length(unique(clusters_inf)) <= 3
    end

    @testset "tomato τ-behavior: cluster count is non-increasing in τ" begin
        using Random
        Random.seed!(456)
        X = two_clusters(400, dim=2, separation=4.0)
        g = proximity_graph(X, 1.5, max_k_ball=10, k_nn=5, min_k_ball=2)
        ds = knn_density(X, k=10)

        n0   = length(unique(tomato(X, g, ds, 0.0)[1]))
        n1   = length(unique(tomato(X, g, ds, 0.01)[1]))
        n2   = length(unique(tomato(X, g, ds, 0.1)[1]))
        n3   = length(unique(tomato(X, g, ds, 1.0)[1]))
        nInf = length(unique(tomato(X, g, ds, Inf)[1]))

        # Increasing τ → non-increasing cluster count (peak-merging is monotone)
        @test n0 >= n1 >= n2 >= n3 >= nInf
        # And the extremes should differ on this dataset
        @test n0 > nInf
    end
end

@testset "Proximity graph radius and truncation" begin
    function reference_graph(X, radius; cap, minimum, fallback=3)
        tree = ToMATo.BallTree(X)
        graph = SimpleGraph(length(X))
        for (v, point) in enumerate(X)
            selected = ToMATo.inrange(tree, point, radius, true)
            if length(selected) < minimum + 1
                selected, _ = ToMATo.knn(tree, point, fallback + 1, true, x -> false)
            end
            for w in Iterators.take(selected, cap)
                v == w || add_edge!(graph, v, w)
            end
        end
        return graph
    end

    rng = MersenneTwister(177632)
    for T in (Float32, Float64)
        data = rand(rng, T, 2, 1600)
        data[:, 1] .= 0
        data[:, 2] .= T[0, 0.125]
        data[:, 3] .= 0
        X = EuclideanSpace(data)
        radius = T(0.125)
        for r in (zero(T), prevfloat(radius), radius, nextfloat(radius), T(0.014))
            @test proximity_graph(X, r; max_k_ball=length(X), min_k_ball=0) ==
                reference_graph(X, r; cap=length(X), minimum=0)
        end
        for (r, cap, minimum) in ((T(0.7), 5, 1), (T(0.003), 2, 2), (radius, 10, 4))
            @test proximity_graph(X, r; max_k_ball=cap, min_k_ball=minimum) ==
                reference_graph(X, r; cap, minimum)
        end
    end
end

@testset "Radius graph with shared density queries" begin
    rng = MersenneTwister(690221)
    for T in (Float32, Float64), dims in (2, 3)
        data = rand(rng, T, dims, 1200)
        data[:, 2] .= data[:, 1]
        X = EuclideanSpace(data)
        for (radius, k) in ((T(0.16), 10), (T(0.025), 10), (T(0.16), 1), (T(0.16), 65),
                            (ToMATo.dist_euclidean(X[1], X[4]), 4))
            graph, density = proximity_graph_and_density(X, radius; k)
            @test graph == proximity_graph(X, radius; min_k_ball=0, max_k_ball=length(X))
            @test isequal(density, knn_density(X; k))
        end
        @test_throws AssertionError proximity_graph_and_density(X, T(0.15); k=0)
    end
    points = NTuple{2,Float64}[]
    for i in 1:10, j in 1:10
        center = (0.05i, 0.05j)
        push!(points, center)
        for spoke in 1:24
            s, c = sincospi(2spoke / 24)
            push!(points, (center[1] + 0.003c, center[2] + 0.003s))
        end
    end
    X = EuclideanSpace(reduce(hcat, collect.(points)))
    for k in (2, 8, 10)
        graph, density = proximity_graph_and_density(X, 0.021; k)
        expected_graph = proximity_graph(X, 0.021; min_k_ball=0, max_k_ball=length(X))
        expected_density = knn_density(X; k)
        @test graph == expected_graph
        @test isequal(density, expected_density)
        @test tomato(X, graph, density, 10.0) == tomato(X, expected_graph, expected_density, 10.0)
    end
end

@testset "Expanded radius grid certifies missing density ranks" begin
    rng = MersenneTwister(813449)
    for (dims, radius) in ((2, 0.019), (3, 0.068))
        data = rand(rng, Float64, dims, 16_384)
        data[:, 2] .= data[:, 1]
        for isolated in (false, true)
            isolated && (data[:, end] .= 2)
            X = EuclideanSpace(data)
            graph, density = proximity_graph_and_density(X, radius; k=10)
            @test graph == proximity_graph(X, radius; min_k_ball=0, max_k_ball=length(X))
            @test isequal(density, knn_density(X; k=10))
            @test any(i -> length(ToMATo.neighbors(graph, i)) < 9, 1:length(X))
        end
    end
end

@testset "Spatially ordered compact radius graph" begin
    rng = MersenneTwister(192376)
    X = EuclideanSpace(rand(rng, Float64, 2, 131_072))
    radius = 0.00675
    reference, densities = proximity_graph_and_density(X, radius; k=10)
    graph = ToMATo._proximity_radius_graph(X, radius, ToMATo._proximity_compact_grid_graph) do graph, order, margin, grid
        graph
    end
    @test graph.positions !== nothing
    @test ne(graph) == ne(reference)
    @test all(i -> ToMATo.neighbors(graph, i) == ToMATo.neighbors(reference, i), 1:length(X))
    expected = prepare_tomato(reference, densities)
    actual = prepare_tomato(X, radius; k=10)
    @test isequal(tomato(actual, 10.0), tomato(expected, 10.0))

    # Grow past the initial room without changing vertex order or radius edges.
    radius = 0.0076
    reference, densities = proximity_graph_and_density(X, radius; k=10)
    @test ne(reference) > 10 * length(X)
    expected = prepare_tomato(reference, densities)
    actual = prepare_tomato(X, radius; k=10)
    @test isequal(tomato(actual, 10.0), tomato(expected, 10.0))
end

@testset "Anchor ordering for signed zero densities" begin
    X = EuclideanSpace([[Float64(i)] for i in 1:3])
    g = SimpleGraph(3)
    add_edge!(g, 1, 3)
    add_edge!(g, 2, 3)
    clusters, modes = tomato(X, g, [-0.0, 0.0, -1.0], 0.0)
    @test clusters == [2, 1, 1]
    @test isequal(modes, Dict(1 => [-0.0, Inf], 2 => [0.0, Inf]))
end

@testset "Packed density order with exact ties and close grades" begin
    for T in (Float32, Float64)
        values = repeat(T[one(T), nextfloat(one(T)), -zero(T), zero(T),
                          floatmax(T), -floatmax(T), one(T)], 600)
        @test ToMATo._tomato_density_order(values) == sortperm(values; rev=true)
        values[3] = T(NaN)
        @test ToMATo._tomato_density_order(values) == sortperm(values; rev=true)
    end
end

@testset "Prominence cutoff is evaluated only for competing peaks" begin
    X = EuclideanSpace([[1.0], [2.0]])
    g = SimpleGraph(2)
    add_edge!(g, 1, 2)
    high = typemax(Int) - 1
    clusters, _ = tomato(X, g, [(high - 1) // 1, high // 1], high // 1)
    @test clusters == [1, 1]
end

@testset "Multiway saddles and tied peaks" begin
    X = EuclideanSpace([[Float64(i)] for i in 1:7])
    g = SimpleGraph(7)
    for (u, v) in [(1, 4), (2, 5), (3, 6), (4, 7), (5, 7), (6, 7)]
        add_edge!(g, u, v)
    end
    ds = [5.0, 7.0, 8.0, 3.0, 2.0, 1.5, 1.0]
    @test tomato(X, g, ds) ==
        (fill(1, 7), Dict(1 => [5.0, 1.0], 2 => [7.0, 1.0], 3 => [8.0, Inf]))
    @test tomato(X, g, ds, 6) ==
        ([2, 2, 1, 2, 2, 1, 2], Dict(1 => [5.0, 1.0], 2 => [7.0, Inf], 3 => [8.0, Inf]))
    @test tomato(X, g, ds, 6; max_cluster_height=7.5)[1] == [0, 0, 1, 0, 0, 1, 0]
    @test tomato(X, g, ones(7))[1] == collect(1:7)

    ds[3] = 7.0
    @test tomato(X, g, ds, 7) ==
        (fill(1, 7), Dict(1 => [5.0, 1.0], 2 => [7.0, 1.0], 3 => [7.0, Inf]))
end

@testset "Finite cuts preserve neighbor order at a three-way saddle" begin
    X = EuclideanSpace(reshape(collect(1.0:6), 1, 6))
    g = SimpleGraph(6)
    for (i, j) in ((1, 3), (2, 3), (2, 6), (3, 4), (4, 5))
        add_edge!(g, i, j)
    end
    ds = [65.0, 21.0, 17.0, 55.0, 91.0, 89.0]
    @test tomato(X, g, ds, 0.5) ==
        ([3, 2, 3, 1, 1, 2], Dict(1 => [65.0, Inf], 5 => [91.0, Inf], 6 => [89.0, Inf]))
    @test tomato(X, g, ds, 48.0)[1] == [3, 2, 3, 1, 1, 2]
    @test tomato(X, g, ds, 48.5) ==
        ([2, 2, 2, 1, 1, 2], Dict(1 => [65.0, 17.0], 5 => [91.0, Inf], 6 => [89.0, Inf]))
end

@testset "Finite cuts with mixed floating-point precisions" begin
    X = EuclideanSpace(reshape(collect(1.0:4), 1, 4))
    g = SimpleGraph(4)
    add_edge!(g, 2, 3)
    add_edge!(g, 2, 4)
    lower = 2.0^24
    density = Union{Float32,Float64}[Float32(lower), lower, lower + 0.5, lower + 4.0]
    clusters, diagram = tomato(X, g, density, 1)
    @test clusters == [2, 1, 1, 1]
    @test diagram[3] == [lower + 0.5, lower]
end

@testset "Prepared prominence cuts" begin
    X = EuclideanSpace(reshape(collect(1.0:6), 1, 6))
    g = SimpleGraph(6)
    for (i, j) in ((1, 3), (2, 3), (2, 6), (3, 4), (4, 5))
        add_edge!(g, i, j)
    end
    for ds in ([65., 21., 17., 55., 91., 89.], Float32[2, -0.0, -1, 0.0, 2, 2])
        prepared = prepare_tomato(g, ds)
        for τ in (Inf, 48.5, 0, 48, 2f0), height in (0, 66)
            expected = tomato(X, g, ds, τ; max_cluster_height=height)
            @test isequal(tomato(prepared, τ; max_cluster_height=height), expected)
            @test tomato_labels(prepared, τ; max_cluster_height=height) == first(expected)
            buffer = Vector{Int32}(undef, length(ds))
            @test tomato_labels!(buffer, prepared, τ; max_cluster_height=height) === buffer
            @test buffer == first(expected)
        end
        expected = tomato(prepared, 48.5)
        fill!(ds, -1)
        @test tomato(prepared, 48.5) == expected
    end
    empty = prepare_tomato(SimpleGraph(0), Float64[])
    @test isempty(tomato_labels(empty)) && isempty(last(tomato(empty)))
    @test_throws ArgumentError prepare_tomato(g, fill(Inf, 6))
    @test_throws DimensionMismatch prepare_tomato(g, Float64[])
end

@testset "Prepared cuts directly from points" begin
    rng = MersenneTwister(412819)
    for (T, dim, n) in ((Float64, 2, 1300), (Float64, 3, 1300),
                        (Float32, 2, 1300), (Float64, 4, 1300), (Float64, 2, 50))
        points = rand(rng, T, dim, n)
        points[:, 1] .= 0
        points[:, 2] .= 0
        points[1, 2] = T(0.125)
        points[:, 3] .= points[:, 1]
        X = EuclideanSpace(points)
        for (radius, k) in ((T(0.093), 10), (T(0.015), 10), (T(0.125), 1))
            graph, density = proximity_graph_and_density(X, radius; k)
            prepared = prepare_tomato(X, radius; k)
            transformed = prepare_tomato(X, radius; k, density_transform=d -> round.(d; digits=0))
            expected = prepare_tomato(graph, density)
            transformed_expected = prepare_tomato(graph, round.(density; digits=0))
            for cutoff in (0.0, 2.0, 25.0, Inf)
                @test isequal(tomato(prepared, cutoff), tomato(expected, cutoff))
                @test isequal(tomato(transformed, cutoff), tomato(transformed_expected, cutoff))
            end
        end
    end
end

@testset "Oriented spatial rows preserve prepared cuts" begin
    X = EuclideanSpace(rand(MersenneTwister(211479), Float64, 2, 131_072))
    radius = 0.0069
    graph, density = proximity_graph_and_density(X, radius; k=10)
    compact, _ = ToMATo._proximity_graph_and_density(
        X, radius, 10, ToMATo._proximity_compact_grid_graph,
    )
    @test compact.positions !== nothing
    for T in (Float32, Float64)
        function rounded_grades(ds)
            result = T.(round.(ds ./ 100))
            result[1:71:end] .= -zero(T)
            result[2:71:end] .= zero(T)
            return result
        end
        prepared = prepare_tomato(X, radius; density_transform=rounded_grades)
        expected = prepare_tomato(graph, rounded_grades(density))
        for cutoff in (0f0, 1, 2.5, Inf)
            @test isequal(tomato(prepared, cutoff), tomato(expected, cutoff))
        end
    end
end
