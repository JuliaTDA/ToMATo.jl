using MetricSpaces
using ToMATo

function prominence_terrain()
    xs = range(-2.55, 2.55; length=53)
    ys = range(-1.55, 1.45; length=31)
    peaks = [(-1.42, -0.10, 0.46, 1.12), (1.43, 0.09, 0.53, 0.83), (-0.29, 0.64, 0.35, 0.44)]
    score(x, y) = 0.007 + sum(
        height * exp(-((x - a)^2 + (y - b)^2) / (2width^2))
        for (a, b, width, height) in peaks
    )
    points = [[x, y] for x in xs for y in ys]
    densities = [score(x, y) for x in xs for y in ys]
    return (; xs, ys, X=EuclideanSpace(points), densities)
end

function render_prominence_terrain()
    (; xs, ys, X, densities) = prominence_terrain()
    graph = proximity_graph(X, 0.15; min_k_ball=0, max_k_ball=length(X))
    prepared = prepare_tomato(graph, densities)

    levels = [0.05, 0.20]
    partitions = [tomato_labels(prepared, τ) for τ in levels]
    _, modes = tomato(prepared)
    peak_ids = sort!(collect(keys(modes)); by=i -> densities[i], rev=true)
    prominences = [birth - death for (birth, death) in values(modes) if isfinite(death)]

    cutoffs = range(0.0, 0.78; length=121)
    buffer = tomato_labels(prepared, first(cutoffs))
    counts = map(cutoffs) do τ
        tomato_labels!(buffer, prepared, τ)
        length(unique(buffer))
    end

    fig = Figure(size=(1080, 690), backgroundcolor="#f6f1fa", fontsize=16)
    colors = ["#614098", "#187e81", "#b16a29"]
    palette = Dict(zip(peak_ids, colors))

    ax = Axis(fig[1, 1]; title="Three density peaks", aspect=DataAspect(),
        backgroundcolor="#f6f1fa", titlecolor="#2f1749")
    hidespines!(ax)
    hidedecorations!(ax)
    contours = reshape(densities, length(ys), length(xs))'
    heatmap!(ax, xs, ys, contours; colormap=[:snow, "#ceb0e6", "#7848ac", "#37174c"])
    contour!(ax, xs, ys, contours; levels=0.15:0.15:1.05, color=("#fff6f8", 0.8), linewidth=1.2)
    scatter!(ax, first.(X[peak_ids]), last.(X[peak_ids]); color=colors, markersize=17,
        strokecolor="#ffffff", strokewidth=2)

    ax = Axis(fig[1, 2]; title="One graph, many cuts", xlabel="Prominence threshold τ",
        yticks=([1, 2, 3], ["1", "2", "3 clusters"]), backgroundcolor="#f6f1fa",
        titlecolor="#2f1749", xgridvisible=false, ygridcolor="#dfd1e8")
    hidespines!(ax, :t, :r)
    xlims!(ax, 0, 0.78)
    ylims!(ax, 0.8, 3.33)
    vlines!(ax, prominences; color="#ad90c5", linewidth=1.8, linestyle=:dash)
    scatter!(ax, cutoffs, counts; color="#614098", markersize=6)
    scatter!(ax, levels, length.(unique.(partitions)); color="#ffc888", markersize=16,
        strokecolor="#452461", strokewidth=2)

    for (i, (τ, labels)) in enumerate(zip(levels, partitions))
        count = length(unique(labels))
        ax = Axis(fig[2, i]; title="τ = $(τ) · $(count) clusters", aspect=DataAspect(),
            backgroundcolor="#f6f1fa", titlecolor="#2f1749")
        hidespines!(ax)
        hidedecorations!(ax)
        for label in sort!(unique(labels))
            members = findall(==(label), labels)
            peak = argmax(j -> densities[j], members)
            scatter!(ax, first.(X[members]), last.(X[members]); color=palette[peak], markersize=7)
            scatter!(ax, [first(X[peak])], [last(X[peak])]; color=palette[peak], markersize=17,
                strokecolor="#ffffff", strokewidth=2)
        end
    end
    return fig
end

if abspath(PROGRAM_FILE) == @__FILE__
    using CairoMakie
    save(joinpath(@__DIR__, "prominence-terrain.png"), render_prominence_terrain(); px_per_unit=1.5)
end
