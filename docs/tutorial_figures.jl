using CairoMakie
using Graphs: edges, src, dst

const FIGURE_PAPER = "#fcf9fe"
const FIGURE_INK = "#291e39"
const CLUSTER_COLORS = ["#6745a1", "#167c78"]

function valley_figure(density, cuts, partitions)
    ids = eachindex(density)
    fig = Figure(size=(760, 460), fontsize=16, backgroundcolor=FIGURE_PAPER)
    axis = Axis(fig[1, 1]; title="Two peaks meet at the saddle", ylabel="Density",
        xticks=ids, yticks=1:5, xticklabelsvisible=false, xticksvisible=false,
        xgridvisible=false, ygridcolor="#e6deee", backgroundcolor=FIGURE_PAPER)
    hidespines!(axis, :t, :r)
    xlims!(axis, 0.65, 5.7)
    ylims!(axis, 0.15, 5.6)
    lines!(axis, ids, density; color=FIGURE_INK, linewidth=2.5)
    scatter!(axis, ids, density; color=CLUSTER_COLORS[partitions[1]], markersize=16,
        strokecolor=FIGURE_PAPER, strokewidth=2)
    for (x, name, offset) in [(1, "Taller peak", (10, 10)),
                              (3, "Saddle", (10, -10)), (5, "Shorter peak", (-10, 10))]
        text!(axis, x, density[x]; text=name, offset,
            align=(x == 5 ? :right : :left, x == 3 ? :top : :bottom), color=FIGURE_INK)
    end
    drop = density[5] - density[3]
    linesegments!(axis, [(5.18, density[3]), (5.42, density[3]),
        (5.18, density[5]), (5.42, density[5]), (5.30, density[3]), (5.30, density[5])];
        color=CLUSTER_COLORS[2], linewidth=2.2)
    text!(axis, 5.35, (density[5] + density[3]) / 2; text=string(Int(drop)),
        align=(:left, :center), color=CLUSTER_COLORS[2], fontsize=20)

    strip = Axis(fig[2, 1]; xlabel="Point ID", xticks=ids,
        yticks=(collect(1:length(cuts)), ["τ = $t" for t in reverse(cuts)]),
        xgridvisible=false, ygridvisible=false, backgroundcolor=FIGURE_PAPER)
    hidespines!(strip, :t, :r, :l)
    xlims!(strip, 0.65, 5.7)
    ylims!(strip, 0.5, length(cuts) + 0.85)
    for (i, labels) in enumerate(reverse(partitions))
        scatter!(strip, ids, fill(i, length(ids)); color=CLUSTER_COLORS[labels], markersize=15)
        count = length(unique(labels))
        text!(strip, 5.30, i; text=string(count), align=(:center, :center), color=FIGURE_INK)
    end
    text!(strip, 5.30, length(cuts) + 0.57; text="Clusters", align=(:center, :center),
        color=FIGURE_INK, fontsize=13)
    rowsize!(fig.layout, 2, Fixed(100))
    return fig
end

function cloud_figure(points, graph, density, labels)
    xs, ys = first.(points), last.(points)
    segments = [Point2f(points[v]...) for e in edges(graph) for v in (src(e), dst(e))]
    fig = Figure(size=(790, 300), fontsize=16, backgroundcolor=FIGURE_PAPER)
    for (column, title) in enumerate(("Radius graph and kNN density", "Clusters after all eligible merges"))
        axis = Axis(fig[1, column]; title, xlabel="x", ylabel=column == 1 ? "y" : "",
            aspect=DataAspect(), xgridvisible=false, ygridvisible=false, backgroundcolor=FIGURE_PAPER)
        hidespines!(axis, :t, :r)
        xlims!(axis, -2.55, 2.55)
        ylims!(axis, -1.05, 1.05)
        linesegments!(axis, segments; color=("#776487", 0.33), linewidth=1)
        if column == 1
            markers = scatter!(axis, xs, ys; color=density, colormap=:viridis,
                markersize=13, strokecolor=FIGURE_PAPER, strokewidth=1)
            Colorbar(fig[2, column], markers; label="Density", vertical=false, height=10)
        else
            scatter!(axis, xs, ys; color=CLUSTER_COLORS[labels], markersize=13,
                strokecolor=FIGURE_PAPER, strokewidth=1)
        end
    end
    return fig
end
