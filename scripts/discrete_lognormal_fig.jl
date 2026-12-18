using LaTeXStrings
using Distributions
using CairoMakie
using ColorSchemes


function make_bars(
    d::LogNormal,
    k::Int64,
    )
    
    boundaries = zeros(k+1)
    for i in 1:k
        boundaries[i+1] = quantile(d, i/k)
    end
    #boundaries[end] = 1.0
    boundaries[end] = 0.75

    midpoints = zeros(k)
    w = zeros(k)
    h = zeros(k)

    qs = Float64[]

    step = 0.5;
    for i in 1:k
        p = (i - step) / k
        q = quantile(d, p)
        push!(qs, q)
    end

    for i in 1:k
        midpoints[i] = (boundaries[i+1]+boundaries[i])/2 

        w[i] = boundaries[i+1] - boundaries[i]
        h[i] = 1 / (k*w[i])
    end

    return (qs, midpoints, h, w)
end

num_classes = 5


fig = Figure(size = (450, 250));

ax_top = Axis(fig[1,1],
	ylabel = L"\text{density}",
	#xlabel = L"\text{speciation rate}",
	topspinevisible = false,
	rightspinevisible = false,
	xgridvisible = false,
	ygridvisible = false,
    #title = L"\text{a) Speciation(}\hat{\lambda}_\text{small},\hat{\lambda}_\text{large},\sigma\text{)}"
);


ax_right = Axis(fig[2,2],
	xlabel = L"\text{density}",
	#xlabel = L"\text{extinction rate}",
	topspinevisible = false,
	rightspinevisible = false,
	xgridvisible = false,
	ygridvisible = false,
    #title = L"\text{a) Extinction(}\hat{\mu}_\text{small},\hat{\mu}_\text{large},\sigma\text{)}"
);

ax_middle = Axis(fig[2,1],
	ylabel = L"\text{extinction rate}",
	xlabel = L"\text{speciation rate}",
	topspinevisible = false,
	rightspinevisible = false,
	xgridvisible = false,
	ygridvisible = false,
);

hideydecorations!(ax_top, ticks = true, label = false)

d_speciation_small = LogNormal(log(0.3), 0.6)
d_speciation_large = LogNormal(log(0.1775), 0.6)

d_extinction_small = LogNormal(log(0.25), 0.6)
d_extinction_large = LogNormal(log(0.1505), 0.6)

red_colors = ["#FFDADC", "#FFB4B7", "#FF888E", "#FC555F", "#DA2034", "#A01021"][1:num_classes]
blue_colors = ["#DDECFF", "#BAD5FA", "#91BAEB", "#5E9BD8", "#007BC0", "#005893"][1:num_classes]

x = collect(range(0.0, 0.75; length = 500))

qs_sp_small, mid_sp_small, h_sp_small, w_sp_small = make_bars(d_speciation_small, num_classes)
qs_sp_large, mid_sp_large, h_sp_large, w_sp_large = make_bars(d_speciation_large, num_classes)

qs_ex_small, mid_ex_small, h_ex_small, w_ex_small = make_bars(d_extinction_small, num_classes)
qs_ex_large, mid_ex_large, h_ex_large, w_ex_large = make_bars(d_extinction_large, num_classes)

cols = reverse(collect(cgrad(:grays, k+4, categorical = true)))[3:end-2]

# top side
barplot!(ax_top, mid_sp_small, h_sp_small; width = w_sp_small, offset = 4, color = blue_colors, gap = 0, strokewidth = 1)
y = pdf.(d_speciation_small, x)
lines!(ax_top, x, y .+ 4, label = "continuous", color = :black)

barplot!(ax_top, mid_sp_large, h_sp_large; width = w_sp_large, color = red_colors, gap = 0, strokewidth = 1)
y = pdf.(d_speciation_large, x)
lines!(ax_top, x, y, label = "continuous", color = :black)

# right side
#barplot!(ax_right, mid_ex_small, h_ex_small; width = w_ex_small, offset = 4, color = blue_colors, gap = 0, strokewidth = 1, direction = :x)
for (m, h, w, c) in zip(mid_ex_small, h_ex_small, w_ex_small, blue_colors)
    barplot!(ax_right, m, h; width = w, offset = 4, color = Pattern("/"; linecolor = (:white, 0.8), backgroundcolor = c), gap = 0, strokewidth = 1, direction = :x)
end
pat = [Pattern('/', linecolor = :black, backgroundcolor = c) for c in blue_colors]
y = pdf.(d_extinction_small, x)
lines!(ax_right, y .+ 4, x, label = "continuous", color = :black)

#barplot!(ax_right, mid_ex_large, h_ex_large; width = w_ex_large, color = red_colors, gap = 0, strokewidth = 1, direction = :x)
for (m, h, w, c) in zip(mid_ex_large, h_ex_large, w_ex_large, red_colors)
    barplot!(ax_right, m, h; width = w, offset = 0, color = Pattern("/"; linecolor = (:white, 0.8), backgroundcolor = c), gap = 0, strokewidth = 1, direction = :x)
end
y = pdf.(d_extinction_large, x)
lines!(ax_right, y, x, label = "continuous", color = :black)

# middle plot
qs_small_x = Float64[]
qs_small_y = Float64[]
for (j, item_ex) in enumerate(qs_ex_small)
    for (i, item_sp) in enumerate(qs_sp_small)
        push!(qs_small_x, item_sp)
        push!(qs_small_y, item_ex)
    end
end

qs_large_x = Float64[]
qs_large_y = Float64[]
for (j, item_ex) in enumerate(qs_ex_large)
    for (i, item_sp) in enumerate(qs_sp_large)
        push!(qs_large_x, item_sp)
        push!(qs_large_y, item_ex)
    end
end



linkxaxes!(ax_middle, ax_top)
linkyaxes!(ax_middle, ax_right)

hidexdecorations!(ax_top)
hideydecorations!(ax_right)
hidexdecorations!(ax_right, label = false)

hidedecorations!(ax_middle, label = false)

#scatter!(ax_middle, midpoints_small_x, midpoints_small_y, markersize = 4, color = :blue)
scatter!(ax_middle, qs_small_x, qs_small_y, markersize = 6, color = "#005893")


arrows2d!(ax_middle, 
    #midpoints_large_x, midpoints_large_y, 
    #midpoints_small_x .- midpoints_large_x, midpoints_small_y .- midpoints_large_y,
    qs_small_x, qs_small_y,
    qs_large_x .- qs_small_x, qs_large_y .- qs_small_y,
    color = (:black, 0.4),
    tipwidth = 5,
    tiplength = 5,
    shaftwidth = 2,
    minshaftlength = 0,
    )

colgap!(fig.layout, 8)
rowgap!(fig.layout, 8)

rowsize!(fig.layout, 1, Relative(0.4))
colsize!(fig.layout, 2, Relative(0.4))


text!(ax_top, 0.4, 1.0; text = L"\text{large fruit}")
text!(ax_top, 0.4, 5.7; text = L"\text{small fruit}")

text!(ax_right, 3.0, 0.32; text = L"\text{large fruit}", rotation = π/2.0)
text!(ax_right, 6.8, 0.32; text = L"\text{small fruit}", rotation = π/2.0)

fig

save("figures/lognormal_bivariate_trait.pdf", fig)