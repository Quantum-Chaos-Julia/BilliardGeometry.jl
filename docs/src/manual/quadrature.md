# [Boundary quadrature](@id manual-quadrature)

```@meta
CurrentModule = BilliardGeometry
```

```@setup quad
using BilliardGeometry
using CairoMakie
CairoMakie.activate!(type = "png")
```

Samplers ([`AbsSampler`](@ref)) return nodes in `t ∈ [0, 1]` and quadrature
weights through [`sample_points`](@ref).

| Sampler | Use |
|:--------|:----|
| [`LinearNodes`](@ref) | equidistant midpoints |
| [`GaussLegendreNodes`](@ref) | Gauss–Legendre on each segment |
| [`FourierNodes`](@ref) | periodic trapezoidal rule for smooth closed curves |

```@example quad
t, w = sample_points(GaussLegendreNodes(), 8)
```

## Kress grading

Corners spoil the convergence of boundary integral methods. The Kress
substitution clusters nodes at the ends of a segment:
[`kress_graded_nodes_data`](@ref) for a single panel,
[`multi_kress_graded_nodes_data`](@ref) for several corners.

```@example quad
fig = Figure(size = (600, 250))
ax = Axis(fig[1, 1]; xlabel = "t", yticksvisible = false, yticklabelsvisible = false)
for (j, s) in enumerate((LinearNodes(), GaussLegendreNodes()))
    t, _ = sample_points(s, 30)
    scatter!(ax, t, fill(j, length(t)); label = string(nameof(typeof(s))))
end
axislegend(ax; position = :rc)
fig
```

!!! info "TODO"
    Plot Kress-graded nodes for `q = 2, 3, 4` and explain [`with_kress_q_floor`](@ref).
