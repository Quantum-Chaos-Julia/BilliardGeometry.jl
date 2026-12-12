# [Domains](@id manual-domains)

```@meta
CurrentModule = BilliardGeometry
```

```@setup domains
using BilliardGeometry, StaticArrays
using CairoMakie, BilliardGeometryPlotting
CairoMakie.activate!(type = "png")
```

A domain ([`AbsDomain`](@ref)) is a planar region bounded by curves. Curves of
a domain are traversed counterclockwise, with the region on the left.

## Simple domains

| Type | Description |
|:-----|:------------|
| [`Polygon`](@ref) | polygon from a list of corners |
| [`CircleWedge`](@ref) | circular sector |
| [`PolarDomain`](@ref) | region bounded by a polar curve |
| [`SimpleDomain`](@ref) | any closed list of curves |

```@example domains
tri = Polygon([[0.0, 0.0], [1.0, 0.0], [0.0, 1.0]], 1)
area(tri), is_inside(tri, SVector(0.2, 0.2)), is_inside(tri, SVector(0.8, 0.8))
```

```@example domains
fig = Figure(size = (450, 400))
ax = Axis(fig[1, 1]; aspect = DataAspect())
plot_domain!(ax, tri)
fig
```

## Building a `SimpleDomain` from curves

```@example domains
l1 = LineSegment([0.5, 0.0], [1.0, 0.0]; segment_id = 1)
l2 = LineSegment([1.0, 0.0], [1.0, 1.0]; segment_id = 2)
l3 = LineSegment([1.0, 1.0], [0.0, 1.0]; segment_id = 3)
l4 = LineSegment([0.0, 1.0], [0.0, 0.5]; segment_id = 4)
bite = CircleSegment(0.5, -pi / 2, pi / 2, [0.0, 0.0]; orientation = -1, segment_id = 5)
corners = SVector{2,Float64}[[0.5, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0], [0.0, 0.5]]
bitten = SimpleDomain{Float64}(AbsCurve[l1, l2, l3, l4, bite], corners, 1)
area(bitten) ≈ 1 - pi / 16
```

## Querying domains

* [`get_boundary_curves`](@ref), [`get_all_curves`](@ref), [`get_curve`](@ref)
* [`boundary_components`](@ref), [`geometric_boundary_components`](@ref)
* [`area`](@ref), [`corner_angles`](@ref), [`genus`](@ref), [`is_inside`](@ref)

!!! info "TODO"
    Explain `domain_id` / `segment_id` numbering and [`reset_ids!`](@ref).
