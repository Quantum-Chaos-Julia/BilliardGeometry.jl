# [Barriers](@id manual-barriers)

```@meta
CurrentModule = BilliardGeometry
```

```@setup barriers
using BilliardGeometry, StaticArrays
using CairoMakie, BilliardGeometryPlotting
CairoMakie.activate!(type = "png")
```

A [`Barrier`](@ref) is a zero-thickness wall inside a domain. Its ends are either
free ([`FreeEnd`](@ref)) or attached to the boundary ([`AttachedEnd`](@ref)).
A [`DomainWithBarrier`](@ref) combines the subdomains and the barriers.

```@example barriers
b = RectangleBarrierBilliard(0.5)
fig = Figure(size = (500, 350))
plot_domain!(Axis(fig[1, 1]; aspect = DataAspect()), b)
fig
```

## Querying barriers

* [`get_barriers`](@ref), [`barrier_count`](@ref), [`barrier_curves`](@ref), [`barrier_faces`](@ref)
* [`is_barrier_curve`](@ref), [`barrier_domain_ids`](@ref), [`barrier_length`](@ref)
* [`barrier_tips`](@ref), [`barrier_attachments`](@ref), [`outer_boundary_components`](@ref)
* [`validate_barriers`](@ref)

!!! info "TODO"
    Explain barrier faces and how they appear in the boundary of the solvers.
