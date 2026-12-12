# [Composite domains](@id manual-composite)

```@meta
CurrentModule = BilliardGeometry
```

```@setup composite
using BilliardGeometry, StaticArrays
using CairoMakie, BilliardGeometryPlotting
CairoMakie.activate!(type = "png")
```

A [`CompositeDomain`](@ref) is the union of several [`AbsSimpleDomain`](@ref)
subdomains, stored in `subdomains`. Neighbouring subdomains share a curve with
the [`Transparent`](@ref) boundary condition; transparent curves are internal and
are not part of the physical boundary.

The fundamental domain of the stadium is a quarter circle joined to a rectangle:

```@example composite
stadium = StadiumBilliard(0.5)
dom = stadium.fundamental_domain
typeof(dom), length(dom.subdomains)
```

```@example composite
fig = Figure(size = (700, 350))
ax1 = Axis(fig[1, 1]; aspect = DataAspect(), title = "fundamental domain")
plot_domain!(ax1, stadium; fundamental_only = true, print_labels = true)
ax2 = Axis(fig[1, 2]; aspect = DataAspect(), title = "full billiard")
plot_domain!(ax2, stadium)
fig
```

## Checking a composite domain

* [`verify_transparent_bcs`](@ref) checks that transparent curves are paired.
* [`is_connected`](@ref), [`is_closed`](@ref) and [`connect_curves`](@ref) check
  and order the curves of a boundary.
* [`print_component_junctions`](@ref) lists the junctions of the boundary components.

!!! info "TODO"
    Build a composite domain by hand (e.g. two polygons joined by a transparent
    edge) and show [`get_all_domains`](@ref) / [`get_domain`](@ref).

See also [`PolygonBilliard`](@ref), which builds a composite domain from
several polygon pieces.
