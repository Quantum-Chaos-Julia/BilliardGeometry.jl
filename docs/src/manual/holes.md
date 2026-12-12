# [Holes and multiply connected domains](@id manual-holes)

```@meta
CurrentModule = BilliardGeometry
```

```@setup holes
using BilliardGeometry, StaticArrays
using CairoMakie, BilliardGeometryPlotting
CairoMakie.activate!(type = "png")
```

A [`MultiplyConnectedDomain`](@ref) is an outer region with holes removed.
Holes ([`AbsDomainHole`](@ref)) live in the full physical frame and are never
reconstructed by the symmetry registry of the billiard.

| Type | Description |
|:-----|:------------|
| [`DomainHole`](@ref) | one hole given by a domain |
| [`SymmetricHole`](@ref) | a hole with its own symmetry, built from a fundamental piece |
| [`SymmetrizedHoles`](@ref) | copies of a hole placed by a symmetry group |

## A rectangle with a hole

```@example holes
function rect_domain(x0, y0, x1, y1, id)
    p = (SVector(x0, y0), SVector(x1, y0), SVector(x1, y1), SVector(x0, y1))
    curves = AbsCurve[LineSegment(p[k], p[mod1(k + 1, 4)]; domain_id = id, segment_id = k) for k in 1:4]
    return SimpleDomain{Float64}(curves, collect(p), id)
end

outer = rect_domain(0.0, 0.0, 3.0, 2.0, 1)
hole  = DomainHole(rect_domain(1.0, 0.5, 1.5, 1.5, 2))
dom   = MultiplyConnectedDomain(outer, [hole], 1)
(genus = genus(dom), outer_curves = length(get_outer_boundary_curves(dom)),
 hole_curves = length(get_hole_boundary_curves(dom)), components = length(boundary_components(dom)))
```

```@example holes
fig = Figure(size = (500, 350))
plot_domain!(Axis(fig[1, 1]; aspect = DataAspect()), dom)
fig
```

Both the outer region and the holes are traversed counterclockwise, with the
region they bound on the left.

## Symmetric holes

The Sinai billiard builds its central disc as a [`SymmetricHole`](@ref) of a
`D₄`-symmetric piece. The symmetry group of a billiard with holes is the
subgroup of its registry that maps every hole onto itself
([`get_symmetry_group`](@ref), [`compatible_symmetries`](@ref)).

```@example holes
sinai = SinaiBilliard(1.0, 0.3)
annulus = AnnularBilliard(0.3, 0.2)
fig = Figure(size = (700, 350))
plot_domain!(Axis(fig[1, 1]; aspect = DataAspect(), title = "Sinai"), sinai)
plot_domain!(Axis(fig[1, 2]; aspect = DataAspect(), title = "Annular"), annulus)
fig
```

## Querying holes

* [`hole_domains`](@ref), [`hole_loop_count`](@ref), [`hole_leaves`](@ref), [`hole_domain_ids`](@ref)
* [`is_hole_curve`](@ref), [`boundary_component_is_hole`](@ref)
* [`get_outer_boundary_curves`](@ref), [`get_hole_boundary_curves`](@ref)
* [`full_boundary_components`](@ref), [`BoundaryComponentMap`](@ref)
* [`validate_holes`](@ref), [`symmetry_compatible`](@ref)

!!! info "TODO"
    Example of [`SymmetrizedHoles`](@ref) and of a hole made of several loops.
