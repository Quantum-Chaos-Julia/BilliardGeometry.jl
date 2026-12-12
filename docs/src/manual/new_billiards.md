# [Creating new billiards](@id manual-new-billiards)

```@meta
CurrentModule = BilliardGeometry
```

```@setup newb
using BilliardGeometry, StaticArrays
using CairoMakie, BilliardGeometryPlotting
CairoMakie.activate!(type = "png")
```

## Quick: `PolygonBilliard` and `PolarBilliard`

Polygons and polar shapes need no new type.

```@example newb
kite = PolygonBilliard([SVector(0.0, 0.0), SVector(1.0, 0.3), SVector(1.2, 1.0), SVector(0.2, 0.8)])
polar = PolarBilliard([0.0, 0.0, 0.0, 0.3])
fig = Figure(size = (700, 350))
plot_domain!(Axis(fig[1, 1]; aspect = DataAspect()), kite)
plot_domain!(Axis(fig[1, 2]; aspect = DataAspect()), polar)
fig
```

## A new billiard type

A billiard is a struct subtyping [`AbsBilliard`](@ref) with the fields
`fundamental_domain` and `symmetries`:

```@example newb
struct HalfDiscBilliard{T} <: AbsBilliard
    fundamental_domain::SimpleDomain{T}
    symmetries::SymmetryRegistry
end

function HalfDiscBilliard(R::T = 1.0) where {T<:Real}
    arc  = CircleSegment(R, T(pi), zero(T), zero(T), zero(T); segment_id = 1)
    wall = LineSegment(SVector(-R, zero(T)), SVector(R, zero(T)); segment_id = 2)
    dom = SimpleDomain{T}(AbsCurve[arc, wall], SVector{2,T}[SVector(R, zero(T)), SVector(-R, zero(T))], 1)
    return HalfDiscBilliard{T}(dom, register_symmetries())
end

b = HalfDiscBilliard()
area(b) ≈ pi / 2
```

## Symmetry-reduced billiards

To exploit a symmetry, store only the fundamental domain, close it with
[`SymmetryWall`](@ref) curves whose identifiers refer to the registry, and pass
the registry. [`full_boundary`](@ref) then reconstructs the physical boundary.

!!! info "TODO"
    Worked example of a `D₂`-reduced billiard, the `SymmetryWall(sym_id, ...)`
    convention and a checklist (orientation, closure, `verify_transparent_bcs`,
    `log_billiard`).

## Checklist

* Curves counterclockwise, region on the left; `orientation = -1` for inverted curves.
* Unique `domain_id`/`segment_id` per curve ([`reset_ids!`](@ref)).
* Boundary closed ([`is_closed`](@ref)) and transparent joins paired ([`verify_transparent_bcs`](@ref)).
* [`area`](@ref) and [`corner_angles`](@ref) give the expected values.
