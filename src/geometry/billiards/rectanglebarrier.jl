"""
    RectangleBarrierBilliard{T} <: AbsBilliard

Rectangle `[-a,a] × [-b,b]` with a zero-width Dirichlet barrier on the line
`x = 0` from the bottom wall `y = -b` up to the free tip `y = -b + h`. The
reflection about the `y` axis is the only symmetry, so the fundamental domain is
the right half `x ≥ 0`, a [`DomainWithBarrier`](@ref) of two sectors: the lower
one `[0,a] × [-b,-b+h]` whose left edge is the barrier face, and the upper one
`[0,a] × [-b+h,b]` whose left edge is a [`SymmetryWall`](@ref), joined by a
[`Transparent`](@ref) edge.

## Attributes
* `fundamental_domain::DomainWithBarrier{T}`: The right half with the barrier.
* `symmetries::SymmetryRegistry`: The single [`YAxisReflection`](@ref) with `sym_id = 1`.
"""
struct RectangleBarrierBilliard{T} <: AbsBilliard where T<:Real
    fundamental_domain::DomainWithBarrier{T}
    symmetries::SymmetryRegistry
end

"""
    RectangleBarrierBilliard(a = 1, b = a*(1+√5)/2; h = b) → billiard::RectangleBarrierBilliard
    RectangleBarrierBilliard(fundamental_domain::DomainWithBarrier, symmetries::SymmetryRegistry) → billiard::RectangleBarrierBilliard

Construct a [`RectangleBarrierBilliard`](@ref), or wrap a given fundamental
domain and symmetry registry.

## Arguments
* `a`: Half-width of the rectangle.
* `b`: Half-height of the rectangle, by default `a` times the golden mean.

## Keyword arguments
* `h = b` : Height of the barrier above the bottom wall.

## Throws
`ArgumentError` unless `a > 0`, `b > 0` and `0 < h < 2b`.
"""
function RectangleBarrierBilliard(a::Real = 1.0, b::Real = a * 2 / (1 + sqrt(5 * float(one(a)))); h::Real = b)
    T = float(promote_type(typeof(a), typeof(b), typeof(h)))
    a, b, h = T(a), T(b), T(h)
    (a > 0 && b > 0) || throw(ArgumentError("rectangle half-widths must be positive, got a = $a, b = $b"))
    (0 < h < 2b) || throw(ArgumentError("barrier height must satisfy 0 < h < 2b = $(2b), got h = $h"))
    symmetries = register_symmetries(YAxisReflection())
    outer = Polygon([[-a, -b], [a, -b], [a, b], [-a, b]], 1)
    barrier = LineSegment(SVector{2,T}(zero(T), -b), SVector{2,T}(zero(T), -b + h))
    return RectangleBarrierBilliard{T}(DomainWithBarrier(outer, barrier, symmetries[1]), symmetries)
end

function RectangleBarrierBilliard(fundamental_domain::DomainWithBarrier, symmetries::SymmetryRegistry)
    validate_barriers(fundamental_domain, symmetries)
    return RectangleBarrierBilliard{_domain_eltype(fundamental_domain)}(fundamental_domain, symmetries)
end
