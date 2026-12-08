"""
    RectangleBarrierBilliard{T} <: AbsBilliard

Rectangle `[-a,a] × [-b,b]` with a zero-width Dirichlet barrier on the line
`x = 0` from the bottom wall `y = -b` up to the free tip `y = -b + 2bh`, where
`h` is the barrier height as a fraction of the full height `2b`. The
reflection about the `y` axis is the only symmetry, so the fundamental domain is
the right half `x ≥ 0`, a [`DomainWithBarrier`](@ref) of two sectors: the lower
one `[0,a] × [-b,-b+2bh]` whose left edge is the barrier face, and the upper one
`[0,a] × [-b+2bh,b]` whose left edge is a [`SymmetryWall`](@ref), joined by a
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
    RectangleBarrierBilliard(h = 0.5; a = 1.0, b = a*2/(1+√5), shift = 0.0) → billiard::RectangleBarrierBilliard
    RectangleBarrierBilliard(fundamental_domain::DomainWithBarrier, symmetries::SymmetryRegistry) → billiard::RectangleBarrierBilliard

Construct a [`RectangleBarrierBilliard`](@ref), or wrap a given fundamental
domain and symmetry registry.

## Arguments
* `h`: Barrier height as a fraction of the full rectangle height `2b`, so the barrier spans `y ∈ [-b, -b + 2bh]`.

## Keyword arguments
* `a = 1.0`: Half-width of the rectangle.
* `b = a*2/(1+√5)`: Half-height of the rectangle.
* `shift = 0.0`: Displacement of the barrier to the right as a fraction of `a`, so the barrier sits on `x = shift*a`. `0` is the centered, `YAxisReflection`-symmetric case with the right half as fundamental domain; `0.5` is the middle of the right half. Any `shift > 0` breaks the symmetry, so the fundamental domain is the whole rectangle cut into two [`Transparent`](@ref)-joined sectors and the symmetry registry is empty.

## Throws
`ArgumentError` unless `a > 0`, `b > 0`, `0 < h < 1` and `0 ≤ shift < 1` (`shift = 1` would place the barrier on the right wall).
"""
function RectangleBarrierBilliard(h::Real = 0.5; a::Real = 1.0, b::Real = a * 2 / (1 + sqrt(5 * float(one(a)))), shift::Real = 0.0)
    T = float(promote_type(typeof(a), typeof(b), typeof(shift)))
    a, b, h, shift = T(a), T(b), T(h), T(shift)
    (a > 0 && b > 0) || throw(ArgumentError("rectangle half-widths must be positive, got a = $a, b = $b"))
    (0 < h < 1) || throw(ArgumentError("barrier height ratio must satisfy 0 < h < 1, got h = $h"))
    (0 <= shift < 1) || throw(ArgumentError("barrier shift ratio must satisfy 0 ≤ shift < 1, got shift = $shift"))
    return _rectangle_barrier(Val(iszero(shift)), a, b, h, shift)
end

function _rectangle_barrier(::Val{true}, a::T, b::T, h::T, shift::T) where {T<:Real}
    symmetries = register_symmetries(YAxisReflection())
    outer = Polygon([[-a, -b], [a, -b], [a, b], [-a, b]], 1)
    barrier = LineSegment(SVector{2,T}(zero(T), -b), SVector{2,T}(zero(T), -b + 2 * b * h))
    return RectangleBarrierBilliard{T}(DomainWithBarrier(outer, barrier, symmetries[1]), symmetries)
end

function _rectangle_barrier(::Val{false}, a::T, b::T, h::T, shift::T) where {T<:Real}
    symmetries = register_symmetries()
    outer = Polygon([[-a, -b], [a, -b], [a, b], [-a, b]], 1)
    x0 = shift * a
    barrier = LineSegment(SVector{2,T}(x0, -b), SVector{2,T}(x0, -b + 2 * b * h))
    return RectangleBarrierBilliard{T}(DomainWithBarrier(outer, barrier), symmetries)
end

function RectangleBarrierBilliard(fundamental_domain::DomainWithBarrier, symmetries::SymmetryRegistry)
    validate_barriers(fundamental_domain, symmetries)
    return RectangleBarrierBilliard{_domain_eltype(fundamental_domain)}(fundamental_domain, symmetries)
end
