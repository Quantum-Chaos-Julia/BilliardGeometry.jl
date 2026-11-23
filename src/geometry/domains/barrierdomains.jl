################################################################################
############################### BARRIER DOMAINS ################################
################################################################################
# A zero-width barrier has no well-defined normal. The region is cut along the
# barrier into sectors in which every barrier face is an ordinary boundary edge
# (`SpecularReflection`) of a sector; the remaining part of the cut is a
# `Transparent` join or a `SymmetryWall`.
################################################################################

"""
    FreeEnd

Free tip of a [`Barrier`](@ref): the end lies in the interior of the region.
"""
struct FreeEnd end

"""
    AttachedEnd{T}(domain_id, segment_id, t)

End of a [`Barrier`](@ref) attached to an outer boundary curve.

## Attributes
* `domain_id::Int64`: `domain_id` of the outer curve.
* `segment_id::Int64`: `segment_id` of the outer curve.
* `t::T`: Parameter of the outer curve at which the barrier end lies.
"""
struct AttachedEnd{T<:Real}
    domain_id::Int64
    segment_id::Int64
    t::T
end

_barrier_end(::Type, ::FreeEnd) = FreeEnd()
_barrier_end(::Type{T}, e::AttachedEnd) where {T<:Real} = AttachedEnd{T}(e.domain_id, e.segment_id, T(e.t))

"""
    Barrier{T,C<:AbsCurve}

Zero-width wall with the Dirichlet condition on both faces.

## Attributes
* `curve::C`: Barrier curve in the full physical frame, `t ∈ [0,1]`, with boundary condition [`SpecularReflection`](@ref). Only [`LineSegment`](@ref) is implemented.
* `start_end`, `stop_end`: [`FreeEnd`](@ref) or [`AttachedEnd`](@ref) at `curve(curve, 0)` and `curve(curve, 1)`.
* `faces::Vector{Tuple{Int,Int}}`: `(domain_id, segment_id)` of the sector edges realizing the faces: two faces in the full frame, the stored half in an axis-reduced frame.
"""
struct Barrier{T<:Real, C<:AbsCurve}
    curve::C
    start_end::Union{FreeEnd,AttachedEnd{T}}
    stop_end::Union{FreeEnd,AttachedEnd{T}}
    faces::Vector{Tuple{Int,Int}}
end

"""
    Barrier(curve; faces, start_end = FreeEnd(), stop_end = FreeEnd()) → barrier::Barrier

Construct a [`Barrier`](@ref) from a [`LineSegment`](@ref) with
[`SpecularReflection`](@ref) boundary condition.

## Keyword arguments
* `faces` : Vector of `(domain_id, segment_id)` of the sector edges realizing the faces.
* `start_end`, `stop_end` : [`FreeEnd`](@ref) or [`AttachedEnd`](@ref).

## Throws
`ArgumentError` when `curve` is not a [`LineSegment`](@ref), has a boundary
condition other than `SpecularReflection`, has zero length, or `faces` is empty.
"""
function Barrier(curve::LineSegment{T}; faces, start_end = FreeEnd(), stop_end = FreeEnd()) where {T<:Real}
    curve.bc isa SpecularReflection || throw(ArgumentError("barrier curve must have a SpecularReflection boundary condition, got $(typeof(curve.bc))"))
    curve.length > zero(T) || throw(ArgumentError("barrier curve has zero length"))
    isempty(faces) && throw(ArgumentError("barrier requires at least one face"))
    return Barrier{T,typeof(curve)}(curve, _barrier_end(T, start_end), _barrier_end(T, stop_end), Tuple{Int,Int}[(Int(f[1]), Int(f[2])) for f in faces])
end

Barrier(curve::AbsCurve; kwargs...) = throw(ArgumentError("barriers are implemented for LineSegment only, got $(typeof(curve))"))

"""
    DomainWithBarrier{T} <: AbsCompositeDomain

Region containing zero-width [`Barrier`](@ref)s, stored as the union of the
sectors obtained by cutting along the barriers.

## Attributes
* `subdomains::Vector{AbsSimpleDomain}`: The non-overlapping sectors. Barrier faces are `SpecularReflection` edges, the rest of the cut is [`Transparent`](@ref) or a [`SymmetryWall`](@ref).
* `barriers::Vector{Barrier{T}}`: The barriers.
* `id::Int64`: Id of the domain.

## Description
Area, boundary queries and `is_inside` follow the composite behaviour of the
sectors: a zero-width barrier does not change the area, and a point is inside
when it lies in some sector.
"""
struct DomainWithBarrier{T<:Real} <: AbsCompositeDomain
    subdomains::Vector{AbsSimpleDomain}
    barriers::Vector{Barrier{T}}
    id::Int64
end

_domain_eltype(::DomainWithBarrier{T}) where {T} = T

_cross2(a, b) = a[1] * b[2] - a[2] * b[1]

function _find_sector_curve(subdomains, domain_id, segment_id)
    for sd in subdomains, crv in sd.boundary
        crv.domain_id == domain_id && crv.segment_id == segment_id && return crv
    end
    return nothing
end

function _validate_sectors(subdomains::Vector{AbsSimpleDomain})
    ids = [sd.id for sd in subdomains]
    allunique(ids) || throw(ArgumentError("sector ids are not unique: $ids"))
    seen = Set{Int}()
    for sd in subdomains
        curve_ids = Set{Int}(crv.domain_id for crv in sd.boundary)
        isdisjoint(seen, curve_ids) || throw(ArgumentError("curve domain_ids of sector $(sd.id) overlap those of another sector: $(sort!(collect(intersect(seen, curve_ids))))"))
        union!(seen, curve_ids)
        for crv in sd.boundary
            crv.bc isa Transparent && !(crv.bc.next_id in ids) && throw(ArgumentError("Transparent curve ($(crv.domain_id), $(crv.segment_id)) refers to missing sector $(crv.bc.next_id)"))
        end
    end
    for (i, sd) in enumerate(subdomains)
        pts = [curve(crv, t) for crv in sd.boundary for t in (0.0, 0.5)]
        sample = sum(pts) / length(pts)
        all(is_inside(sd, sample)) || continue
        for (j, other) in enumerate(subdomains)
            i == j && continue
            all(is_inside(other, sample)) && throw(ArgumentError("sectors $(sd.id) and $(other.id) overlap"))
        end
    end
    return nothing
end

function _validate_faces(subdomains, barrier::Barrier{T}, index) where {T}
    crv = barrier.curve
    L = crv.length
    atol = sqrt(eps(T)) * max(one(T), L)
    dir = (crv.pt1 - crv.pt0) / L
    nrm = SVector{2,T}(-dir[2], dir[1])
    faces = barrier.faces
    allunique(faces) || throw(ArgumentError("barrier $index has duplicate faces"))
    total = zero(T)
    signed = zero(T)
    for (domain_id, segment_id) in faces
        face = _find_sector_curve(subdomains, domain_id, segment_id)
        isnothing(face) && throw(ArgumentError("barrier $index: face ($domain_id, $segment_id) does not exist"))
        face isa LineSegment || throw(ArgumentError("barrier $index: face ($domain_id, $segment_id) is not a LineSegment"))
        face.bc isa SpecularReflection || throw(ArgumentError("barrier $index: face ($domain_id, $segment_id) must have a SpecularReflection boundary condition, got $(typeof(face.bc))"))
        s0 = dot(face.pt0 - crv.pt0, dir)
        s1 = dot(face.pt1 - crv.pt0, dir)
        (abs(dot(face.pt0 - crv.pt0, nrm)) <= atol && abs(dot(face.pt1 - crv.pt0, nrm)) <= atol &&
            min(s0, s1) >= -atol && max(s0, s1) <= L + atol) ||
            throw(ArgumentError("barrier $index: face ($domain_id, $segment_id) does not lie on the barrier curve"))
        total += face.length
        signed += s1 - s0
    end
    full = isapprox(total, 2L; atol) && abs(signed) <= atol
    half = isapprox(total, L; atol) && isapprox(abs(signed), L; atol)
    (full || half) || throw(ArgumentError("barrier $index: faces cover length $total with net direction $signed, expected twice the barrier length $(2L) (full frame) or the length $L (axis-reduced frame)"))
    return nothing
end

function _validate_attachments(subdomains, barrier::Barrier{T}, index) where {T}
    crv = barrier.curve
    face_ids = Set(barrier.faces)
    for (name, e, t) in (("start", barrier.start_end, 0), ("stop", barrier.stop_end, 1))
        e isa AttachedEnd || continue
        outer = _find_sector_curve(subdomains, e.domain_id, e.segment_id)
        isnothing(outer) && throw(ArgumentError("barrier $index: $name end is attached to missing curve ($(e.domain_id), $(e.segment_id))"))
        outer.bc isa SpecularReflection || throw(ArgumentError("barrier $index: $name end is attached to a curve that is not an outer wall"))
        (e.domain_id, e.segment_id) in face_ids && throw(ArgumentError("barrier $index: $name end is attached to one of its own faces"))
        zero(e.t) <= e.t <= one(e.t) || throw(ArgumentError("barrier $index: attachment parameter $(e.t) outside [0,1]"))
        is_overlaping(curve(outer, e.t), curve(crv, T(t))) || throw(ArgumentError("barrier $index: $name end does not lie on curve ($(e.domain_id), $(e.segment_id)) at t = $(e.t)"))
    end
    return nothing
end

function _segment_contact(a::LineSegment{T}, b::LineSegment{T2}) where {T,T2}
    p = a.pt0
    r = a.pt1 - p
    q = b.pt0
    s = b.pt1 - q
    den = _cross2(r, s)
    tol = sqrt(eps(float(promote_type(T, T2))))
    abs(den) <= tol * a.length * b.length && return nothing
    d = q - p
    t = _cross2(d, s) / den
    u = _cross2(d, r) / den
    (-tol <= t <= 1 + tol && -tol <= u <= 1 + tol) || return nothing
    return p + clamp(t, 0, 1) * r
end

function _collinear_overlap(a::LineSegment{T}, b::LineSegment{T2}) where {T,T2}
    P = float(promote_type(T, T2))
    atol = sqrt(eps(P)) * max(one(P), a.length)
    dir = (a.pt1 - a.pt0) / a.length
    nrm = SVector{2,P}(-dir[2], dir[1])
    (abs(dot(b.pt0 - a.pt0, nrm)) <= atol && abs(dot(b.pt1 - a.pt0, nrm)) <= atol) || return false
    s0 = dot(b.pt0 - a.pt0, dir)
    s1 = dot(b.pt1 - a.pt0, dir)
    return min(max(s0, s1), a.length) - max(min(s0, s1), zero(P)) > atol
end

function _validate_barrier_geometry(subdomains, barriers::Vector{Barrier{T}}) where {T}
    all_faces = Set{Tuple{Int,Int}}(f for b in barriers for f in b.faces)
    for (i, b) in enumerate(barriers)
        attached = [curve(b.curve, T(t)) for (t, e) in ((0, b.start_end), (1, b.stop_end)) if e isa AttachedEnd]
        for sd in subdomains, crv in sd.boundary
            (crv isa LineSegment && crv.bc isa SpecularReflection && !((crv.domain_id, crv.segment_id) in all_faces)) || continue
            pt = _segment_contact(b.curve, crv)
            isnothing(pt) && continue
            any(a -> is_overlaping(pt, a), attached) || throw(ArgumentError("barrier $i touches the outer wall ($(crv.domain_id), $(crv.segment_id)) away from an attached end"))
        end
        for t in (0.25, 0.5, 0.75)
            pt = curve(b.curve, T(t))
            any(sd -> all(is_inside(sd, pt)), subdomains) || throw(ArgumentError("barrier $i leaves the region"))
        end
        for j in (i + 1):length(barriers)
            other = barriers[j].curve
            (isnothing(_segment_contact(b.curve, other)) && !_collinear_overlap(b.curve, other)) || throw(ArgumentError("barriers $i and $j intersect"))
        end
    end
    return nothing
end

"""
    DomainWithBarrier(subdomains, barriers, id) → domain::DomainWithBarrier

Construct a [`DomainWithBarrier`](@ref) from hand-made sectors.

## Arguments
* `subdomains`: Vector of [`AbsSimpleDomain`](@ref), the sectors.
* `barriers`: Vector of [`Barrier`](@ref), all of the numeric type of the sectors.
* `id`: Id of the domain.

## Throws
`ArgumentError` when sector ids or curve `domain_id`s collide, a [`Transparent`](@ref)
curve refers to a missing sector, sectors overlap, a barrier face is missing, is
not a `SpecularReflection` [`LineSegment`](@ref) lying on the barrier curve, or
the faces do not cover the barrier twice (full frame) or once (axis-reduced
frame), an attachment is not on the named curve, a barrier touches an outer
`LineSegment` wall away from an attached end, leaves the region, or meets
another barrier. Coverage of the region by the sectors is not verified.
"""
function DomainWithBarrier(subdomains::AbstractVector, barriers::AbstractVector, id::Integer)
    sectors = AbsSimpleDomain[sd for sd in subdomains]
    isempty(sectors) && throw(ArgumentError("DomainWithBarrier requires at least one sector"))
    isempty(barriers) && throw(ArgumentError("DomainWithBarrier requires at least one barrier"))
    T = _domain_eltype(first(sectors))
    for (i, b) in enumerate(barriers)
        b isa Barrier{T} || throw(ArgumentError("barrier $i has type $(typeof(b)), expected Barrier{$T}"))
    end
    bs = Barrier{T}[b for b in barriers]
    _validate_sectors(sectors)
    for (i, b) in enumerate(bs)
        _validate_faces(sectors, b, i)
        _validate_attachments(sectors, b, i)
    end
    _validate_barrier_geometry(sectors, bs)
    return DomainWithBarrier{T}(sectors, bs, Int64(id))
end

"""
    is_inside(domain::DomainWithBarrier, pt::SVector{2}) → flag::Bool
    is_inside(domain::DomainWithBarrier, pts::AbstractArray) → flags::Vector{Bool}

`true` when `pt` lies in some sector. Points on a [`Transparent`](@ref) cut are
inside; points on a barrier follow the boundary-point convention of the sectors.
"""
is_inside(domain::DomainWithBarrier, pt::SVector{2,T}) where {T<:Real} = any(all(is_inside(sd, pt)) for sd in domain.subdomains)
is_inside(domain::DomainWithBarrier, pts::AbstractArray) = [is_inside(domain, pt) for pt in pts]
