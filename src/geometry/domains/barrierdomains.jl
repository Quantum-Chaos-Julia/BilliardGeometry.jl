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

################################################################################
############################### SECTOR SPLITTING ###############################
################################################################################
# Convex polygons are carried as vertex lists with one tag per outgoing edge:
# `:outer` (physical wall of the outer domain), `:chord` (edge on the barrier
# line or axis) and `:cut` (perpendicular cut through a tip).
################################################################################

function _convex_outer_polygon(outer::AbsSimpleDomain)
    T = _domain_eltype(outer)
    boundary = outer.boundary
    all(c -> c isa LineSegment, boundary) || throw(ArgumentError("sector splitting requires an outer domain bounded by LineSegments"))
    all(c -> c.bc isa SpecularReflection, boundary) || throw(ArgumentError("sector splitting requires every outer curve to have a SpecularReflection boundary condition"))
    n = length(boundary)
    verts = SVector{2,T}[SVector{2,T}(c.pt0) for c in boundary]
    for i in 1:n
        is_overlaping(boundary[i].pt1, boundary[mod1(i + 1, n)].pt0) || throw(ArgumentError("outer boundary is not a closed chain of curves"))
    end
    sum(_cross2(verts[i], verts[mod1(i + 1, n)]) for i in 1:n) > 0 || throw(ArgumentError("outer boundary must be traversed counterclockwise"))
    tol = sqrt(eps(T))
    for i in 1:n
        e1 = verts[mod1(i + 1, n)] - verts[i]
        e2 = verts[mod1(i + 2, n)] - verts[mod1(i + 1, n)]
        _cross2(e1, e2) >= -tol * norm(e1) * norm(e2) || throw(ArgumentError("sector splitting requires a convex outer domain"))
    end
    return verts, fill(:outer, n)
end

function _split_convex(verts::Vector{SVector{2,T}}, tags::Vector{Symbol}, origin::SVector{2,T}, dir::SVector{2,T}, breaks::Vector{T}, chord_tag::Symbol, atol::T) where {T<:Real}
    n = length(verts)
    d = T[_cross2(dir, v - origin) for v in verts]
    side = Int[abs(x) <= atol ? 0 : (x > 0 ? 1 : -1) for x in d]
    (1 in side && -1 in side) || return nothing
    pieces = Tuple{SVector{2,T},SVector{2,T},Symbol,Int}[]
    for i in 1:n
        j = mod1(i + 1, n)
        a, b = verts[i], verts[j]
        if side[i] * side[j] >= 0
            push!(pieces, (a, b, tags[i], side[i] == 0 ? side[j] : side[i]))
        else
            x = a + (b - a) * (d[i] / (d[i] - d[j]))
            push!(pieces, (a, x, tags[i], side[i]))
            push!(pieces, (x, b, tags[i], side[j]))
        end
    end
    np = length(pieces)
    starts = [k for k in 1:np if pieces[k][4] != pieces[mod1(k - 1, np)][4]]
    length(starts) == 2 || throw(ArgumentError("sector is not convex: the cutting line crosses its boundary more than twice"))
    return map((1, -1)) do s
        start = starts[findfirst(k -> pieces[k][4] == s, starts)]
        chain = [pieces[mod1(start + m, np)] for m in 0:(count(p -> p[4] == s, pieces) - 1)]
        p_in = chain[1][1]
        p_out = chain[end][2]
        chord = p_in - p_out
        len2 = dot(chord, chord)
        inner = Tuple{T,SVector{2,T}}[]
        for sb in breaks
            u = dot(origin + sb * dir - p_out, chord) / len2
            atol / sqrt(len2) < u < 1 - atol / sqrt(len2) && push!(inner, (u, p_out + u * chord))
        end
        sort!(inner; by = first)
        sector_verts = SVector{2,T}[p[1] for p in chain]
        push!(sector_verts, p_out)
        append!(sector_verts, SVector{2,T}[p[2] for p in inner])
        sector_tags = Symbol[p[3] for p in chain]
        append!(sector_tags, fill(chord_tag, length(inner) + 1))
        return (sector_verts, sector_tags)
    end
end

function _chord_extent(verts, tags, origin, dir)
    n = length(verts)
    return extrema(dot(p - origin, dir) for i in 1:n if tags[i] == :chord for p in (verts[i], verts[mod1(i + 1, n)]))
end

function _find_neighbor_sector(sectors, i, a, b)
    for (j, (verts, _)) in enumerate(sectors)
        j == i && continue
        n = length(verts)
        for e in 1:n
            is_overlaping(verts[e], b) && is_overlaping(verts[mod1(e + 1, n)], a) && return j
        end
    end
    return 0
end

function _barrier_frame(::Nothing, lines, ::Type{T}) where {T}
    origin = SVector{2,T}(lines[1].pt0)
    dir = SVector{2,T}(lines[1].pt1 - lines[1].pt0) / lines[1].length
    return origin, dir
end

function _barrier_frame(::AxisReflection{A}, lines, ::Type{T}) where {A,T}
    s, c = sincospi(T(A))
    nrm = SVector{2,T}(-s, c)
    tol = sqrt(eps(T))
    (nrm[1] < -tol || (abs(nrm[1]) <= tol && nrm[2] < 0)) && (nrm = -nrm)
    return zero(SVector{2,T}), SVector{2,T}(nrm[2], -nrm[1])
end

function _split_domain_with_barriers(outer::AbsSimpleDomain, curves::AbstractVector, id::Integer, sym::Union{Nothing,AxisReflection}, sector_id::Integer)
    isempty(curves) && throw(ArgumentError("at least one barrier is required"))
    all(c -> c isa LineSegment, curves) || throw(ArgumentError("barriers are implemented for LineSegment only"))
    T = _domain_eltype(outer)
    lines = LineSegment[c for c in curves]
    all(l -> l isa LineSegment{T}, lines) || throw(ArgumentError("barriers must have the numeric type $T of the outer domain"))
    verts, tags = _convex_outer_polygon(outer)
    atol = sqrt(eps(T)) * max(one(T), maximum(norm(v - verts[1]) for v in verts))
    if !isnothing(sym)
        for v in verts
            w = apply_symmetry(sym, v)
            any(u -> is_overlaping(u, w), verts) || throw(ArgumentError("the outer domain is not symmetric under $sym"))
        end
    end
    origin, dir = _barrier_frame(sym, lines, T)
    for l in lines, p in (l.pt0, l.pt1)
        abs(_cross2(dir, p - origin)) <= atol || throw(ArgumentError(isnothing(sym) ? "barriers are not collinear" : "barriers do not lie on the reflection axis"))
    end
    intervals = [minmax(dot(l.pt0 - origin, dir), dot(l.pt1 - origin, dir)) for l in lines]
    ordered = sort(intervals)
    for k in 2:length(ordered)
        ordered[k][1] - ordered[k - 1][2] > atol || throw(ArgumentError("barriers overlap or touch"))
    end
    breaks = T[x for iv in intervals for x in iv]
    split = _split_convex(verts, tags, origin, dir, breaks, :chord, T(atol))
    isnothing(split) && throw(ArgumentError("the barrier line does not cross the interior of the outer domain"))
    sectors = isnothing(sym) ? [split[1], split[2]] : [split[1]]
    s_lo, s_hi = _chord_extent(split[1][1], split[1][2], origin, dir)
    (ordered[1][1] >= s_lo - atol && ordered[end][2] <= s_hi + atol) || throw(ArgumentError("a barrier leaves the outer domain"))
    if !isnothing(sym)
        nrm = SVector{2,T}(-dir[2], dir[1])
        tips = sort!(T[x for iv in intervals for x in iv if s_lo + atol < x < s_hi - atol])
        for tip in tips
            cut_origin = origin + tip * dir
            next = typeof(sectors)()
            for (v, t) in sectors
                parts = _split_convex(v, t, cut_origin, nrm, T[], :cut, T(atol))
                isnothing(parts) ? push!(next, (v, t)) : append!(next, parts)
            end
            sectors = next
        end
        sort!(sectors; by = sec -> sum(dot(p - origin, dir) for p in sec[1]) / length(sec[1]))
    end
    faces = [Tuple{Int,Int}[] for _ in lines]
    sector_domains = AbsSimpleDomain[]
    for (i, (v, t)) in enumerate(sectors)
        n = length(v)
        bcs = AbsBoundaryCondition[]
        for e in 1:n
            a, b = v[e], v[mod1(e + 1, n)]
            if t[e] == :outer
                push!(bcs, SpecularReflection())
            elseif t[e] == :chord
                s = dot((a + b) / 2 - origin, dir)
                k = findfirst(iv -> iv[1] < s < iv[2], intervals)
                if !isnothing(k)
                    push!(bcs, SpecularReflection())
                    push!(faces[k], (i, e))
                elseif isnothing(sym)
                    push!(bcs, Transparent(_find_neighbor_sector(sectors, i, a, b)))
                else
                    push!(bcs, SymmetryWall(sym.sym_id, sector_id))
                end
            else
                push!(bcs, Transparent(_find_neighbor_sector(sectors, i, a, b)))
            end
        end
        push!(sector_domains, Polygon(v, i; bcs))
    end
    function barrier_end(p)
        s = dot(p - origin, dir)
        (abs(s - s_lo) <= atol || abs(s - s_hi) <= atol) || return FreeEnd()
        for (i, (v, t)) in enumerate(sectors), e in eachindex(v)
            t[e] == :outer || continue
            is_overlaping(v[mod1(e + 1, length(v))], p) && return AttachedEnd{T}(i, e, one(T))
            is_overlaping(v[e], p) && return AttachedEnd{T}(i, e, zero(T))
        end
        throw(ArgumentError("no outer wall found at the attachment point $p"))
    end
    barriers = Barrier{T}[Barrier(l; faces = faces[k], start_end = barrier_end(l.pt0), stop_end = barrier_end(l.pt1)) for (k, l) in enumerate(lines)]
    return DomainWithBarrier(sector_domains, barriers, id)
end

"""
    DomainWithBarrier(outer, barriers; id = 1) → domain::DomainWithBarrier

Cut a convex polygonal `outer` domain along the line of collinear `barriers`
into two sectors, one on each side of the line.

## Arguments
* `outer::AbsSimpleDomain`: Convex domain bounded by counterclockwise `SpecularReflection` [`LineSegment`](@ref)s.
* `barriers`: A [`LineSegment`](@ref) or a vector of collinear, disjoint `LineSegment`s with [`SpecularReflection`](@ref) boundary condition, inside `outer`.

## Keyword arguments
* `id = 1` : Id of the domain.

## Description
The sectors are [`Polygon`](@ref)s with ids `1` (left of the first barrier's
direction) and `2` (right). Each barrier contributes one `SpecularReflection`
face edge to either sector; the rest of the cut line, from a free tip to the
outer wall or between two barriers, is a [`Transparent`](@ref) edge. An end of a
barrier on the outer boundary becomes an [`AttachedEnd`](@ref), any other end a
[`FreeEnd`](@ref).

## Throws
`ArgumentError` when `outer` is not a convex counterclockwise polygon of
`SpecularReflection` line segments, the barriers are not collinear LineSegments of the
numeric type of `outer`, overlap, leave `outer`, or do not cross its interior.
"""
DomainWithBarrier(outer::AbsSimpleDomain, barriers::AbstractVector; id::Integer = 1) = _split_domain_with_barriers(outer, barriers, id, nothing, 0)
DomainWithBarrier(outer::AbsSimpleDomain, barrier::AbsCurve; id::Integer = 1) = DomainWithBarrier(outer, [barrier]; id)

"""
    DomainWithBarrier(outer, barriers, symmetry::AxisReflection; id = 1, sector_id = 2) → domain::DomainWithBarrier

Axis-reduced variant: the fundamental domain of `outer` under the reflection
`symmetry`, with `barriers` lying on its axis.

## Arguments
* `outer::AbsSimpleDomain`: Convex domain as above, invariant under `symmetry`.
* `barriers`: A [`LineSegment`](@ref) or vector of disjoint `LineSegment`s on the reflection axis.
* `symmetry::AxisReflection`: The registered reflection; its `sym_id` is stored in the [`SymmetryWall`](@ref) edges.

## Keyword arguments
* `id = 1` : Id of the domain.
* `sector_id = 2` : `sector_id` of the [`SymmetryWall`](@ref) edges.

## Description
The half of `outer` with positive normal component `n` (`n₁ > 0`, or `n₁ = 0`
and `n₂ > 0`) is kept: the right half for [`YAxisReflection`](@ref), the upper
half for [`XAxisReflection`](@ref). It is cut by a [`Transparent`](@ref) line
perpendicular to the axis through every free tip. Sectors whose axis edge lies
on a barrier have a `SpecularReflection` face there (one face per barrier, the
mirror image is not stored), the others a `SymmetryWall`.

## Throws
`ArgumentError` as for the full-frame method, and when `outer` is not
invariant under `symmetry` or a barrier is off the axis.
"""
DomainWithBarrier(outer::AbsSimpleDomain, barriers::AbstractVector, symmetry::AxisReflection; id::Integer = 1, sector_id::Integer = 2) = _split_domain_with_barriers(outer, barriers, id, symmetry, sector_id)
DomainWithBarrier(outer::AbsSimpleDomain, barrier::AbsCurve, symmetry::AxisReflection; id::Integer = 1, sector_id::Integer = 2) = DomainWithBarrier(outer, [barrier], symmetry; id, sector_id)
