################################################################################
############################## BARRIER QUERIES #################################
################################################################################
# Accessors and boundary routines for domains and billiards containing
# zero-width barriers ([`DomainWithBarrier`](@ref)). Every accessor is also
# defined for domains and billiards without barriers, where it returns an empty
# result, `false` or `0`.
################################################################################

"""
    get_barriers(domain::AbsDomain) → barriers::Vector{Barrier}
    get_barriers(billiard::AbsBilliard) → barriers::Vector{Barrier}

The [`Barrier`](@ref)s of `domain`/`billiard`; empty without barriers.
"""
get_barriers(::AbsDomain) = Barrier[]
get_barriers(domain::DomainWithBarrier) = domain.barriers
get_barriers(billiard::B) where {B<:AbsBilliard} = get_barriers(billiard.fundamental_domain)

"""
    barrier_count(domain) → n::Int

Number of barriers of a domain or billiard.
"""
barrier_count(x::Union{AbsDomain,AbsBilliard}) = length(get_barriers(x))

"""
    barrier_curves(domain) → curves::Vector{AbsCurve}

Barrier curves in the full physical frame, one per barrier.
"""
barrier_curves(x::Union{AbsDomain,AbsBilliard}) = AbsCurve[b.curve for b in get_barriers(x)]

"""
    barrier_faces(domain) → faces::Vector{AbsCurve}

The sector edges realizing the barrier faces, barrier after barrier in the order
of `Barrier.faces`: two per barrier in the full frame, one in an axis-reduced frame.
"""
barrier_faces(::AbsDomain) = AbsCurve[]
function barrier_faces(domain::DomainWithBarrier)
    faces = AbsCurve[]
    for b in domain.barriers, (domain_id, segment_id) in b.faces
        push!(faces, _find_sector_curve(domain.subdomains, domain_id, segment_id))
    end
    return faces
end
barrier_faces(billiard::B) where {B<:AbsBilliard} = barrier_faces(billiard.fundamental_domain)

"""
    is_barrier_curve(domain, crv::AbsCurve) → flag::Bool

`true` when `crv` is a barrier face edge of `domain`, identified by its
`(domain_id, segment_id)`.
"""
is_barrier_curve(::AbsDomain, ::AbsCurve) = false
is_barrier_curve(domain::DomainWithBarrier, crv::AbsCurve) = any((crv.domain_id, crv.segment_id) in b.faces for b in domain.barriers)
is_barrier_curve(billiard::B, crv::AbsCurve) where {B<:AbsBilliard} = is_barrier_curve(billiard.fundamental_domain, crv)

"""
    barrier_domain_ids(domain) → ids::Vector{Int}

Sorted `domain_id`s of the sectors that contain a barrier face edge.
"""
barrier_domain_ids(::AbsDomain) = Int[]
barrier_domain_ids(domain::DomainWithBarrier) = sort!(collect(Set{Int}(f[1] for b in domain.barriers for f in b.faces)))
barrier_domain_ids(billiard::B) where {B<:AbsBilliard} = barrier_domain_ids(billiard.fundamental_domain)

"""
    barrier_length(domain) → L::Real

Total length of the barrier curves, every barrier counted once; `0` without barriers.
"""
barrier_length(::AbsDomain) = 0
barrier_length(domain::DomainWithBarrier) = sum(b.curve.length for b in domain.barriers)
barrier_length(billiard::B) where {B<:AbsBilliard} = barrier_length(billiard.fundamental_domain)

"""
    barrier_tips(domain) → tips::Vector{SVector{2}}

Points of the free ends ([`FreeEnd`](@ref)) of the barriers. In an axis-reduced
frame the condition on the axis changes from [`SpecularReflection`](@ref) to
[`SymmetryWall`](@ref) at these points.
"""
barrier_tips(::AbsDomain) = SVector{2,Float64}[]
function barrier_tips(domain::DomainWithBarrier{T}) where {T}
    tips = SVector{2,T}[]
    for b in domain.barriers
        b.start_end isa FreeEnd && push!(tips, SVector{2,T}(curve(b.curve, zero(T))))
        b.stop_end isa FreeEnd && push!(tips, SVector{2,T}(curve(b.curve, one(T))))
    end
    return tips
end
barrier_tips(billiard::B) where {B<:AbsBilliard} = barrier_tips(billiard.fundamental_domain)

_attachment_type(::Type{T}) where {T} = @NamedTuple{barrier::Int, which::Symbol, domain_id::Int64, segment_id::Int64, t::T, point::SVector{2,T}}

"""
    barrier_attachments(domain) → attachments::Vector{NamedTuple}

One entry per [`AttachedEnd`](@ref) with fields `barrier` (index), `which`
(`:start` or `:stop`), `domain_id`, `segment_id` and `t` of the outer curve, and
the `point` of the attachment.
"""
barrier_attachments(::AbsDomain) = _attachment_type(Float64)[]
function barrier_attachments(domain::DomainWithBarrier{T}) where {T}
    attachments = _attachment_type(T)[]
    for (i, b) in enumerate(domain.barriers)
        for (which, e, t) in ((:start, b.start_end, zero(T)), (:stop, b.stop_end, one(T)))
            e isa AttachedEnd || continue
            push!(attachments, (barrier = i, which = which, domain_id = e.domain_id, segment_id = e.segment_id, t = e.t, point = SVector{2,T}(curve(b.curve, t))))
        end
    end
    return attachments
end
barrier_attachments(billiard::B) where {B<:AbsBilliard} = barrier_attachments(billiard.fundamental_domain)

"""
    genus(domain::DomainWithBarrier) → n::Int

Number of free barriers, those with a [`FreeEnd`](@ref) at both ends: each adds a
boundary loop. Attached barriers and chords leave the genus unchanged.
"""
genus(domain::DomainWithBarrier) = count(b -> b.start_end isa FreeEnd && b.stop_end isa FreeEnd, domain.barriers)

_barrier_loops(curves) = _merge_chains!(_chain_curves(curves; leftmost = true); skip_closed = true)

_physical_sector_curves(domain::DomainWithBarrier) = AbsCurve[c for sd in domain.subdomains for c in sd.boundary if c.bc isa SpecularReflection]

"""
    boundary_components(domain::DomainWithBarrier) → components::Vector{Vector{AbsCurve}}

Physical boundary loops of the sectors, barrier faces included. An attached
barrier lies on the single outer loop, traversed up one face and down the other;
a free barrier gives a separate loop of its two faces; a chord splits the
outer loop in two. At a point where several curves continue the traversal, the
one keeping the region on the left is taken.
"""
boundary_components(domain::DomainWithBarrier) = _barrier_loops(_physical_sector_curves(domain))

"""
    get_boundary_curves(domain::DomainWithBarrier) → curves::Vector{AbsCurve}

The loops of [`boundary_components`](@ref) one after the other.
"""
get_boundary_curves(domain::DomainWithBarrier) = reduce(vcat, boundary_components(domain))

boundary_component_is_hole(domain::DomainWithBarrier) = fill(false, length(boundary_components(domain)))

function geometric_boundary_components(domain::DomainWithBarrier)
    return _barrier_loops(AbsCurve[c for sd in domain.subdomains for c in sd.boundary if _is_exterior_curve(c)])
end

"""
    outer_boundary_components(domain) → (curves, junctions)
    outer_boundary_components(billiard) → (curves, junctions)

Loops of the physical outer boundary of a domain with barriers: the physical
curves of the sectors without the barrier face edges, [`Transparent`](@ref) cuts
excluded. `curves[l]` is the `l`-th loop in traversal order, closed in the full
frame and the half outer boundary, an open chain, in an axis-reduced frame.
`junctions[l]` lists the indices `j` for which curves `j` and `j+1` (periodically
for a closed loop) join at the attachment point of a barrier.

Without barriers `curves` is the single outer boundary of [`get_outer_boundary_curves`](@ref)
and `junctions` is empty.
"""
outer_boundary_components(domain::AbsDomain) = (curves = [get_outer_boundary_curves(domain)], junctions = [Int[]])
function outer_boundary_components(domain::DomainWithBarrier{T}) where {T}
    faces = Set{Tuple{Int,Int}}(f for b in domain.barriers for f in b.faces)
    outer = AbsCurve[c for c in _physical_sector_curves(domain) if !((c.domain_id, c.segment_id) in faces)]
    loops = _barrier_loops(outer)
    points = SVector{2,T}[a.point for a in barrier_attachments(domain)]
    junctions = map(loops) do loop
        n = length(loop)
        closed = _chain_is_closed(loop)
        Int[j for j in 1:(closed ? n : n - 1) if any(p -> is_overlaping(p, curve(loop[j], 1.0)), points)]
    end
    return (curves = loops, junctions = junctions)
end
outer_boundary_components(billiard::B) where {B<:AbsBilliard} = outer_boundary_components(billiard.fundamental_domain)

function _set_curve_bc(domain::DomainWithBarrier, domain_id, segment_id, bc::AbsBoundaryCondition)
    if !(bc isa SpecularReflection) && any((domain_id, segment_id) in b.faces for b in domain.barriers)
        throw(ArgumentError("barrier face ($domain_id, $segment_id) must keep a SpecularReflection boundary condition, got $(typeof(bc))"))
    end
    for (i, sd) in enumerate(domain.subdomains)
        new_sd = _set_curve_bc(sd, domain_id, segment_id, bc)
        isnothing(new_sd) && continue
        return @set domain.subdomains[i] = new_sd
    end
    return nothing
end

"""
    validate_barriers(domain::AbsDomain, registry::SymmetryRegistry) → nothing

Check that the barriers of `domain` are compatible with the symmetry `registry`
of the billiard. An empty registry is always accepted. A nonempty registry must
hold a single reflection ([`AxisReflection`](@ref)) whose axis contains every
barrier, and `domain` must be the axis-reduced frame (one face per barrier).
Rotations, several generators and off-axis barriers are rejected. Domains
without barriers pass unchecked.

## Arguments
* `domain`: Domain whose barriers are checked.
* `registry`: Symmetry registry of the billiard.

## Returns
* `nothing` when the registry is compatible.

## Throws
`ArgumentError` naming the offending registry element or barrier.
"""
validate_barriers(::AbsDomain, ::SymmetryRegistry) = nothing
function validate_barriers(domain::DomainWithBarrier{T}, registry::SymmetryRegistry) where {T}
    isempty(registry) && return nothing
    length(registry) == 1 || throw(ArgumentError("a billiard with barriers supports at most one reflection, got $(length(registry)) symmetry elements"))
    sym = first(registry)
    sym isa AxisReflection || throw(ArgumentError("a billiard with barriers requires an axis reflection, got $(typeof(sym))"))
    A = typeof(sym).parameters[1]
    dir = SVector{2,T}(cospi(T(A)), sinpi(T(A)))
    for (i, b) in enumerate(domain.barriers)
        p0, p1 = SVector{2,T}(curve(b.curve, zero(T))), SVector{2,T}(curve(b.curve, one(T)))
        atol = sqrt(eps(T)) * max(one(T), b.curve.length)
        (abs(p0[1] * dir[2] - p0[2] * dir[1]) <= atol && abs(p1[1] * dir[2] - p1[2] * dir[1]) <= atol) ||
            throw(ArgumentError("barrier $i does not lie on the axis of $(typeof(sym))"))
        length(b.faces) == 1 || throw(ArgumentError("barrier $i has $(length(b.faces)) faces; a billiard with a reflection symmetry needs the axis-reduced frame with one face per barrier"))
    end
    return nothing
end
validate_barriers(billiard::B) where {B<:AbsBilliard} = validate_barriers(billiard.fundamental_domain, billiard.symmetries)
