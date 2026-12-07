# Unit tests for the barrier queries and boundary routines of domains with zero-width barriers:
#   src/geometry/barriers.jl        (get_barriers, barrier_count, barrier_curves, barrier_faces, is_barrier_curve, barrier_domain_ids,
#                                    barrier_length, barrier_tips, barrier_attachments, genus, boundary_components, get_boundary_curves,
#                                    boundary_component_is_hole, geometric_boundary_components, outer_boundary_components,
#                                    _barrier_loops, _physical_sector_curves, _set_curve_bc)
#   src/geometry/boundarytypes.jl   (update_boundary_condition for a DomainWithBarrier)
#   src/geometry/boundarycomponents.jl, area.jl (corner_angles with a barrier: a U-turn at a barrier tip has interior angle 2 pi)
# Reference objects: RectangleBarrierBilliard(1/3; a = 1.0, b = 1.5), the rectangle [-1,1] x [-3/2,3/2] with a barrier on x = 0 from the
# bottom wall to y = -1/2, reduced to the right half (a = 1, b = 3/2); and full-frame DomainWithBarrier built on the square
# [-1,1]^2 with an attached barrier (0,-1)->(0,0), a free barrier (-1/2,0)->(1/2,0), a chord (-1,0)->(1,0) and a diagonal
# (-1,-1)->(0,0), and a domain with two collinear barriers. Reference quantities are analytic (barrier lengths, tips, attachment
# points, genus = number of free barriers, loop closure, corner angles, the Weyl corner constant sum (pi^2 - a^2) / (24 pi a) = 5/16
# for the reduced billiard) or observed values of a run (loop sizes, junction indices, sector/segment ids). Billiards without
# barriers return empty results, 0 or false. No eigen-solves occur. Helper functions use the prefix `bq_`.

using StaticArrays: SVector
using BilliardGeometry: _barrier_loops, _physical_sector_curves, _set_curve_bc, _find_sector_curve, _chain_is_closed, _component_corner_angles

const BQ_ANGLE_ATOL = 1e-12

bq_outer(::Type{T} = Float64) where {T} = Polygon([T[-1, -1], T[1, -1], T[1, 1], T[-1, 1]], 1)

# Full-frame domains on the square [-1,1]^2.
bq_attached(::Type{T} = Float64) where {T} = DomainWithBarrier(bq_outer(T), LineSegment(T[0, -1], T[0, 0]))
bq_free(::Type{T} = Float64) where {T} = DomainWithBarrier(bq_outer(T), LineSegment(T[-1//2, 0], T[1//2, 0]))
bq_chord(::Type{T} = Float64) where {T} = DomainWithBarrier(bq_outer(T), LineSegment(T[-1, 0], T[1, 0]))
bq_diagonal(::Type{T} = Float64) where {T} = DomainWithBarrier(bq_outer(T), LineSegment(T[-1, -1], T[0, 0]))
# One free barrier (length 0.6) and one barrier attached to the bottom wall (length 0.5), both on x = 0.
bq_two(::Type{T} = Float64) where {T} = DomainWithBarrier(bq_outer(T), [LineSegment(T[0, 1//5], T[0, 4//5]), LineSegment(T[0, -1], T[0, -1//2])])
# Two free barriers on x = 0.
bq_two_free(::Type{T} = Float64) where {T} = DomainWithBarrier(bq_outer(T), [LineSegment(T[0, -4//5], T[0, -2//5]), LineSegment(T[0, 1//5], T[0, 4//5])])

bq_rb(::Type{T} = Float64) where {T} = RectangleBarrierBilliard(T(1) / 3; a = T(1), b = T(3) / 2)

# Sorted loop sizes of a vector of loops.
bq_sizes(loops) = sort(length.(loops))
# Segment ids (domain_id, segment_id) of a vector of curves.
bq_ids(curves) = [(c.domain_id, c.segment_id) for c in curves]

# All cyclic shifts of `v` and of its reverse: deterministic input orderings.
bq_orderings(v) = vcat([circshift(v, k) for k in 0:length(v)-1], [circshift(reverse(v), k) for k in 0:length(v)-1])

@testset "get_barriers" begin
    b = bq_rb()
    dom = b.fundamental_domain
    @test get_barriers(dom) === dom.barriers
    @test get_barriers(b) === dom.barriers
    @test get_barriers(dom) isa Vector{<:Barrier}
    @test length(get_barriers(bq_two())) == 2
    @test get_barriers(bq_two(Float32)) isa Vector{Barrier{Float32}}

    # without barriers: an empty Vector{Barrier}
    for x in (RectangleBilliard(1.0, 0.6), RectangleBilliard(1.0, 0.6).fundamental_domain, StadiumBilliard(1.0), AnnularBilliard(0.3, 0.1))
        @test get_barriers(x) isa Vector{Barrier}
        @test isempty(get_barriers(x))
    end
end

@testset "barrier_count" begin
    @test barrier_count(bq_rb()) == 1
    @test barrier_count(bq_rb().fundamental_domain) == 1
    @test barrier_count(bq_attached()) == 1
    @test barrier_count(bq_chord()) == 1
    @test barrier_count(bq_two()) == 2
    @test barrier_count(bq_two_free()) == 2
    @test barrier_count(bq_attached(Float32)) == 1
    @test barrier_count(RectangleBilliard(1.0, 0.6)) == 0
    @test barrier_count(StadiumBilliard(1.0)) == 0
    @test barrier_count(AnnularBilliard(0.3, 0.1)) == 0
    @test barrier_count(AnnularBilliard(0.3, 0.1).fundamental_domain) == 0
end

@testset "barrier_curves" begin
    b = bq_rb()
    crvs = barrier_curves(b)
    @test crvs isa Vector{AbsCurve}
    @test length(crvs) == 1
    @test crvs[1] === only(b.fundamental_domain.barriers).curve
    @test barrier_curves(b.fundamental_domain)[1] === crvs[1]
    # the barrier x = 0, y in [-3/2, -1/2] of the full frame
    @test crvs[1].pt0 ≈ SVector(0.0, -1.5)
    @test crvs[1].pt1 ≈ SVector(0.0, -0.5)
    @test length(barrier_curves(bq_two())) == 2
    @test barrier_curves(bq_free(Float32))[1].length isa Float32
    # without barriers
    @test barrier_curves(RectangleBilliard(1.0, 0.6)) isa Vector{AbsCurve}
    @test isempty(barrier_curves(RectangleBilliard(1.0, 0.6)))
    @test isempty(barrier_curves(StadiumBilliard(1.0).fundamental_domain))
end

@testset "barrier_faces" begin
    # axis-reduced frame: one face, the lower sector edge (2,1) on the axis x = 0, of the length of the barrier
    b = bq_rb()
    faces = barrier_faces(b)
    @test faces isa Vector{AbsCurve}
    @test length(faces) == 1
    @test (faces[1].domain_id, faces[1].segment_id) == (2, 1)
    @test faces[1] === _find_sector_curve(b.fundamental_domain.subdomains, 2, 1)
    @test faces[1].length ≈ 1.0
    @test faces[1].pt0[1] == 0.0 && faces[1].pt1[1] == 0.0
    @test faces[1].bc isa SpecularReflection
    @test length(barrier_faces(b.fundamental_domain)) == 1

    # full frame: two faces per barrier, each as long as the barrier
    for dom in (bq_attached(), bq_free(), bq_chord(), bq_diagonal())
        faces = barrier_faces(dom)
        @test length(faces) == 2
        @test all(f -> f.bc isa SpecularReflection, faces)
        @test all(f -> f.length ≈ barrier_length(dom), faces)
        @test bq_ids(faces) == [f for b in dom.barriers for f in b.faces]
    end
    # barrier after barrier
    @test length(barrier_faces(bq_two())) == 4
    @test length(barrier_faces(bq_attached(Float32))) == 2

    # without barriers
    @test barrier_faces(RectangleBilliard(1.0, 0.6)) isa Vector{AbsCurve}
    @test isempty(barrier_faces(RectangleBilliard(1.0, 0.6)))
    @test isempty(barrier_faces(AnnularBilliard(0.3, 0.1).fundamental_domain))
end

@testset "is_barrier_curve" begin
    # exactly the barrier faces are flagged, among all sector curves
    b = bq_rb()
    sector_curves = [c for sd in b.fundamental_domain.subdomains for c in sd.boundary]
    flagged = [c for c in sector_curves if is_barrier_curve(b, c)]
    @test length(flagged) == 1
    @test flagged[1] === barrier_faces(b)[1]
    @test is_barrier_curve(b.fundamental_domain, flagged[1])
    for dom in (bq_attached(), bq_free(), bq_chord(), bq_diagonal(), bq_two())
        sector_curves = [c for sd in dom.subdomains for c in sd.boundary]
        @test count(c -> is_barrier_curve(dom, c), sector_curves) == 2 * barrier_count(dom)
        @test all(f -> is_barrier_curve(dom, f), barrier_faces(dom))
        # Transparent cuts and outer walls are not barrier curves
        @test !any(c -> is_barrier_curve(dom, c), [c for c in sector_curves if c.bc isa Transparent])
    end
    @test count(c -> is_barrier_curve(bq_attached(Float32), c), _physical_sector_curves(bq_attached(Float32))) == 2

    # without barriers: always false
    for bil in (RectangleBilliard(1.0, 0.6), StadiumBilliard(1.0), AnnularBilliard(0.3, 0.1))
        @test !any(c -> is_barrier_curve(bil, c), full_boundary(bil))
        @test !any(c -> is_barrier_curve(bil.fundamental_domain, c), get_all_curves(bil))
    end
end

@testset "barrier_domain_ids" begin
    @test barrier_domain_ids(bq_rb()) == [2]
    @test barrier_domain_ids(bq_rb().fundamental_domain) == [2]
    # sorted, one entry per sector
    for dom in (bq_attached(), bq_free(), bq_chord(), bq_diagonal(), bq_two())
        ids = barrier_domain_ids(dom)
        @test ids isa Vector{Int}
        @test issorted(ids) && allunique(ids)
        @test ids == sort(unique(f[1] for b in dom.barriers for f in b.faces))
    end
    @test barrier_domain_ids(RectangleBilliard(1.0, 0.6)) == Int[]
    @test barrier_domain_ids(AnnularBilliard(0.3, 0.1).fundamental_domain) == Int[]
end

@testset "barrier_length" begin
    # reduced rectangle: the barrier from y = -3/2 to y = -1/2
    @test barrier_length(bq_rb()) ≈ 1.0
    @test barrier_length(bq_rb().fundamental_domain) ≈ 1.0
    @test barrier_length(bq_attached()) ≈ 1.0
    @test barrier_length(bq_free()) ≈ 1.0
    @test barrier_length(bq_chord()) ≈ 2.0
    @test barrier_length(bq_diagonal()) ≈ sqrt(2)
    # every barrier counted once: 0.6 + 0.5
    @test barrier_length(bq_two()) ≈ 1.1
    @test barrier_length(bq_two_free()) ≈ 0.4 + 0.6
    # element type
    @test barrier_length(bq_rb(Float32)) isa Float32
    @test barrier_length(bq_rb(Float32)) ≈ 1.0f0
    @test barrier_length(bq_attached(Float32)) ≈ 1.0f0
    # without barriers: zero
    @test barrier_length(RectangleBilliard(1.0, 0.6)) == 0
    @test barrier_length(StadiumBilliard(1.0)) == 0
    @test barrier_length(AnnularBilliard(0.3, 0.1).fundamental_domain) == 0
end

@testset "barrier_tips" begin
    # reduced billiard: the free end at the centre height of the barrier, (0, -1/2)
    tips = barrier_tips(bq_rb())
    @test tips isa Vector{SVector{2,Float64}}
    @test length(tips) == 1
    @test tips[1] ≈ SVector(0.0, -0.5)
    @test barrier_tips(bq_rb().fundamental_domain) == tips
    # attached barrier: only the free end, the stop point (0,0)
    @test barrier_tips(bq_attached()) ≈ [SVector(0.0, 0.0)]
    # free barrier: start tip then stop tip
    @test barrier_tips(bq_free()) ≈ [SVector(-0.5, 0.0), SVector(0.5, 0.0)]
    # the diagonal ends in the centre
    @test barrier_tips(bq_diagonal()) ≈ [SVector(0.0, 0.0)]
    # a chord has no free end
    @test isempty(barrier_tips(bq_chord()))
    # two barriers: three free ends
    @test length(barrier_tips(bq_two())) == 3
    @test length(barrier_tips(bq_two_free())) == 4
    # Float32
    tips32 = barrier_tips(bq_rb(Float32))
    @test tips32 isa Vector{SVector{2,Float32}}
    @test tips32[1] ≈ SVector(0.0f0, -0.5f0)
    # without barriers
    for x in (RectangleBilliard(1.0, 0.6), StadiumBilliard(1.0), AnnularBilliard(0.3, 0.1).fundamental_domain)
        @test barrier_tips(x) isa Vector{SVector{2,Float64}}
        @test isempty(barrier_tips(x))
    end
end

@testset "barrier_attachments" begin
    # reduced billiard: the barrier starts at the bottom wall point (0,-3/2), the stop end is free
    att = barrier_attachments(bq_rb())
    @test length(att) == 1
    @test keys(att[1]) == (:barrier, :which, :domain_id, :segment_id, :t, :point)
    @test att[1].barrier == 1
    @test att[1].which === :start
    @test (att[1].domain_id, att[1].segment_id) == (2, 2)
    @test att[1].t == 0.0
    @test att[1].point ≈ SVector(0.0, -1.5)
    @test barrier_attachments(bq_rb().fundamental_domain) == att

    # the point lies on the outer curve at parameter t, for every attachment of every full-frame domain
    for dom in (bq_attached(), bq_chord(), bq_diagonal(), bq_two())
        for a in barrier_attachments(dom)
            outer = _find_sector_curve(dom.subdomains, a.domain_id, a.segment_id)
            @test curve(outer, a.t) ≈ a.point atol = 1e-12
            @test a.which in (:start, :stop)
            @test 1 <= a.barrier <= barrier_count(dom)
            bar = dom.barriers[a.barrier]
            @test curve(bar.curve, a.which === :start ? 0.0 : 1.0) ≈ a.point atol = 1e-12
        end
    end
    @test [a.point for a in barrier_attachments(bq_attached())] ≈ [SVector(0.0, -1.0)]
    @test [a.which for a in barrier_attachments(bq_attached())] == [:start]
    # a chord is attached at both ends
    chord = barrier_attachments(bq_chord())
    @test [a.which for a in chord] == [:start, :stop]
    @test [a.point for a in chord] ≈ [SVector(-1.0, 0.0), SVector(1.0, 0.0)]
    # a free barrier has none; the diagonal is attached at the corner (-1,-1)
    @test isempty(barrier_attachments(bq_free()))
    @test [a.point for a in barrier_attachments(bq_diagonal())] ≈ [SVector(-1.0, -1.0)]
    # one attachment (the attached barrier of the pair)
    @test length(barrier_attachments(bq_two())) == 1
    @test isempty(barrier_attachments(bq_two_free()))

    # Float32
    att32 = barrier_attachments(bq_attached(Float32))
    @test length(att32) == 1
    @test att32[1].t isa Float32
    @test att32[1].point isa SVector{2,Float32}
    @test att32[1].point ≈ SVector(0.0f0, -1.0f0)

    # without barriers: an empty vector of the attachment type
    for x in (RectangleBilliard(1.0, 0.6), StadiumBilliard(1.0), AnnularBilliard(0.3, 0.1).fundamental_domain)
        @test barrier_attachments(x) isa Vector{<:NamedTuple}
        @test isempty(barrier_attachments(x))
        @test eltype(barrier_attachments(x)) == eltype(barrier_attachments(bq_rb()))
    end
end

@testset "genus (DomainWithBarrier)" begin
    # every free barrier (free at both ends) adds one boundary loop; attached barriers and chords leave the genus unchanged
    @test genus(bq_attached()) == 0
    @test genus(bq_free()) == 1
    @test genus(bq_chord()) == 0
    @test genus(bq_diagonal()) == 0
    @test genus(bq_two()) == 1
    @test genus(bq_two_free()) == 2
    @test genus(bq_free(Float32)) == 1
    @test genus(bq_attached(Float32)) == 0
    @test genus(bq_rb()) == 0
    @test genus(bq_rb().fundamental_domain) == 0
    # without barriers: unchanged
    @test genus(RectangleBilliard(1.0, 0.6)) == 0
    @test genus(StadiumBilliard(1.0)) == 0
    @test genus(AnnularBilliard(0.3, 0.1)) == 1
end

@testset "_barrier_loops" begin
    # the same loop sizes and closed loops whatever the order of the input curves; loop sizes are observed values of a run
    expected = ((bq_attached(), [8]), (bq_free(), [2, 6]), (bq_chord(), [4, 4]), (bq_diagonal(), [6]), (bq_two(), [2, 8]), (bq_two_free(), [2, 2, 6]))
    for (dom, sizes) in expected
        curves = _physical_sector_curves(dom)
        for ordering in bq_orderings(curves)
            loops = _barrier_loops(ordering)
            @test bq_sizes(loops) == sizes
            @test all(_chain_is_closed, loops)
            @test sort(bq_ids(reduce(vcat, loops))) == sort(bq_ids(curves))
        end
    end
    # Float32
    for ordering in bq_orderings(_physical_sector_curves(bq_attached(Float32)))
        @test bq_sizes(_barrier_loops(ordering)) == [8]
    end
    @test isempty(_barrier_loops(AbsCurve[]))
end

@testset "_physical_sector_curves" begin
    # only SpecularReflection curves of the sectors, barrier faces included, Transparent cuts excluded
    dom = bq_attached()
    curves = _physical_sector_curves(dom)
    @test curves isa Vector{AbsCurve}
    @test all(c -> c.bc isa SpecularReflection, curves)
    @test length(curves) == 8
    @test count(c -> is_barrier_curve(dom, c), curves) == 2
    @test length(_physical_sector_curves(bq_chord())) == 8
    # reduced billiard: the SymmetryWall and the Transparent cut are not physical
    rb = bq_rb().fundamental_domain
    @test bq_ids(_physical_sector_curves(rb)) == [(1, 1), (1, 2), (2, 1), (2, 2), (2, 3)]
end

@testset "boundary_components (DomainWithBarrier)" begin
    # reduced billiard: one physical loop
    comps = boundary_components(bq_rb())
    @test length(comps) == 1
    @test boundary_components(bq_rb().fundamental_domain)[1] == comps[1]

    # attached barrier: a single closed loop of the 6 outer curves and both faces
    comps = boundary_components(bq_attached())
    @test [length(c) for c in comps] == [8]
    @test all(c -> is_closed(c; check_periodic = true), comps)
    @test count(c -> is_barrier_curve(bq_attached(), c), comps[1]) == 2

    # free barrier: the outer loop and a separate loop made of the two faces
    dom = bq_free()
    comps = boundary_components(dom)
    @test bq_sizes(comps) == [2, 6]
    @test all(c -> is_closed(c; check_periodic = true), comps)
    small = only(c for c in comps if length(c) == 2)
    @test all(c -> is_barrier_curve(dom, c), small)
    @test !any(c -> is_barrier_curve(dom, c), only(c for c in comps if length(c) == 6))

    # chord: two closed loops, one face in each
    dom = bq_chord()
    comps = boundary_components(dom)
    @test [length(c) for c in comps] == [4, 4]
    @test all(c -> is_closed(c; check_periodic = true), comps)
    @test [count(c -> is_barrier_curve(dom, c), loop) for loop in comps] == [1, 1]

    # diagonal barrier attached at a corner: one loop
    @test [length(c) for c in boundary_components(bq_diagonal())] == [6]
    # Float32
    @test [length(c) for c in boundary_components(bq_attached(Float32))] == [8]
    @test bq_sizes(boundary_components(bq_free(Float32))) == [2, 6]

    # independent of the order the sector curves are stored in
    dom = bq_attached()
    @test bq_sizes(boundary_components(dom)) == [8]
end

@testset "get_boundary_curves (DomainWithBarrier)" begin
    # the loops of boundary_components one after the other
    for dom in (bq_attached(), bq_free(), bq_chord(), bq_diagonal(), bq_two())
        comps = boundary_components(dom)
        crvs = get_boundary_curves(dom)
        @test crvs isa Vector{AbsCurve}
        @test length(crvs) == sum(length, comps)
        @test bq_ids(crvs) == bq_ids(reduce(vcat, comps))
    end
    # attached barrier: one closed chain
    @test is_closed(get_boundary_curves(bq_attached()); check_periodic = true)
    # the reduced billiard
    b = bq_rb()
    @test bq_ids(get_boundary_curves(b)) == bq_ids(only(boundary_components(b)))
    @test length(get_boundary_curves(bq_attached(Float32))) == 8
end

@testset "boundary_component_is_hole (DomainWithBarrier)" begin
    # a barrier never creates a hole: every loop is a boundary of the billiard region
    for dom in (bq_attached(), bq_free(), bq_chord(), bq_diagonal(), bq_two(), bq_two_free())
        flags = boundary_component_is_hole(dom)
        @test flags isa Vector{Bool}
        @test length(flags) == length(boundary_components(dom))
        @test !any(flags)
    end
    @test boundary_component_is_hole(bq_free()) == [false, false]
    @test boundary_component_is_hole(bq_rb()) == [false]
    @test boundary_component_is_hole(bq_attached(Float32)) == [false]
end

@testset "geometric_boundary_components (DomainWithBarrier)" begin
    # full frame: no symmetry walls, no Transparent cuts, so the same loops as the physical ones
    for (dom, sizes) in ((bq_attached(), [8]), (bq_free(), [2, 6]), (bq_chord(), [4, 4]), (bq_diagonal(), [6]), (bq_two(), [2, 8]))
        comps = geometric_boundary_components(dom)
        @test bq_sizes(comps) == sizes
        @test all(_chain_is_closed, comps)
        @test !any(c -> c.bc isa Transparent, reduce(vcat, comps))
    end
    @test bq_sizes(geometric_boundary_components(bq_attached(Float32))) == [8]

    # reduced billiard: the loop keeps the SymmetryWall of the axis above the barrier and is closed
    comps = geometric_boundary_components(bq_rb())
    @test length(comps) == 1
    @test length(comps[1]) == 6
    @test _chain_is_closed(comps[1])
    @test count(c -> c.bc isa SymmetryWall, comps[1]) == 1
    @test !any(c -> c.bc isa Transparent, comps[1])
    @test geometric_boundary_components(bq_rb().fundamental_domain)[1] == comps[1]
end

@testset "outer_boundary_components" begin
    # reduced billiard: one open chain of the four outer curves, no junction
    oc = outer_boundary_components(bq_rb())
    @test keys(oc) == (:curves, :junctions)
    @test length(oc.curves) == 1
    @test bq_ids(oc.curves[1]) == [(2, 2), (2, 3), (1, 1), (1, 2)]
    @test !_chain_is_closed(oc.curves[1])
    @test oc.junctions == [Int[]]
    @test bq_ids(outer_boundary_components(bq_rb().fundamental_domain).curves[1]) == bq_ids(oc.curves[1])

    # attached barrier: one closed loop of the 6 outer curves, joined at the attachment point
    dom = bq_attached()
    oc = outer_boundary_components(dom)
    @test [length(c) for c in oc.curves] == [6]
    @test _chain_is_closed(oc.curves[1])
    @test oc.junctions == [[3]]
    @test !any(c -> is_barrier_curve(dom, c), oc.curves[1])
    @test curve(oc.curves[1][3], 1.0) ≈ SVector(0.0, -1.0) atol = 1e-12
    @test curve(oc.curves[1][4], 0.0) ≈ SVector(0.0, -1.0) atol = 1e-12

    # free barrier: the outer loop only, no junction
    oc = outer_boundary_components(bq_free())
    @test [length(c) for c in oc.curves] == [6]
    @test _chain_is_closed(oc.curves[1])
    @test oc.junctions == [Int[]]

    # chord: one closed outer loop with a junction at each end of the chord
    dom = bq_chord()
    oc = outer_boundary_components(dom)
    @test [length(c) for c in oc.curves] == [6]
    @test _chain_is_closed(oc.curves[1])
    @test oc.junctions == [[3, 6]]
    ends = sort([curve(oc.curves[1][j], 1.0) for j in oc.junctions[1]]; by = p -> p[1])
    @test ends ≈ [SVector(-1.0, 0.0), SVector(1.0, 0.0)]
    @test !any(c -> is_barrier_curve(dom, c), oc.curves[1])

    # diagonal barrier attached at the corner (-1,-1): the four walls, junction at the corner
    oc = outer_boundary_components(bq_diagonal())
    @test [length(c) for c in oc.curves] == [4]
    @test _chain_is_closed(oc.curves[1])
    @test length(oc.junctions[1]) == 1
    @test curve(oc.curves[1][only(oc.junctions[1])], 1.0) ≈ SVector(-1.0, -1.0) atol = 1e-12

    # Float32
    oc32 = outer_boundary_components(bq_attached(Float32))
    @test [length(c) for c in oc32.curves] == [6]
    @test oc32.junctions == [[3]]
    @test outer_boundary_components(bq_rb(Float32)).junctions == [Int[]]

    # without barriers: the single outer boundary, no junctions
    for x in (RectangleBilliard(1.0, 0.6), StadiumBilliard(1.0), AnnularBilliard(0.3, 0.1), RectangleBilliard(1.0, 0.6).fundamental_domain,
              AnnularBilliard(0.3, 0.1).fundamental_domain)
        oc = outer_boundary_components(x)
        @test length(oc.curves) == 1
        @test oc.curves[1] == get_outer_boundary_curves(x)
        @test oc.junctions == [Int[]]
    end
end

@testset "_set_curve_bc (DomainWithBarrier)" begin
    dom = bq_rb().fundamental_domain
    # a Transparent cut and an outer wall can be changed; the result is a new domain of the same type, the original is untouched
    new_dom = _set_curve_bc(dom, 1, 4, QuantumSolverIgnore())
    @test new_dom isa typeof(dom)
    @test _find_sector_curve(new_dom.subdomains, 1, 4).bc == QuantumSolverIgnore()
    @test _find_sector_curve(dom.subdomains, 1, 4).bc == Transparent(2)
    new_dom = _set_curve_bc(dom, 2, 2, QuantumSolverIgnore())
    @test _find_sector_curve(new_dom.subdomains, 2, 2).bc == QuantumSolverIgnore()
    # other curves keep their conditions
    for sd in new_dom.subdomains, c in sd.boundary
        (c.domain_id, c.segment_id) == (2, 2) && continue
        @test c.bc == _find_sector_curve(dom.subdomains, c.domain_id, c.segment_id).bc
    end
    # a barrier face accepts SpecularReflection only
    @test _set_curve_bc(dom, 2, 1, SpecularReflection()) isa typeof(dom)
    for bc in (QuantumSolverIgnore(), Transparent(1), PeriodicX(1), SymmetryWall(1, 2))
        @test_throws ArgumentError _set_curve_bc(dom, 2, 1, bc)
    end
    # unknown ids: nothing
    @test _set_curve_bc(dom, 9, 9, SpecularReflection()) === nothing
    @test _set_curve_bc(dom, 1, 99, SpecularReflection()) === nothing
    # full frame: both faces are protected
    full = bq_attached()
    for f in full.barriers[1].faces
        @test_throws ArgumentError _set_curve_bc(full, f[1], f[2], QuantumSolverIgnore())
    end
end

@testset "update_boundary_condition (DomainWithBarrier)" begin
    b = bq_rb()
    bcs(bil) = [[c.bc for c in sd.boundary] for sd in bil.fundamental_domain.subdomains]

    # a Transparent cut edge of sector 1 is replaced, the billiard keeps its type, all other curves their conditions
    b2 = update_boundary_condition(b, 1, 4, QuantumSolverIgnore())
    @test b2 isa typeof(b)
    @test bcs(b2)[1][4] == QuantumSolverIgnore()
    @test [bcs(b2)[1][1:3]; bcs(b2)[2]] == [bcs(b)[1][1:3]; bcs(b)[2]]
    @test bcs(b)[1][4] == Transparent(2)               # original untouched
    @test b2.symmetries == b.symmetries
    @test barrier_count(b2) == 1

    # an outer wall can be changed
    b3 = update_boundary_condition(b, 2, 2, QuantumSolverIgnore())
    @test bcs(b3)[2][2] == QuantumSolverIgnore()
    @test bcs(b)[2][2] == SpecularReflection()
    # the physical boundary loses the wall
    @test length(get_boundary_curves(b3)) == length(get_boundary_curves(b)) - 1

    # a barrier face (sector 2, segment 1) can be set to SpecularReflection but not to anything else
    @test bcs(update_boundary_condition(b, 2, 1, SpecularReflection())) == bcs(b)
    @test_throws ArgumentError update_boundary_condition(b, 2, 1, QuantumSolverIgnore())
    @test_throws ArgumentError update_boundary_condition(b, 2, 1, Transparent(1))
    @test_throws ArgumentError update_boundary_condition(b, 2, 1, PeriodicX(1))

    # unknown ids
    @test_throws ArgumentError update_boundary_condition(b, 9, 9, SpecularReflection())
    @test_throws ArgumentError update_boundary_condition(b, 1, 99, SpecularReflection())
    @test_throws ArgumentError update_boundary_condition(b, 99, 1, SpecularReflection())

    # Float32
    b32 = bq_rb(Float32)
    b32_2 = update_boundary_condition(b32, 1, 4, QuantumSolverIgnore())
    @test b32_2 isa typeof(b32)
    @test bcs(b32_2)[1][4] == QuantumSolverIgnore()
    @test_throws ArgumentError update_boundary_condition(b32, 2, 1, QuantumSolverIgnore())
end

@testset "corner_angles (billiards with a barrier)" begin
    b = bq_rb()
    # reduced domain: the right half of the rectangle has four right angles; the barrier lies on the axis
    @test corner_angles(b) ≈ fill(pi / 2, 4) atol = BQ_ANGLE_ATOL
    # full frame: the barrier tip is a U-turn with interior angle 2 pi, the two attachment corners and the four outer corners are right angles
    full = corner_angles(b; fundamental = false)
    @test length(full) == 7
    @test full ≈ [2pi; fill(pi / 2, 6)] atol = BQ_ANGLE_ATOL
    @test count(a -> isapprox(a, 2pi; atol = BQ_ANGLE_ATOL), full) == 1
    # Weyl corner constant: sum of (pi^2 - a^2) / (24 pi a): outer corners 4/16, attachment corners 2/16, tip -1/16
    @test sum(a -> (pi^2 - a^2) / (24pi * a), full) ≈ 5 / 16 atol = BQ_ANGLE_ATOL
    @test sum(a -> (pi^2 - a^2) / (24pi * a), full[2:end]) ≈ 6 / 16 atol = BQ_ANGLE_ATOL
    # sum of interior angles of the 7-gon loop is 5 pi
    @test sum(full) ≈ 5pi atol = BQ_ANGLE_ATOL

    # _component_corner_angles: a U-turn is a 2 pi corner with reentrant = true, a 0 corner otherwise
    loop = boundary_components(bq_attached())[1]
    angles = _component_corner_angles(Float64, loop; reentrant = true)
    @test sort(angles) ≈ [fill(pi / 2, 6); 2pi] atol = BQ_ANGLE_ATOL
    angles = _component_corner_angles(Float64, loop)
    @test sort(angles) ≈ [0.0; fill(pi / 2, 6)] atol = BQ_ANGLE_ATOL
    @test sum(_component_corner_angles(Float64, loop; reentrant = true)) ≈ 5pi atol = BQ_ANGLE_ATOL

    # Float32 with a tolerance coarser than the Float32 roundoff of the U-turn angle
    full32 = corner_angles(bq_rb(Float32); fundamental = false, angle_tol = 1e-5)
    @test eltype(full32) == Float32
    @test full32 ≈ Float32[2pi; fill(pi / 2, 6)] atol = 1e-5
    @test eltype(corner_angles(bq_rb(Float32))) == Float32
    @test corner_angles(bq_rb(Float32)) ≈ fill(Float32(pi / 2), 4) atol = 1e-5
    # Float32 with the default angle_tol
    @test isapprox(corner_angles(bq_rb(Float32); fundamental = false)[1], Float32(2pi); atol = 1e-5)
end

@testset "billiards without barriers" begin
    r = RectangleBilliard(1.0, 0.6)
    st = StadiumBilliard(1.0)
    an = AnnularBilliard(0.3, 0.1)
    sn = SinaiBilliard(1.0, 0.3)
    # every barrier accessor is empty / 0 / false (domains and billiards)
    for x in (r, st, an, sn, r.fundamental_domain, st.fundamental_domain, an.fundamental_domain, sn.fundamental_domain)
        @test isempty(get_barriers(x))
        @test barrier_count(x) == 0
        @test isempty(barrier_curves(x))
        @test isempty(barrier_faces(x))
        @test isempty(barrier_domain_ids(x))
        @test barrier_length(x) == 0
        @test isempty(barrier_tips(x))
        @test isempty(barrier_attachments(x))
    end
    for bil in (r, st, an, sn)
        @test !any(c -> is_barrier_curve(bil, c), get_all_curves(bil))
    end

    # existing quantities are unchanged (values of the existing boundarytypes and area tests)
    @test genus(r) == 0 && genus(st) == 0 && genus(an) == 1 && genus(sn) == 1
    @test [length(c) for c in boundary_components(r)] == [2]
    @test [length(c) for c in boundary_components(st)] == [2]
    @test [length(c) for c in boundary_components(an)] == [1, 2]
    @test boundary_component_is_hole(r) == [false]
    @test boundary_component_is_hole(an) == [false, true]
    @test [length(c) for c in geometric_boundary_components(r)] == [4]
    @test [length(c) for c in geometric_boundary_components(an)] == [2, 3, 3]
    circle = CircleBilliard(1.0)
    comps = geometric_boundary_components(circle)
    @test length(comps) == 1 && length(comps[1]) == 3
    @test count(c -> c.bc isa SymmetryWall, comps[1]) == 2

    @test corner_angles(r) ≈ fill(pi / 2, 4) atol = BQ_ANGLE_ATOL
    @test corner_angles(r; fundamental = false) ≈ fill(pi / 2, 4) atol = BQ_ANGLE_ATOL
    @test corner_angles(circle) ≈ fill(pi / 2, 3) atol = BQ_ANGLE_ATOL
    @test corner_angles(StadiumBilliard(0.7)) ≈ fill(pi / 2, 3) atol = BQ_ANGLE_ATOL
    @test isempty(corner_angles(circle; fundamental = false))
    @test sort(corner_angles(sn)) ≈ [pi / 4, pi / 4, pi / 2, 3pi / 2, 3pi / 2, 7pi / 4] atol = BQ_ANGLE_ATOL
    @test corner_angles(sn; fundamental = false) ≈ fill(pi / 2, 4) atol = BQ_ANGLE_ATOL
end

@testset "validate_barriers" begin
    # no-op: domains without barriers, empty registry
    sq = bq_outer()
    @test validate_barriers(sq, register_symmetries(YAxisReflection())) === nothing
    @test validate_barriers(sq, register_symmetries(NFoldRotation(2, 1))) === nothing
    @test validate_barriers(bq_free(), register_symmetries()) === nothing
    @test validate_barriers(bq_two(), register_symmetries()) === nothing

    # accepted: one reflection, barrier on its axis, one face per barrier
    d = DomainWithBarrier(Polygon([[-1.0, -1.5], [1.0, -1.5], [1.0, 1.5], [-1.0, 1.5]], 1),
                          LineSegment(SVector(0.0, -0.5), SVector(0.0, 0.5)), YAxisReflection(1))
    reg = register_symmetries(YAxisReflection())
    @test validate_barriers(d, reg) === nothing
    @test validate_barriers(RectangleBarrierBilliard(d, reg)) === nothing
    @test validate_barriers(bq_rb()) === nothing

    # rejected
    @test_throws ArgumentError validate_barriers(d, register_symmetries(NFoldRotation(2, 1)))
    @test_throws "requires an axis reflection" validate_barriers(d, register_symmetries(NFoldRotation(2, 1)))
    @test_throws "at most one reflection" validate_barriers(d, register_symmetries(YAxisReflection(), XAxisReflection()))
    @test_throws "does not lie on the axis" validate_barriers(d, register_symmetries(XAxisReflection()))
    @test_throws ArgumentError RectangleBarrierBilliard(d, register_symmetries(XAxisReflection()))
    # full-frame domain (two faces per barrier) with a reflection registry
    @test_throws "faces" validate_barriers(bq_free(), register_symmetries(XAxisReflection()))
    @test_throws "does not lie on the axis" validate_barriers(bq_free(), register_symmetries(YAxisReflection()))
    @test_throws ArgumentError validate_barriers(bq_two(), register_symmetries(YAxisReflection()))
end
