# Unit tests for src/geometry/domains/barrierdomains.jl: FreeEnd, AttachedEnd, Barrier, DomainWithBarrier (constructor
# validation), is_inside(::DomainWithBarrier, ...), _domain_eltype(::DomainWithBarrier).
# Fixtures are hand-made sectors of [0,2]x[0,1]: an attached barrier at x = 1 with a free tip, a free barrier at y = 1/2,
# a full chord, a reduced-frame (axis-symmetric) sector and four quarter sectors crossed by two barriers.
# Reference quantities are analytic (areas of the regions, point membership); no eigen-solves occur. Helpers use the prefix `bd_`.

using StaticArrays: SVector
using BilliardGeometry: _domain_eltype

const BD_SPEC = SpecularReflection()

# Attached barrier: A = [0,1]x[0,1] and B = [1,2]x[0,1] joined along the cut x = 1, y in [1/2,1]; the barrier is x = 1, y in [0,1/2].
# A edge 2 and B edge 5 are the faces, A edge 3 and B edge 4 the cut, the barrier starts at the end t = 1 of A edge 1.
function bd_attached_sectors(; T = Float64, a_bcs = AbsBoundaryCondition[BD_SPEC, BD_SPEC, Transparent(2), BD_SPEC, BD_SPEC],
        b_bcs = AbsBoundaryCondition[BD_SPEC, BD_SPEC, BD_SPEC, Transparent(1), BD_SPEC], a_id = 1, b_id = 2)
    A = Polygon([T[0, 0], T[1, 0], T[1, 1//2], T[1, 1], T[0, 1]], a_id; bcs = a_bcs)
    B = Polygon([T[1, 0], T[2, 0], T[2, 1], T[1, 1], T[1, 1//2]], b_id; bcs = b_bcs)
    return A, B
end

bd_attached_line(; T = Float64, domain_id = 99, bc = BD_SPEC) = LineSegment(T[1, 0], T[1, 1//2]; domain_id, bc)
bd_attached_end(; T = Float64) = AttachedEnd(1, 1, T(1))
bd_attached_barrier(; T = Float64, faces = [(1, 2), (2, 5)], start_end = bd_attached_end(; T)) =
    Barrier(bd_attached_line(; T); faces, start_end)

function bd_attached(; T = Float64)
    A, B = bd_attached_sectors(; T)
    bar = bd_attached_barrier(; T)
    return DomainWithBarrier([A, B], [bar], 1), bar, A, B
end

# Free barrier: lo = [0,2]x[0,1/2], up = [0,2]x[1/2,1]; the barrier is y = 1/2, x in [1/2,3/2] with two free tips.
# lo edge 4 and up edge 2 are the faces, the remaining parts of the line y = 1/2 are Transparent cuts.
function bd_free_sectors()
    lo = Polygon([[0.0, 0.0], [2.0, 0.0], [2.0, 0.5], [1.5, 0.5], [0.5, 0.5], [0.0, 0.5]], 1;
        bcs = AbsBoundaryCondition[BD_SPEC, BD_SPEC, Transparent(2), BD_SPEC, Transparent(2), BD_SPEC])
    up = Polygon([[0.0, 0.5], [0.5, 0.5], [1.5, 0.5], [2.0, 0.5], [2.0, 1.0], [0.0, 1.0]], 2;
        bcs = AbsBoundaryCondition[Transparent(1), BD_SPEC, Transparent(1), BD_SPEC, BD_SPEC, BD_SPEC])
    return lo, up
end
bd_free_barrier() = Barrier(LineSegment([0.5, 0.5], [1.5, 0.5]; domain_id = 99); faces = [(1, 4), (2, 2)])

# Chord x = 1, y in [0,1] of [0,2]x[0,1]; both ends attached to the walls of the left sector.
function bd_chord_sectors()
    L = Polygon([[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]], 1)
    R = Polygon([[1.0, 0.0], [2.0, 0.0], [2.0, 1.0], [1.0, 1.0]], 2)
    return L, R
end
bd_chord_barrier() = Barrier(LineSegment([1.0, 0.0], [1.0, 1.0]; domain_id = 99); faces = [(1, 2), (2, 4)],
    start_end = AttachedEnd(1, 1, 1.0), stop_end = AttachedEnd(1, 3, 0.0))

# Four quarter sectors of [0,1]^2 (ids 1..4 counterclockwise from the lower left) crossed by the barriers H: y = 1/2 and V: x = 1/2.
function bd_quarters()
    Q1 = Polygon([[0.0, 0.0], [0.5, 0.0], [0.5, 0.5], [0.0, 0.5]], 1)
    Q2 = Polygon([[0.5, 0.0], [1.0, 0.0], [1.0, 0.5], [0.5, 0.5]], 2)
    Q3 = Polygon([[0.5, 0.5], [1.0, 0.5], [1.0, 1.0], [0.5, 1.0]], 3)
    Q4 = Polygon([[0.0, 0.5], [0.5, 0.5], [0.5, 1.0], [0.0, 1.0]], 4)
    H = Barrier(LineSegment([0.0, 0.5], [1.0, 0.5]; domain_id = 98); faces = [(1, 3), (2, 3), (3, 1), (4, 1)],
        start_end = AttachedEnd(1, 4, 0.0), stop_end = AttachedEnd(2, 2, 1.0))
    V = Barrier(LineSegment([0.5, 0.0], [0.5, 1.0]; domain_id = 99); faces = [(1, 2), (2, 4), (3, 4), (4, 2)],
        start_end = AttachedEnd(1, 1, 1.0), stop_end = AttachedEnd(3, 3, 1.0))
    return [Q1, Q2, Q3, Q4], H, V
end

@testset "FreeEnd" begin
    @test FreeEnd() isa FreeEnd
    @test FreeEnd() === FreeEnd()
    @test fieldcount(FreeEnd) == 0
end

@testset "AttachedEnd" begin
    e = AttachedEnd(2, 3, 0.25)
    @test e isa AttachedEnd{Float64}
    @test fieldnames(AttachedEnd) == (:domain_id, :segment_id, :t)
    @test (e.domain_id, e.segment_id, e.t) == (2, 3, 0.25)
    @test AttachedEnd(2, 3, 0.25f0) isa AttachedEnd{Float32}
    @test AttachedEnd{Float32}(1, 2, 0.5).t === 0.5f0
    @test_throws MethodError AttachedEnd(1, 2)
end

@testset "Barrier" begin
    @testset "construction and fields" begin
        crv = bd_attached_line()
        bar = Barrier(crv; faces = [(1, 2), (2, 5)])
        @test bar isa Barrier{Float64}
        @test bar.curve === crv
        @test bar.faces == [(1, 2), (2, 5)]
        @test bar.faces isa Vector{Tuple{Int,Int}}
        @test bar.start_end isa FreeEnd
        @test bar.stop_end isa FreeEnd

        start_end = AttachedEnd(1, 1, 1.0)
        stop_end = AttachedEnd(2, 4, 0.5)
        bar = Barrier(crv; faces = [(1, 2)], start_end, stop_end)
        @test bar.start_end == start_end
        @test bar.stop_end == stop_end
        @test bar.faces == [(1, 2)]
    end

    @testset "numeric type of the ends follows the curve" begin
        bar32 = Barrier(bd_attached_line(; T = Float32); faces = [(1, 2), (2, 5)], start_end = AttachedEnd(1, 1, 1.0))
        @test bar32 isa Barrier{Float32}
        @test bar32.start_end isa AttachedEnd{Float32}
        @test bar32.start_end.t === 1.0f0
        @test bar32.stop_end isa FreeEnd
        bar64 = Barrier(bd_attached_line(); faces = [(1, 2)], stop_end = AttachedEnd(1, 1, 0.5f0))
        @test bar64.stop_end isa AttachedEnd{Float64}
        @test bar64.stop_end.t === 0.5
    end

    @testset "errors" begin
        faces = [(1, 2), (2, 5)]
        @test_throws ArgumentError Barrier(CircleSegment(1.0, pi / 2, 0.0, [0.0, 0.0]); faces)
        @test_throws ArgumentError Barrier(CircleSegment(1.0, pi / 2, 0.0, [0.0, 0.0]; bc = Transparent(2)); faces)
        @test_throws ArgumentError Barrier(bd_attached_line(; bc = Transparent(2)); faces)
        @test_throws ArgumentError Barrier(bd_attached_line(; bc = SymmetryWall(1, 2)); faces)
        @test_throws ArgumentError Barrier(LineSegment([1.0, 0.0], [1.0, 0.0]; domain_id = 99); faces)
        @test_throws ArgumentError Barrier(bd_attached_line(); faces = Tuple{Int,Int}[])
        @test_throws UndefKeywordError Barrier(bd_attached_line())
    end
end

@testset "_domain_eltype" begin
    dom, = bd_attached()
    @test _domain_eltype(dom) === Float64
    @test (@inferred _domain_eltype(dom)) === Float64
    dom32, = bd_attached(; T = Float32)
    @test _domain_eltype(dom32) === Float32
    @test (@inferred _domain_eltype(dom32)) === Float32
end

@testset "DomainWithBarrier" begin
    @testset "attached barrier" begin
        dom, bar, A, B = bd_attached()
        @test dom isa DomainWithBarrier{Float64}
        @test dom isa AbsCompositeDomain
        @test fieldnames(DomainWithBarrier) == (:subdomains, :barriers, :id)
        @test dom.subdomains isa Vector{AbsSimpleDomain}
        @test dom.subdomains[1] === A
        @test dom.subdomains[2] === B
        @test dom.barriers == [bar]
        @test dom.barriers[1] === bar
        @test dom.id === Int64(1)
        # a zero-width barrier does not change the area of the region
        @test area(dom) ≈ 2.0 atol = 1e-12
        @test DomainWithBarrier([A, B], [bar], 7).id == 7
        @test DomainWithBarrier([A, B], [bar], Int32(7)).id === Int64(7)
    end

    @testset "free barrier" begin
        lo, up = bd_free_sectors()
        bar = bd_free_barrier()
        dom = DomainWithBarrier([lo, up], [bar], 3)
        @test dom isa DomainWithBarrier{Float64}
        @test dom.barriers[1] === bar
        @test dom.id == 3
        @test area(dom) ≈ 2.0 atol = 1e-12
    end

    @testset "chord attached at both ends" begin
        L, R = bd_chord_sectors()
        bar = bd_chord_barrier()
        dom = DomainWithBarrier([L, R], [bar], 1)
        @test dom isa DomainWithBarrier{Float64}
        @test area(dom) ≈ 2.0 atol = 1e-12
    end

    @testset "reduced frame with a single face" begin
        # a sector [0,1]^2 whose left edge is the stored half of the barrier x = 0, y in [0,1] of an axis-reduced frame
        sq = Polygon([[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]], 1)
        bar = Barrier(LineSegment([0.0, 0.0], [0.0, 1.0]; domain_id = 99); faces = [(1, 4)],
            start_end = AttachedEnd(1, 1, 0.0), stop_end = AttachedEnd(1, 3, 1.0))
        dom = DomainWithBarrier([sq], [bar], 1)
        @test dom isa DomainWithBarrier{Float64}
        @test area(dom) ≈ 1.0 atol = 1e-12
    end

    @testset "Float32" begin
        dom, bar, = bd_attached(; T = Float32)
        @test dom isa DomainWithBarrier{Float32}
        @test dom.barriers[1] isa Barrier{Float32}
        @test area(dom) ≈ 2.0f0 atol = 1f-5
    end

    @testset "two barriers" begin
        sectors, H, V = bd_quarters()
        # each barrier alone leaves the other barrier's faces touching it away from an attached end
        @test_throws ArgumentError DomainWithBarrier(sectors, [H], 1)
        # the two barriers cross at (1/2, 1/2)
        @test_throws "intersect" DomainWithBarrier(sectors, [H, V], 1)
        # identical barriers overlap along a common segment
        dom, bar, = bd_attached()
        A, B = dom.subdomains
        @test_throws "intersect" DomainWithBarrier([A, B], [bar, bar], 1)
    end

    @testset "errors" begin
        A, B = bd_attached_sectors()
        bar = bd_attached_barrier()
        build(sectors, bars) = DomainWithBarrier(sectors, bars, 1)

        @testset "empty input" begin
            @test_throws ArgumentError build(AbsSimpleDomain[], [bar])
            @test_throws ArgumentError build([A, B], Barrier{Float64}[])
        end

        @testset "sectors" begin
            @test_throws "not unique" build([A, A], [bar])
            # different sector ids but shared curve domain_ids
            B1 = Polygon([[1.0, 0.0], [2.0, 0.0], [2.0, 1.0], [1.0, 1.0], [1.0, 0.5]], 1;
                bcs = AbsBoundaryCondition[BD_SPEC, BD_SPEC, BD_SPEC, Transparent(1), BD_SPEC])
            Bshared = SimpleDomain{Float64}(B1.boundary, B1.corners, 2)
            @test_throws "overlap those of another sector" build([A, Bshared], [bar])
            # Transparent cut referring to a missing sector
            A7, = bd_attached_sectors(; a_bcs = AbsBoundaryCondition[BD_SPEC, BD_SPEC, Transparent(7), BD_SPEC, BD_SPEC])
            @test_throws "missing sector" build([A7, B], [bar])
            # overlapping sectors
            C = Polygon([[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]], 2)
            @test_throws "overlap" build([A, C], [bar])
        end

        @testset "barrier type" begin
            bar32 = bd_attached_barrier(; T = Float32)
            @test_throws ArgumentError build([A, B], [bar32])
            @test_throws ArgumentError build([A, B], [bar, bar32])
        end

        @testset "faces" begin
            @test_throws "does not exist" build([A, B], [bd_attached_barrier(; faces = [(1, 2), (2, 9)])])
            @test_throws "does not exist" build([A, B], [bd_attached_barrier(; faces = [(1, 2), (5, 5)])])
            # a sector edge that is not on the barrier curve
            @test_throws "does not lie on the barrier curve" build([A, B], [bd_attached_barrier(; faces = [(1, 2), (2, 3)])])
            # a Transparent cut is not a face
            @test_throws "SpecularReflection" build([A, B], [bd_attached_barrier(; faces = [(1, 2), (2, 4)])])
            @test_throws "duplicate faces" build([A, B], [bd_attached_barrier(; faces = [(1, 2), (1, 2)])])
            # faces covering neither L nor 2L: the barrier is longer than the faces
            long = Barrier(LineSegment([1.0, 0.0], [1.0, 1.0]; domain_id = 99); faces = [(1, 2), (2, 5)], start_end = AttachedEnd(1, 1, 1.0))
            @test_throws "expected twice the barrier length" build([A, B], [long])
        end

        @testset "attachments" begin
            @test_throws "missing curve" build([A, B], [bd_attached_barrier(; start_end = AttachedEnd(1, 9, 1.0))])
            @test_throws "missing curve" build([A, B], [bd_attached_barrier(; start_end = AttachedEnd(9, 1, 1.0))])
            @test_throws "does not lie on curve" build([A, B], [bd_attached_barrier(; start_end = AttachedEnd(1, 1, 0.5))])
            @test_throws "outside [0,1]" build([A, B], [bd_attached_barrier(; start_end = AttachedEnd(1, 1, 1.5))])
            # attached to a Transparent cut, not an outer wall
            @test_throws "not an outer wall" build([A, B], [bd_attached_barrier(; start_end = AttachedEnd(1, 3, 0.0))])
            # attached to its own face
            @test_throws "own faces" build([A, B], [bd_attached_barrier(; start_end = AttachedEnd(1, 2, 0.0))])
            # the stop end is checked as well
            stop_off = Barrier(bd_attached_line(); faces = [(1, 2), (2, 5)], start_end = bd_attached_end(), stop_end = AttachedEnd(1, 1, 0.5))
            @test_throws "stop end" build([A, B], [stop_off])
        end

        @testset "barrier geometry" begin
            # tip on an outer wall without being an AttachedEnd
            free = Barrier(bd_attached_line(); faces = [(1, 2), (2, 5)])
            @test_throws "away from an attached end" build([A, B], [free])
        end
    end
end

@testset "is_inside(::DomainWithBarrier)" begin
    dom, = bd_attached()
    @testset "attached barrier, points" begin
        @test is_inside(dom, SVector(0.5, 0.5))
        @test is_inside(dom, SVector(1.5, 0.5))
        @test is_inside(dom, SVector(1.0, 0.75))   # on the Transparent cut
        @test is_inside(dom, SVector(1.0, 0.2))    # on the barrier
        @test !is_inside(dom, SVector(3.0, 0.5))
        @test !is_inside(dom, SVector(-0.1, 0.5))
        @test !is_inside(dom, SVector(1.0, 1.5))
        @test is_inside(dom, SVector(0.5, 0.5)) isa Bool
    end

    @testset "attached barrier, point arrays" begin
        pts = [SVector(0.5, 0.5), SVector(1.0, 0.2), SVector(3.0, 0.5), SVector(1.5, 0.9)]
        flags = is_inside(dom, pts)
        @test flags isa Vector{Bool}
        @test flags == [true, true, false, true]
        @test is_inside(dom, reshape(pts, 2, 2)) == reshape([true, true, false, true], 2, 2)
        @test is_inside(dom, SVector{2,Float64}[]) == Bool[]
    end

    @testset "free barrier" begin
        lo, up = bd_free_sectors()
        free = DomainWithBarrier([lo, up], [bd_free_barrier()], 1)
        @test is_inside(free, SVector(1.0, 0.25))
        @test is_inside(free, SVector(1.0, 0.75))
        @test is_inside(free, SVector(1.0, 0.5))   # on the barrier
        @test is_inside(free, SVector(0.25, 0.5))  # on a Transparent cut
        @test !is_inside(free, SVector(1.0, 1.5))
        @test !is_inside(free, SVector(2.5, 0.5))
    end

    @testset "chord" begin
        L, R = bd_chord_sectors()
        chord = DomainWithBarrier([L, R], [bd_chord_barrier()], 1)
        @test is_inside(chord, SVector(0.5, 0.5))
        @test is_inside(chord, SVector(1.5, 0.5))
        @test is_inside(chord, SVector(1.0, 0.5))  # on the barrier
        @test !is_inside(chord, SVector(2.5, 0.5))
    end

    @testset "Float32" begin
        dom32, = bd_attached(; T = Float32)
        @test is_inside(dom32, SVector(0.5f0, 0.5f0))
        @test is_inside(dom32, SVector(1.5f0, 0.5f0))
        @test !is_inside(dom32, SVector(3.0f0, 0.5f0))
        @test is_inside(dom32, [SVector(0.5f0, 0.5f0), SVector(3.0f0, 0.5f0)]) == [true, false]
    end
end
