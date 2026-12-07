# Unit tests for the rectangle billiard with a barrier:
#   src/geometry/billiards/rectanglebarrier.jl   (RectangleBarrierBilliard{T}, RectangleBarrierBilliard(h; a, b), the wrapping constructor)
# Reference object: the rectangle [-a,a] x [-b,b] with a zero-width barrier on x = 0 from the bottom wall to height 2bh, reduced by
# the reflection about the y axis to the right half x >= 0, a DomainWithBarrier. Reference quantities are analytic: the fundamental
# area is 2ab, the full area 4ab and the full boundary is one closed loop of length 4a + 4b + 2h (rectangle plus both barrier
# faces). Sector layouts and face numbering of (a, b, h) = (1, 3/2, 3/2) are observed values of a run. No eigen-solves occur.

using StaticArrays: SVector
using BilliardGeometry: _find_sector_curve

const RB_GOLDEN = (1 + sqrt(5)) / 2

rb_sector(dom, id) = only(sd for sd in dom.subdomains if sd.id == id)
rb_bcs(sd) = [c.bc for c in sd.boundary]

@testset "RectangleBarrierBilliard fields" begin
    rb = RectangleBarrierBilliard(; a = 1.0, b = 1.5)
    @test rb isa RectangleBarrierBilliard{Float64}
    @test rb isa AbsBilliard
    @test fieldnames(RectangleBarrierBilliard) == (:fundamental_domain, :symmetries)
    @test rb.fundamental_domain isa DomainWithBarrier{Float64}
    @test rb.symmetries isa SymmetryRegistry
    @test @inferred(RectangleBarrierBilliard(0.5; a = 1.0, b = 1.5)) isa RectangleBarrierBilliard{Float64}
    # integer arguments are promoted to floating point
    @test RectangleBarrierBilliard(0.5; a = 1, b = 2) isa RectangleBarrierBilliard{Float64}
    @test RectangleBarrierBilliard(0.25; a = 1, b = 2) isa RectangleBarrierBilliard{Float64}
end

@testset "RectangleBarrierBilliard defaults" begin
    # b defaults to a times the golden mean and h = 0.5 (half the full height): the barrier runs from the bottom wall (0, -b) to the centre (0, 0)
    for a in (1.0, 2.0)
        rb = RectangleBarrierBilliard(; a = a)
        bar = only(rb.fundamental_domain.barriers)
        @test -bar.curve.pt0[2] ≈ a * RB_GOLDEN
        @test bar.curve.pt0 ≈ SVector(0.0, -a * RB_GOLDEN)
        @test bar.curve.pt1 ≈ SVector(0.0, 0.0) atol = 1e-12
        @test fundamental_area(rb) ≈ 2 * a * a * RB_GOLDEN
    end
    default = RectangleBarrierBilliard()
    explicit = RectangleBarrierBilliard(0.5; a = 1.0, b = RB_GOLDEN)
    @test fundamental_area(default) ≈ fundamental_area(explicit)
    @test only(default.fundamental_domain.barriers).curve.pt0 ≈ only(explicit.fundamental_domain.barriers).curve.pt0
    @test only(default.fundamental_domain.barriers).curve.pt1 ≈ only(explicit.fundamental_domain.barriers).curve.pt1
    # h defaults to 0.5 of the full height, for any b
    rb = RectangleBarrierBilliard(; a = 1.0, b = 2.0)
    bar = only(rb.fundamental_domain.barriers)
    @test bar.curve.pt0 == SVector(0.0, -2.0)
    @test bar.curve.pt1[1] == 0.0
    @test abs(bar.curve.pt1[2]) < 1e-12
end

@testset "RectangleBarrierBilliard symmetries" begin
    reg = RectangleBarrierBilliard(; a = 1.0, b = 1.5).symmetries
    @test length(reg) == 1
    @test reg[1] isa YAxisReflection
    @test reg[1].sym_id == 1
    @test reg[1] == register_symmetries(YAxisReflection())[1]
end

@testset "RectangleBarrierBilliard fundamental domain (a = 1, b = 3/2, h = 3/2)" begin
    dom = RectangleBarrierBilliard(0.5; a = 1.0, b = 1.5).fundamental_domain
    @test dom.id == 1
    @test [sd.id for sd in dom.subdomains] == [1, 2]

    # sector 1 is the upper rectangle [0,1] x [0,3/2]: right and top walls, the axis, and the Transparent cut to sector 2
    up = rb_sector(dom, 1)
    @test area(up) ≈ 1.5 atol = 1e-12
    @test rb_bcs(up) == [SpecularReflection(), SpecularReflection(), SymmetryWall(1, 2), Transparent(2)]
    # sector 2 is the lower rectangle [0,1] x [-3/2,0] whose left edge is the barrier face
    lo = rb_sector(dom, 2)
    @test area(lo) ≈ 1.5 atol = 1e-12
    @test rb_bcs(lo) == [SpecularReflection(), SpecularReflection(), SpecularReflection(), Transparent(1)]
    @test lo.boundary[1].pt0 ≈ SVector(0.0, 0.0) atol = 1e-12
    @test lo.boundary[1].pt1 ≈ SVector(0.0, -1.5)

    bar = only(dom.barriers)
    @test bar.faces == [(2, 1)]
    @test bar.start_end == AttachedEnd(2, 2, 0.0)
    @test bar.stop_end isa FreeEnd
    @test bar.curve.bc isa SpecularReflection
    # the single stored face has the length of the barrier
    face = _find_sector_curve(dom.subdomains, 2, 1)
    @test face.length ≈ 1.5
    @test bar.curve.length ≈ 1.5

    # the stored half is the right half of the rectangle
    @test is_inside(dom, SVector(0.5, 1.0))
    @test is_inside(dom, SVector(0.5, -1.0))
    @test !is_inside(dom, SVector(-0.5, 1.0))
    @test !is_inside(dom, SVector(1.5, 0.0))
end

@testset "RectangleBarrierBilliard barrier height" begin
    a, b = 1.0, 1.5
    for h in (0.5, 1.5, 2.0, 2.9)
        dom = RectangleBarrierBilliard(h / (2b); a, b).fundamental_domain
        # the tip at y = -b + h cuts the right half into the part above it (symmetry wall) and the part below it (barrier face)
        @test [sd.id for sd in dom.subdomains] == [1, 2]
        @test area(rb_sector(dom, 1)) ≈ a * (2b - h) atol = 1e-12
        @test area(rb_sector(dom, 2)) ≈ a * h atol = 1e-12
        @test count(c -> c.bc isa SymmetryWall, rb_sector(dom, 1).boundary) == 1
        @test count(c -> c.bc isa SymmetryWall, rb_sector(dom, 2).boundary) == 0
        bar = only(dom.barriers)
        @test bar.curve.length ≈ h
        @test only(bar.faces)[1] == 2
        @test bar.curve.pt1 ≈ SVector(0.0, -b + h) atol = 1e-12
        @test bar.stop_end isa FreeEnd
    end
end

@testset "RectangleBarrierBilliard area" begin
    for (a, b, h) in ((1.0, 1.5, 1.5), (2.0, 1.0, 0.5), (0.5, 3.0, 5.0))
        rb = RectangleBarrierBilliard(h / (2b); a, b)
        @test fundamental_area(rb) ≈ 2 * a * b atol = 1e-9
        @test area(rb) ≈ 4 * a * b atol = 1e-9
        @test area(rb.fundamental_domain) ≈ 2 * a * b atol = 1e-9
    end
    # observed (a, b, h) = (1, 3/2, 3/2): fundamental area 3, full area 6
    rb = RectangleBarrierBilliard(0.5; a = 1.0, b = 1.5)
    @test fundamental_area(rb) ≈ 3.0 atol = 1e-9
    @test area(rb) ≈ 6.0 atol = 1e-9
end

@testset "RectangleBarrierBilliard full_boundary" begin
    for (a, b, h) in ((1.0, 1.5, 1.5), (2.0, 1.0, 0.5), (0.5, 3.0, 5.0))
        fb = full_boundary(RectangleBarrierBilliard(h / (2b); a, b))
        @test length(fb) == 10
        @test is_closed(fb)
        # rectangle perimeter plus both faces of the barrier
        _, _, Ltot = component_lengths(fb)
        @test Ltot ≈ 4a + 4b + 2h atol = 1e-9
        @test all(c -> c.length > 0, fb)
    end
    @test component_lengths(full_boundary(RectangleBarrierBilliard(0.5; a = 1.0, b = 1.5)))[3] ≈ 13.0 atol = 1e-9
end

@testset "RectangleBarrierBilliard eltype promotion" begin
    rb32 = RectangleBarrierBilliard(0.5f0; a = 1.0f0, b = 1.5f0)
    @test rb32 isa RectangleBarrierBilliard{Float32}
    @test rb32.fundamental_domain isa DomainWithBarrier{Float32}
    @test only(rb32.fundamental_domain.barriers) isa Barrier{Float32}
    @test fundamental_area(rb32) ≈ 3.0f0 atol = 1f-5
    # default b and h should follow the type of a
    @test RectangleBarrierBilliard(; a = 1.0f0) isa RectangleBarrierBilliard{Float32}
    # mixed types promote
    @test RectangleBarrierBilliard(0.5; a = 1.0f0, b = 1.5) isa RectangleBarrierBilliard{Float64}
    @test RectangleBarrierBilliard(1.0f0 / 3; a = 1.0, b = 1.5) isa RectangleBarrierBilliard{Float64}
    rb_big = RectangleBarrierBilliard(big"0.5"; a = big"1.0", b = big"1.5")
    @test rb_big isa RectangleBarrierBilliard{BigFloat}
    @test rb_big.fundamental_domain isa DomainWithBarrier{BigFloat}
end

@testset "RectangleBarrierBilliard from a domain and registry" begin
    rb = RectangleBarrierBilliard(; a = 1.0, b = 1.5)
    wrapped = RectangleBarrierBilliard(rb.fundamental_domain, rb.symmetries)
    @test wrapped isa RectangleBarrierBilliard{Float64}
    @test wrapped.fundamental_domain === rb.fundamental_domain
    @test wrapped.symmetries === rb.symmetries
    dom32 = RectangleBarrierBilliard(; a = 1.0f0, b = 1.5f0).fundamental_domain
    @test RectangleBarrierBilliard(dom32, register_symmetries(YAxisReflection())) isa RectangleBarrierBilliard{Float32}
end

@testset "RectangleBarrierBilliard errors" begin
    # nonpositive half-sides
    @test_throws "half-widths" RectangleBarrierBilliard(0.5; a = 0.0, b = 1.5)
    @test_throws "half-widths" RectangleBarrierBilliard(0.5; a = -1.0, b = 1.5)
    @test_throws "half-widths" RectangleBarrierBilliard(0.5; a = 1.0, b = 0.0)
    @test_throws "half-widths" RectangleBarrierBilliard(0.5; a = 1.0, b = -1.5)
    @test_throws "half-widths" RectangleBarrierBilliard(; a = -1.0)   # default b is negative as well
    @test_throws "half-widths" RectangleBarrierBilliard(; a = 0.0)
    # barrier height ratio outside (0, 1)
    @test_throws "barrier height" RectangleBarrierBilliard(0.0; a = 1.0, b = 1.5)
    @test_throws "barrier height" RectangleBarrierBilliard(-0.5; a = 1.0, b = 1.5)
    @test_throws "barrier height" RectangleBarrierBilliard(1.0; a = 1.0, b = 1.5)
    @test_throws "barrier height" RectangleBarrierBilliard(1.5; a = 1.0, b = 1.5)
    @test_throws ArgumentError RectangleBarrierBilliard(1.0f0; a = 1.0f0, b = 1.5f0)
    # just inside the admissible range
    @test RectangleBarrierBilliard(0.999; a = 1.0, b = 1.5) isa RectangleBarrierBilliard{Float64}
    @test RectangleBarrierBilliard(0.001; a = 1.0, b = 1.5) isa RectangleBarrierBilliard{Float64}
end

@testset "RectangleBarrierBilliard full boundary and corner angles" begin
    b = RectangleBarrierBilliard(0.7 / (2 * RB_GOLDEN); a = 1.0, b = RB_GOLDEN)
    fb = full_boundary(b)
    bb = RB_GOLDEN
    @test length(fb) == 10
    @test sum(c -> c.length, fb) ≈ 4 + 4bb + 2 * 0.7 atol = 1e-10
    m = full_boundary_components(b)
    @test length(m.curves) == 1 && m.group == [0] && m.is_hole == [false]
    # six rectangle-type right angles and the barrier tip (U-turn, 2 pi)
    @test sort(corner_angles(b; fundamental = false)) / pi ≈ [fill(0.5, 6); 2.0] atol = 1e-10
end
