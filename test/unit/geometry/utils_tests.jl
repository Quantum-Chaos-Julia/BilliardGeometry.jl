# Unit tests for curve-chain and small geometric helpers:
#   src/geometry/utils.jl   (is_overlaping, is_connected, is_closed, connect_curves, signed_angle, find_unique_elements,
#                            point_curve_parameter, and the internal chain helpers _chain_curves, _chain_start_index,
#                            _next_curve_index, _chain_is_closed, _merge_chains!)
# Reference objects: the unit square traversed counter-clockwise as four LineSegments (0,0)->(1,0)->(1,1)->(0,1)->(0,0), whose
# consecutive end/start points coincide exactly; a gap piece (5,5)->(0,5) that breaks the chain; two separate L-shaped chains for
# connect_curves; the unit circle quadrants of full_boundary(CircleBilliard(1.0)) whose joints carry roundoff of order 1e-16 at
# coordinates equal to zero; the oriented angle between planar vectors, atan(a x b, a . b); the chord (0,0)->(2,1) and the
# circle arc x = cos(pi t), y = sin(pi t) for the inverse parametrization. Coordinates equal to zero need an absolute tolerance
# sqrt(eps(T)) in is_overlaping, a relative-only isapprox rejects (-1.8e-16, 6e-17). No eigen solves, no pinned wavefunction
# values. Helper functions use the prefix `ut_`.

using StaticArrays: SVector
using BilliardGeometry: signed_angle   # not exported
# Unit square sides in counter-clockwise order, segment_id marks the position.
function ut_square_sides()
    return [LineSegment([0.0, 0.0], [1.0, 0.0]; segment_id=1),
            LineSegment([1.0, 0.0], [1.0, 1.0]; segment_id=2),
            LineSegment([1.0, 1.0], [0.0, 1.0]; segment_id=3),
            LineSegment([0.0, 1.0], [0.0, 0.0]; segment_id=4)]
end

# Position of the curve `c` in `list` by identity, nothing if absent.
ut_position(list, c) = findfirst(x -> x === c, list)

@testset "is_overlaping" begin
    # identical and clearly separated points
    @test is_overlaping((0.3, 0.4), (0.3, 0.4))
    @test is_overlaping(SVector(0.3, 0.4), SVector(0.3, 0.4))
    @test !is_overlaping((0.0, 0.0), (1.0, 0.0))
    @test !is_overlaping((0.0, 0.0), (0.0, 1.0))

    # both coordinates must agree: a mismatch in one of them is enough to reject
    @test !is_overlaping((0.5, 1.0), (0.5, 1.0 + 1e-3))
    @test !is_overlaping((0.5, 1.0), (0.5 + 1e-3, 1.0))
    @test !is_overlaping((0.0, 0.0), (1e-3, 1e-3))

    # G3: isapprox without atol fails for coordinates that are roundoff-close to zero
    @test is_overlaping((-1.8e-16, -1.0), (6e-17, -1.0))
    @test is_overlaping((6e-17, -1.8e-16), (-1.0e-16, 3e-17))
    @test is_overlaping((0.0, 1.0), (1e-17, 1.0))

    # G3: points 1e-3 apart near zero stay distinct
    @test !is_overlaping((0.0, -1.0), (1e-3, -1.0))
    @test !is_overlaping((-1.0e-3, 0.0), (0.0, 0.0))

    # G3: Float32 points, tolerance sqrt(eps(Float32)) ~ 3.4e-4
    @test is_overlaping((-1.8f-8, -1.0f0), (6f-9, -1.0f0))
    @test is_overlaping(SVector(0.0f0, 1.0f0), SVector(1f-8, 1.0f0))
    @test !is_overlaping((0.0f0, -1.0f0), (1f-3, -1.0f0))
    @test !is_overlaping(SVector(0.0f0, 0.0f0), SVector(0.0f0, 1f-3))
end

@testset "is_connected" begin
    sq = ut_square_sides()

    # closed square: every end point meets the next start point, including the periodic link
    for start_initial in (true, false)
        conn = is_connected(sq; start_initial=start_initial)
        @test conn isa Vector{Bool}
        @test length(conn) == 4
        @test all(conn)
    end

    # open chain of three sides: only the periodic link (last end -> first start) is broken
    open3 = sq[1:3]
    conn = is_connected(open3; start_initial=true)
    @test conn isa Vector{Bool}
    @test conn == [false, true, true]
    # start_initial = false pairs end[i] with start[i+1], so the periodic link is the last entry
    conn = is_connected(open3; start_initial=false)
    @test conn isa Vector{Bool}
    @test conn == [true, true, false]

    # a gap piece in the middle breaks the chain at two links
    gapped = [sq[1], sq[2], LineSegment([5.0, 5.0], [0.0, 5.0])]
    @test is_connected(gapped; start_initial=true) == [false, true, false]
    @test is_connected(gapped; start_initial=false) == [true, false, false]
end

@testset "is_closed" begin
    sq = ut_square_sides()

    # a closed square for both pairing conventions, with and without the periodic link
    @test is_closed(sq)
    @test is_closed(sq; start_initial=false)
    @test is_closed(sq; check_periodic=true)
    @test is_closed(sq; check_periodic=true, start_initial=false)

    # the open chain of three sides is closed in the default non-periodic sense but not periodically
    open3 = sq[1:3]
    @test is_closed(open3)
    @test is_closed(open3; start_initial=false)
    @test !is_closed(open3; check_periodic=true)
    @test !is_closed(open3; check_periodic=true, start_initial=false)

    # an interior gap breaks the chain in every mode
    gapped = [sq[1], sq[2], LineSegment([5.0, 5.0], [0.0, 5.0])]
    @test !is_closed(gapped)
    @test !is_closed(gapped; start_initial=false)
    @test !is_closed(gapped; check_periodic=true)

    # G3: the quadrant arcs of the circle meet only up to roundoff at zero coordinates
    circle_boundary = full_boundary(CircleBilliard(1.0))
    @test is_closed(circle_boundary)
    @test all(is_connected(circle_boundary))
    @test is_closed(circle_boundary; check_periodic=true)
end

@testset "connect_curves" begin
    sq = ut_square_sides()

    # an already closed list is returned as it is
    @test connect_curves(sq) === sq

    # shuffled sides are chained into traversal order, starting with the first curve of the input
    shuffled = AbsCurve[sq[3], sq[1], sq[4], sq[2]]
    chained = connect_curves(shuffled)
    @test chained isa Vector{AbsCurve}
    @test length(chained) == 4
    @test chained[1] === shuffled[1]
    @test all(c -> ut_position(chained, c) !== nothing, sq)
    @test [c.segment_id for c in chained] == [3, 4, 1, 2]
    @test is_closed(chained; check_periodic=true)
    # the input list is not reordered
    @test [c.segment_id for c in shuffled] == [3, 1, 4, 2]

    # a concretely typed input vector is accepted too
    typed = [sq[2], sq[4], sq[1], sq[3]]
    @test typed isa Vector{<:LineSegment}
    chained = connect_curves(typed)
    @test [c.segment_id for c in chained] == [2, 3, 4, 1]

    # disconnected pieces stay in separate chains, each chain keeps its internal order
    a1 = LineSegment([0.0, 0.0], [1.0, 0.0])
    a2 = LineSegment([1.0, 0.0], [1.0, 1.0])
    b1 = LineSegment([5.0, 5.0], [6.0, 5.0])
    b2 = LineSegment([6.0, 5.0], [6.0, 6.0])
    pieces = AbsCurve[a2, b1, a1, b2]
    chained = connect_curves(pieces)
    @test length(chained) == 4
    @test all(c -> ut_position(chained, c) !== nothing, pieces)
    @test ut_position(chained, a2) == ut_position(chained, a1) + 1
    @test ut_position(chained, b2) == ut_position(chained, b1) + 1
    @test !is_closed(chained)

    # G3: joints that agree only up to roundoff at zero coordinates are still chained
    s1 = LineSegment([6e-17, 0.0], [1.0, 0.0]; segment_id=1)
    s2 = LineSegment([1.0, 0.0], [1.0, 1.0]; segment_id=2)
    s3 = LineSegment([1.0, 1.0], [0.0, 1.0]; segment_id=3)
    s4 = LineSegment([0.0, 1.0], [-1.8e-16, 0.0]; segment_id=4)
    chained = connect_curves(AbsCurve[s3, s1, s4, s2])
    @test length(chained) == 4
    @test [c.segment_id for c in chained] == [3, 4, 1, 2]
    @test is_closed(chained; check_periodic=true)
end

@testset "signed_angle" begin
    ex, ey = [1.0, 0.0], [0.0, 1.0]
    # quarter turns, counter-clockwise positive
    @test signed_angle(ex, ey) ≈ pi / 2 atol = 1e-14
    @test signed_angle(ey, ex) ≈ -pi / 2 atol = 1e-14
    # parallel vectors
    @test signed_angle(ex, 3 .* ex) == 0.0
    # antiparallel vectors give +-pi
    @test abs(signed_angle(ex, -ex)) ≈ pi atol = 1e-14
    # eighth turn and scale invariance
    @test signed_angle(ex, [1.0, 1.0]) ≈ pi / 4 atol = 1e-14
    @test signed_angle(2.5 .* ex, 0.1 .* [1.0, 1.0]) ≈ pi / 4 atol = 1e-14
    # antisymmetric in its arguments
    a, b = [0.3, -1.2], [2.0, 0.7]
    @test signed_angle(a, b) ≈ -signed_angle(b, a) atol = 1e-14
    # rotation by theta gives theta
    theta = 0.7
    @test signed_angle(a, [cos(theta) -sin(theta); sin(theta) cos(theta)] * a) ≈ theta atol = 1e-14
    # SVector and Float32 input
    @test signed_angle(SVector(1.0f0, 0.0f0), SVector(0.0f0, 1.0f0)) isa Float32
    @test signed_angle(SVector(1.0f0, 0.0f0), SVector(0.0f0, 1.0f0)) ≈ Float32(pi / 2)
end

@testset "find_unique_elements" begin
    # G9: the input must not be mutated
    v = [0, 0, 1, 1, 2]
    v0 = copy(v)
    result = find_unique_elements(v)
    @test v == v0
    @test result == [0, 1, 2]

    # sorted-unique result for runs of equal floats, input untouched
    w = [0.5, 0.5, 0.5, 1.0, 2.0, 2.0]
    w0 = copy(w)
    @test find_unique_elements(w) == [0.5, 1.0, 2.0]
    @test w == w0

    # G9: near-equal values merge with atol = sqrt(eps(T)); the last element of each run is kept
    x = [0.0, 1e-17, 0.5, 0.5, 1.0]
    x0 = copy(x)
    result = find_unique_elements(x)
    @test length(result) == 3
    @test result == [1e-17, 0.5, 1.0]
    @test x == x0

    # a run of three near-equal values keeps only the last one
    y = [1.0, 1.0 + 1e-12, 1.0 + 2e-12, 2.0]
    @test find_unique_elements(y) == [1.0 + 2e-12, 2.0]

    # G9: values 1e-3 apart are distinct
    z = [0.1, 0.101, 0.102]
    @test find_unique_elements(z) == z

    # G9: Float32 tolerance sqrt(eps(Float32)) ~ 3.4e-4
    f = Float32[0.0, 1f-8, 1.0]
    result = find_unique_elements(f)
    @test result isa Vector{Float32}
    @test result == Float32[1f-8, 1.0]

    # degenerate lengths
    @test find_unique_elements([1.0]) == [1.0]
    @test isempty(find_unique_elements(Float64[]))
end

@testset "point_curve_parameter" begin
    # LineSegment: y(t) = t has the single root t0, so the parameter is returned directly
    line = LineSegment([0.0, 0.0], [2.0, 1.0])
    for t0 in (0.1, 0.3, 0.9)
        @test point_curve_parameter(line, curve(line, t0)) ≈ t0 atol = 1e-8
    end
    # plain Vector points are accepted
    @test point_curve_parameter(line, [1.0, 0.5]) ≈ 0.5 atol = 1e-8

    # CircleSegment, quarter arc: y(t) = sin(pi t / 2) is monotone on [0, 1]
    quarter = CircleSegment(1.0, pi / 2, 0.0, 0.0, 0.0)
    for t0 in (0.2, 0.4, 0.85)
        @test point_curve_parameter(quarter, curve(quarter, t0)) ≈ t0 atol = 1e-8
    end

    # CircleSegment, half arc: y(t) = sin(pi t) has two roots, the x coordinate picks the matching one
    half = CircleSegment(1.0, pi, 0.0, 0.0, 0.0)
    for t0 in (0.25, 0.75)
        @test point_curve_parameter(half, curve(half, t0)) ≈ t0 atol = 1e-8
    end
end

# ---------------------------------------------------------------------------------------------------------------------------
# Chain helpers behind connect_curves. Fixtures (segment_id marks the curve):
#   spike : the square [-1,1]^2 with the bottom wall split at (0,-1) and a zero-width spike (0,-1)->(0,0)->(0,-1). Traversed with
#           the region on the left (counter-clockwise, up the left face of the spike) the cyclic order is 1,6,7,2,3,4,5.
#   fan   : incoming curve 0 = (-1,0)->(0,0) and four curves leaving (0,0): 1 left turn, 2 straight, 3 right turn, 4 U-turn.
#   pinch : two unit squares [0,1]^2 (ids 1-4) and [1,2]^2 (ids 5-8) touching at the corner (1,1).
# ---------------------------------------------------------------------------------------------------------------------------
using BilliardGeometry: _chain_curves, _chain_start_index, _next_curve_index, _chain_is_closed, _merge_chains!

ut_seg(::Type{T}, p, q, id) where {T} = LineSegment(T[p...], T[q...]; segment_id = id)

function ut_spike(::Type{T} = Float64) where {T}
    return AbsCurve[ut_seg(T, (-1, -1), (0, -1), 1), ut_seg(T, (0, -1), (1, -1), 2), ut_seg(T, (1, -1), (1, 1), 3),
                    ut_seg(T, (1, 1), (-1, 1), 4), ut_seg(T, (-1, 1), (-1, -1), 5), ut_seg(T, (0, -1), (0, 0), 6),
                    ut_seg(T, (0, 0), (0, -1), 7)]
end

ut_fan_in(::Type{T} = Float64) where {T} = ut_seg(T, (-1, 0), (0, 0), 0)
function ut_fan(::Type{T} = Float64) where {T}
    return Dict(:left => ut_seg(T, (0, 0), (0, 1), 1), :straight => ut_seg(T, (0, 0), (1, 0), 2),
                :right => ut_seg(T, (0, 0), (0, -1), 3), :uturn => ut_seg(T, (0, 0), (-1, 0), 4))
end

function ut_pinch(::Type{T} = Float64) where {T}
    return AbsCurve[ut_seg(T, (0, 0), (1, 0), 1), ut_seg(T, (1, 0), (1, 1), 2), ut_seg(T, (1, 1), (0, 1), 3), ut_seg(T, (0, 1), (0, 0), 4),
                    ut_seg(T, (1, 1), (2, 1), 5), ut_seg(T, (2, 1), (2, 2), 6), ut_seg(T, (2, 2), (1, 2), 7), ut_seg(T, (1, 2), (1, 1), 8)]
end

# All cyclic shifts of `v` and of its reverse: deterministic input orderings.
ut_orderings(v) = vcat([circshift(v, k) for k in 0:length(v)-1], [circshift(reverse(v), k) for k in 0:length(v)-1])

ut_ids(chain) = [c.segment_id for c in chain]
# Segment ids of a closed chain read cyclically, starting at the curve with id `first_id`.
function ut_cyclic_ids(chain, first_id)
    ids = ut_ids(chain)
    return circshift(ids, 1 - findfirst(==(first_id), ids))
end

# The connect_curves algorithm before it was split into helpers (first-match chaining, then first-match merging); oracle for the
# leftmost = false path.
function ut_legacy_connect_curves(curves)
    is_closed(curves) && return curves
    remaining = copy(curves)
    chains = Vector{Vector{AbsCurve}}()
    while !isempty(remaining)
        chain = AbsCurve[popfirst!(remaining)]
        extended = true
        while extended
            extended = false
            end_pt = curve(chain[end], 1.0)
            for j in eachindex(remaining)
                if is_overlaping(end_pt, curve(remaining[j], 0.0))
                    push!(chain, splice!(remaining, j))
                    extended = true
                    break
                end
            end
        end
        push!(chains, chain)
    end
    merged = true
    while merged && length(chains) > 1
        merged = false
        for i in eachindex(chains)
            end_pt = curve(chains[i][end], 1.0)
            for j in eachindex(chains)
                i == j && continue
                if is_overlaping(end_pt, curve(chains[j][1], 0.0))
                    chains[i] = vcat(chains[i], chains[j])
                    deleteat!(chains, j)
                    merged = true
                    break
                end
            end
            merged && break
        end
    end
    return reduce(vcat, chains; init = AbsCurve[])
end

@testset "connect_curves (leftmost = false unchanged)" begin
    # the refactored connect_curves reproduces the original first-match algorithm on closed, shuffled, open and branching inputs
    fan_input = AbsCurve[ut_fan_in(), values(ut_fan())...]
    for input in (AbsCurve[ut_square_sides()...], ut_spike(), ut_pinch(), fan_input), ordering in ut_orderings(input)
        @test ut_ids(connect_curves(ordering)) == ut_ids(ut_legacy_connect_curves(ordering))
    end
    # the spike in its natural order: first-match takes the straight wall, giving the outer loop and then the spike
    @test !is_closed(ut_spike())
    @test ut_ids(connect_curves(ut_spike())) == 1:7
    # Float32 curves
    rev32 = reverse(ut_spike(Float32))
    @test ut_ids(connect_curves(rev32)) == ut_ids(ut_legacy_connect_curves(rev32))
end

@testset "_chain_curves" begin
    sq = ut_square_sides()
    shuffled = AbsCurve[sq[3], sq[1], sq[4], sq[2]]

    # default leftmost = false: greedy first-match chains, the first curve starts the chain
    chains = _chain_curves(shuffled)
    @test chains isa Vector{Vector{AbsCurve}}
    @test [ut_ids(c) for c in chains] == [[3, 4, 1, 2]]
    @test _chain_curves(shuffled; leftmost = false) == chains
    @test ut_ids(shuffled) == [3, 1, 4, 2]            # input is not modified
    @test isempty(_chain_curves(AbsCurve[]))
    @test isempty(_chain_curves(AbsCurve[]; leftmost = true))

    # disconnected curves give one chain each, in input order
    far = ut_seg(Float64, (5, 5), (6, 5), 9)
    @test [ut_ids(c) for c in _chain_curves(AbsCurve[sq[1], far])] == [[1], [9]]

    # first-match branching: at (0,0) the first listed continuation wins
    fan = ut_fan()
    first_match = _chain_curves(AbsCurve[ut_fan_in(), fan[:straight], fan[:left]])
    @test [ut_ids(c) for c in first_match] == [[0, 2], [1]]
    # leftmost: a chain starts at a curve whose start point is not shared, the branch is resolved by the largest left turn,
    # whatever the input order
    for ordering in ut_orderings(AbsCurve[ut_fan_in(), fan[:straight], fan[:left]])
        @test [ut_ids(c) for c in _chain_curves(ordering; leftmost = true)] == [[0, 1], [2]]
    end

    # leftmost resolves the attachment branch of the spike into one closed loop independent of input order; first-match does not
    spike = ut_spike()
    for ordering in ut_orderings(spike)
        chains = _chain_curves(ordering; leftmost = true)
        @test length(chains) == 1
        @test _chain_is_closed(only(chains))
        @test ut_cyclic_ids(only(chains), 1) == [1, 6, 7, 2, 3, 4, 5]
    end
    @test [ut_ids(c) for c in _chain_curves(spike)] == [[1, 2, 3, 4, 5], [6, 7]]

    # Float32
    for ordering in ut_orderings(ut_spike(Float32))
        chains = _chain_curves(ordering; leftmost = true)
        @test length(chains) == 1
        @test ut_cyclic_ids(only(chains), 1) == [1, 6, 7, 2, 3, 4, 5]
    end

    # a pinch of two loops touching at a corner stays two closed loops: at (1,1) the left turn keeps the loop being traced
    pinch = ut_pinch()
    for ordering in ut_orderings(pinch)
        chains = _chain_curves(ordering; leftmost = true)
        @test length(chains) == 2
        @test all(_chain_is_closed, chains)
        @test sort([sort(ut_ids(c)) for c in chains]) == [[1, 2, 3, 4], [5, 6, 7, 8]]
        merged = _merge_chains!(chains; skip_closed = true)
        @test sort([sort(ut_ids(c)) for c in merged]) == [[1, 2, 3, 4], [5, 6, 7, 8]]
    end
end

@testset "_chain_start_index" begin
    # a curve whose start point is not shared with another remaining curve starts the chain
    c1 = ut_seg(Float64, (0, 0), (1, 0), 1)
    c2 = ut_seg(Float64, (0, 0), (0, 1), 2)
    c3 = ut_seg(Float64, (1, 0), (1, 1), 3)
    @test _chain_start_index(AbsCurve[c1, c2, c3]) == 3
    @test _chain_start_index(AbsCurve[c3, c1, c2]) == 1
    @test _chain_start_index(AbsCurve[c1, c3]) == 1
    # no unique start (a closed loop): the first curve
    @test _chain_start_index(ut_square_sides()) == 1
    @test _chain_start_index(circshift(ut_square_sides(), 2)) == 1
    # a single curve
    @test _chain_start_index(AbsCurve[c2]) == 1
    # the spike: curve 1 starts at an unshared point; among 2, 6, 7 only curve 7 does
    spike = ut_spike()
    @test _chain_start_index(spike) == 1
    sub = AbsCurve[spike[2], spike[6], spike[7]]
    @test sub[_chain_start_index(sub)].segment_id == 7
    # Float32
    @test _chain_start_index(AbsCurve[ut_seg(Float32, (0, 0), (1, 0), 1), ut_seg(Float32, (0, 0), (0, 1), 2), ut_seg(Float32, (1, 0), (1, 1), 3)]) == 3
end

@testset "_next_curve_index" begin
    a = ut_fan_in()
    end_pt = curve(a, 1.0)
    fan = ut_fan()
    far = ut_seg(Float64, (5, 5), (6, 5), 9)
    pick(remaining; kw...) = (j = _next_curve_index(remaining, a, end_pt; kw...); isnothing(j) ? nothing : remaining[j].segment_id)

    # no continuation: nothing
    @test _next_curve_index(AbsCurve[], a, end_pt) === nothing
    @test _next_curve_index(AbsCurve[far], a, end_pt) === nothing
    @test _next_curve_index(AbsCurve[far], a, end_pt; leftmost = true) === nothing

    # a single candidate is returned by index, other curves are skipped
    @test _next_curve_index(AbsCurve[far, fan[:right]], a, end_pt) == 2
    @test _next_curve_index(AbsCurve[far, fan[:right]], a, end_pt; leftmost = true) == 2

    # default: the first candidate in list order
    @test pick(AbsCurve[fan[:right], fan[:straight], fan[:left]]) == 3
    @test pick(AbsCurve[fan[:uturn], fan[:left]]) == 4
    @test _next_curve_index(AbsCurve[far, fan[:straight], fan[:left]], a, end_pt) == 2

    # leftmost: left > straight > right > U-turn, for every order of the candidates
    all4 = AbsCurve[fan[:uturn], fan[:right], fan[:straight], fan[:left]]
    for ordering in ut_orderings(all4)
        @test pick(ordering; leftmost = true) == 1
        @test pick(filter(c -> c.segment_id != 1, ordering); leftmost = true) == 2
        @test pick(filter(c -> c.segment_id in (3, 4), ordering); leftmost = true) == 3
        @test pick(filter(c -> c.segment_id == 4, ordering); leftmost = true) == 4
    end
    @test _next_curve_index(AbsCurve[far, fan[:right], fan[:left]], a, end_pt; leftmost = true) == 3

    # a U-turn counts as the sharpest right turn, also when it is off by roundoff; a turn short of a U-turn by 0.1 rad is a
    # sharp left turn and wins over the left turn
    near_uturn = ut_seg(Float64, (0, 0), (-1, 1e-10), 5)
    @test pick(AbsCurve[near_uturn, fan[:right]]; leftmost = true) == 3
    @test pick(AbsCurve[fan[:right], near_uturn]; leftmost = true) == 3
    sharp_left = ut_seg(Float64, (0, 0), (-1, 0.1), 6)
    @test pick(AbsCurve[fan[:left], sharp_left]; leftmost = true) == 6

    # Float32
    a32 = ut_fan_in(Float32)
    fan32 = ut_fan(Float32)
    cands = AbsCurve[fan32[:uturn], fan32[:right], fan32[:straight]]
    @test cands[_next_curve_index(cands, a32, curve(a32, 1.0f0); leftmost = true)].segment_id == 2
    cands = AbsCurve[fan32[:uturn], fan32[:right]]
    @test cands[_next_curve_index(cands, a32, curve(a32, 1.0f0); leftmost = true)].segment_id == 3
end

@testset "_chain_is_closed" begin
    sq = ut_square_sides()
    @test _chain_is_closed(sq)
    @test _chain_is_closed(circshift(sq, 1))
    @test !_chain_is_closed(sq[1:3])
    @test !_chain_is_closed(sq[1:1])
    # the quadrant arcs of the circle close up to roundoff
    @test _chain_is_closed(full_boundary(CircleBilliard(1.0)))
    # Float32
    @test _chain_is_closed(ut_pinch(Float32)[1:4])
    @test !_chain_is_closed(ut_pinch(Float32)[1:3])
end

@testset "_merge_chains!" begin
    c1 = ut_seg(Float64, (0, 0), (1, 0), 1)
    c2 = ut_seg(Float64, (1, 0), (2, 0), 2)
    c3 = ut_seg(Float64, (2, 0), (3, 0), 3)
    far = ut_seg(Float64, (5, 5), (6, 5), 9)

    # the end of one chain meets the start of another: they are joined, in place
    chains = Vector{AbsCurve}[AbsCurve[c3], AbsCurve[c1, c2]]
    merged = _merge_chains!(chains)
    @test merged === chains
    @test [ut_ids(c) for c in merged] == [[1, 2, 3]]

    # joins are repeated until none is left
    chains = Vector{AbsCurve}[AbsCurve[c3], AbsCurve[far], AbsCurve[c2], AbsCurve[c1]]
    @test sort([ut_ids(c) for c in _merge_chains!(chains)]) == [[1, 2, 3], [9]]

    # nothing to join, a single chain and no chains are left as they are
    chains = Vector{AbsCurve}[AbsCurve[c1], AbsCurve[far]]
    @test [ut_ids(c) for c in _merge_chains!(chains)] == [[1], [9]]
    @test [ut_ids(c) for c in _merge_chains!(Vector{AbsCurve}[AbsCurve[c1, c2]])] == [[1, 2]]
    @test isempty(_merge_chains!(Vector{AbsCurve}[]))

    # closed chains that touch at a point are joined by default, kept apart with skip_closed
    pinch = ut_pinch()
    loop_a = AbsCurve[pinch[3], pinch[4], pinch[1], pinch[2]]      # closed, starts and ends at (1,1)
    loop_b = AbsCurve[pinch[5], pinch[6], pinch[7], pinch[8]]      # closed, starts and ends at (1,1)
    @test _chain_is_closed(loop_a) && _chain_is_closed(loop_b)
    @test [ut_ids(c) for c in _merge_chains!(Vector{AbsCurve}[copy(loop_a), copy(loop_b)])] == [[3, 4, 1, 2, 5, 6, 7, 8]]
    kept = _merge_chains!(Vector{AbsCurve}[copy(loop_a), copy(loop_b)]; skip_closed = true)
    @test [ut_ids(c) for c in kept] == [[3, 4, 1, 2], [5, 6, 7, 8]]
    # skip_closed still joins open chains
    chains = Vector{AbsCurve}[AbsCurve[c1, c2], AbsCurve[c3]]
    @test [ut_ids(c) for c in _merge_chains!(chains; skip_closed = true)] == [[1, 2, 3]]
end
