# [Poincaré–Birkhoff coordinates](@id manual-poincarebirkhoff)

```@meta
CurrentModule = BilliardGeometry
```

Boundary phase space is described by the Poincaré–Birkhoff coordinates
`(s, p)`: the arc length `s` along the boundary and the tangential momentum
`p = sin α`, where `α` is the angle to the normal. These coordinates are used
by the Husimi functions of QuantumBilliards.jl and by the Poincaré maps of
ClassicalBilliards.jl.

* [`PoincareBirkhoff`](@ref): coordinate type.
* [`pb_coords`](@ref): coordinates of a boundary point and velocity.
* [`pb_sectors`](@ref): boundary sectors of the full billiard.
* [`get_pb_curve`](@ref): curve that carries a given segment.

!!! info "TODO"
    Example computing `pb_coords` for a point on the stadium boundary and a
    figure of the `pb_sectors` of a symmetric billiard.
