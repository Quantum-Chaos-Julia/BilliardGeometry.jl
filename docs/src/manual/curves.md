# [Curves](@id manual-curves)

```@meta
CurrentModule = BilliardGeometry
```

```@setup curves
using BilliardGeometry, StaticArrays
using CairoMakie, BilliardGeometryPlotting
CairoMakie.activate!(type = "png")
```

Every boundary curve is an [`AbsCurve`](@ref) parametrized by `t ∈ [0, 1]`.
A curve carries its arc `length`, an `orientation` (`±1`, which side is inside),
a boundary condition `bc` and the identifiers `domain_id` and `segment_id`.

## Curve types

| Type | Description |
|:-----|:------------|
| [`LineSegment`](@ref) | straight segment between two points |
| [`CircleSegment`](@ref) | circular arc |
| [`PolarSegment`](@ref) | polar curve `r(φ)` given by a function |
| [`FourierCoeffPolarSegment`](@ref) | polar curve given by Fourier coefficients |
| [`CompositeCurve`](@ref) | consecutive curves treated as one |

```@example curves
line = LineSegment([0.0, 0.0], [1.0, 1.0])
arc  = CircleSegment(1.0, 2pi, 0.0, 0.0, 0.0)          # R, arc_angle, shift_angle, x0, y0
polar = PolarSegment(φ -> 1.0 + 0.2cos(3φ))
nothing # hide
```

## Evaluation

[`curve`](@ref) evaluates a point (or a vector of points) on the curve.

```@example curves
curve(line, 0.5), curve(arc, [0.0, 0.25, 0.5])
```

## Tangents, normals and curvature

```@example curves
t = 0.25
(tangent = tangent(arc, t), unit_tangent = tangent_vec(arc, t),
 normal = normal_vec(arc, t), curvature = curvature(arc, t))
```

[`tangent`](@ref) is the derivative `r'(t)`, [`tangent_2`](@ref) the second
derivative; [`tangent_vec`](@ref) and [`normal_vec`](@ref) are unit vectors.
Generic fallbacks use automatic differentiation and are specialized for
lines and circles.

!!! info "TODO"
    Explain the normal direction convention (outward for `orientation = 1`).

## Arc length

```@example curves
arc_length(line, 0.5), line.length
```

See also [`construct_arc_length_interpolation`](@ref) and [`invert_curve`](@ref).

## Domain function

[`domain_fun`](@ref) is negative inside the region bounded by the curve;
[`is_inside`](@ref) tests points.

```@example curves
fig = Figure(size = (450, 400))
plot_domain_fun!(fig, polar; xlim = (-1.5, 1.5), ylim = (-1.5, 1.5))
fig
```

## Plotting curves

```@example curves
fig = Figure(size = (450, 400))
ax = Axis(fig[1, 1]; aspect = DataAspect())
plot_curve!(ax, line); plot_curve!(ax, arc); plot_curve!(ax, polar)
fig
```

## Boundary conditions

| Type | Meaning |
|:-----|:--------|
| [`SpecularReflection`](@ref) | physical wall |
| [`SymmetryWall`](@ref) | symmetry cut of a fundamental domain |
| [`Transparent`](@ref) | internal join between subdomains |
| [`PeriodicX`](@ref) | periodic in `x` |
| [`QuantumSolverIgnore`](@ref) | virtual edge excluded from the solver boundary |

!!! info "TODO"
    Example of changing a boundary condition with [`update_boundary_condition`](@ref).
