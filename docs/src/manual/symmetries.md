# [Symmetries](@id manual-symmetries)

```@meta
CurrentModule = BilliardGeometry
```

```@setup sym
using BilliardGeometry, StaticArrays
using CairoMakie, BilliardGeometryPlotting
CairoMakie.activate!(type = "png")
```

The symmetries are purely geometric ([`AbsSymmetry`](@ref)); representations and
parities are chosen by the solvers (see the QuantumBilliards manual).

## Symmetry operations

| Type | Action |
|:-----|:-------|
| [`XAxisReflection`](@ref) | `y → -y` |
| [`YAxisReflection`](@ref) | `x → -x` |
| [`XYAxisReflection`](@ref) | `(x, y) → (-x, -y)` |
| [`DiagonalReflection`](@ref) | `(x, y) → (y, x)` |
| [`AntiDiagonalReflection`](@ref) | `(x, y) → (-y, -x)` |
| [`NFoldRotation`](@ref) | rotation by `2π/n` |
| [`CompositeReflection`](@ref) | generator set of reflections |

```@example sym
apply_symmetry(DiagonalReflection(), SVector(0.3, 0.1))
```

## Symmetry registries

A [`SymmetryRegistry`](@ref) holds the non-identity elements of the group of a
billiard. It is built from generators by [`register_symmetries`](@ref), or with
the shortcuts [`D2_symmetry`](@ref), [`D4_symmetry`](@ref), [`Dn_symmetry`](@ref)
and [`Cn_symmetry`](@ref).

```@example sym
register_symmetries(XAxisReflection(), YAxisReflection())
```

```@example sym
stadium = StadiumBilliard(0.5)
get_symmetries(stadium)
```

## Finding the symmetries of a billiard

* [`get_symmetries`](@ref): generators of the registered group.
* [`get_symmetry_group`](@ref): the full group, restricted to elements that map
  every hole onto itself.
* [`compatible_symmetries`](@ref) and [`symmetry_of`](@ref).
* [`log_billiard`](@ref) prints a summary of a billiard, including its symmetries.

```@example sym
get_symmetry_group(SinaiBilliard(1.0, 0.3))
```

!!! info "TODO"
    Explain how a billiard with no registered symmetries can still be checked
    for a symmetry (e.g. apply a candidate to boundary points).

## Symmetry orbits

A [`SymmetryOrbitMap`](@ref) maps fundamental boundary nodes to their images in
the full boundary. See [`symmetry_orbit`](@ref), [`orbit_size`](@ref),
[`fundamental_size`](@ref), [`full_size`](@ref),
[`symmetry_index_orbits`](@ref) and [`group_symmetry_orbits`](@ref).

!!! info "TODO"
    Small example of an orbit map on the stadium boundary.
