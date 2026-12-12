# BilliardGeometry.jl

Planar billiard geometry for the Quantum Chaos Julia ecosystem: boundary curves,
domains, billiards, discrete symmetries and boundary quadrature nodes.
The package is used by
[QuantumBilliards.jl](https://quantum-chaos-julia.github.io/QuantumBilliards.jl/stable/)
(quantum spectra and eigenstates) and ClassicalBilliards.jl (classical dynamics).

```@docs
BilliardGeometry
```

## Installation

```julia
using Pkg
Pkg.add(url = "https://github.com/Quantum-Chaos-Julia/BilliardGeometry.jl")
```

Plotting recipes live in the separate package BilliardGeometryPlotting.jl
(Makie based), see [Plotting](@ref) below.

## Overview

!!! info "TODO"
    Add a diagram of the type hierarchy `AbsCurve → AbsDomain → AbsBilliard`.

A billiard ([`AbsBilliard`](@ref)) stores

* a `fundamental_domain` ([`AbsDomain`](@ref)) built from boundary curves
  ([`AbsCurve`](@ref)), each carrying a boundary condition
  ([`AbsBoundaryCondition`](@ref)), and
* a [`SymmetryRegistry`](@ref) of the non-identity elements of its discrete
  symmetry group.

The complete physical boundary is reconstructed by [`full_boundary`](@ref).

| Page | Content |
|:-----|:--------|
| [Curves](manual/curves.md) | parametrization, tangents, normals, curvature, arc length |
| [Domains](manual/domains.md) | simple domains, polygons, wedges, polar domains |
| [Composite domains](manual/composite.md) | unions of simple domains joined by transparent curves |
| [Holes and multiply connected domains](manual/holes.md) | `DomainHole`, `SymmetricHole`, `SymmetrizedHoles` |
| [Barriers](manual/barriers.md) | barrier curves inside a domain |
| [Symmetries](manual/symmetries.md) | reflections, rotations, registries, orbits |
| [Boundary quadrature](manual/quadrature.md) | samplers and Kress grading |
| [Poincaré–Birkhoff coordinates](manual/poincarebirkhoff.md) | boundary phase-space coordinates |
| [Creating new billiards](manual/new_billiards.md) | implementing a new `AbsBilliard` |
| [Billiard catalogue](catalogue.md) | every predefined billiard with a figure |

## Plotting

```julia
using BilliardGeometry, CairoMakie, BilliardGeometryPlotting
fig = Figure(); ax = Axis(fig[1, 1]; aspect = DataAspect())
plot_domain!(ax, StadiumBilliard(0.5))
fig
```
