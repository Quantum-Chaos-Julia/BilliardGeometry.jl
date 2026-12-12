# [Billiard catalogue](@id catalogue)

```@meta
CurrentModule = BilliardGeometry
```

```@setup cat
using BilliardGeometry, StaticArrays
using CairoMakie, BilliardGeometryPlotting
CairoMakie.activate!(type = "png")

function show_billiard(b)
    fig = Figure(size = (700, 320))
    plot_domain!(Axis(fig[1, 1]; aspect = DataAspect(), title = "full"), b)
    plot_domain!(Axis(fig[1, 2]; aspect = DataAspect(), title = "fundamental"), b; fundamental_only = true)
    return fig
end
```

Every predefined billiard with its full boundary and its symmetry-reduced
fundamental domain. Click the type name for the constructor arguments.

## Integrable and mixed

### CircleBilliard
[`CircleBilliard`](@ref)
```@example cat
show_billiard(CircleBilliard(1.0))
```

### EllipseBilliard
[`EllipseBilliard`](@ref)
```@example cat
show_billiard(EllipseBilliard(1.0, 0.6))
```

### RectangleBilliard
[`RectangleBilliard`](@ref)
```@example cat
show_billiard(RectangleBilliard(1.0, 0.6))
```

### TriangleBilliard
[`TriangleBilliard`](@ref)
```@example cat
show_billiard(TriangleBilliard(2pi / 7, 1.0))
```

### MushroomBilliard
[`MushroomBilliard`](@ref)
```@example cat
show_billiard(MushroomBilliard(0.5))
```

### LemonBilliard
[`LemonBilliard`](@ref)
```@example cat
show_billiard(LemonBilliard(0.5))
```

## Smooth deformations

### LimaconBilliard
[`LimaconBilliard`](@ref)
```@example cat
show_billiard(LimaconBilliard(0.3))
```

### PolarBilliard
[`PolarBilliard`](@ref)
```@example cat
show_billiard(PolarBilliard([0.0, 0.0, 0.0, 0.3]))
```

### ProsenBilliard
[`ProsenBilliard`](@ref)
```@example cat
show_billiard(ProsenBilliard(0.2))
```

### C3Billiard
[`C3Billiard`](@ref)
```@example cat
show_billiard(C3Billiard(0.2))
```

### StarBilliard
[`StarBilliard`](@ref)
```@example cat
show_billiard(StarBilliard(1.0, 0.2, 5))
```

## Chaotic with straight segments

### StadiumBilliard
[`StadiumBilliard`](@ref)
```@example cat
show_billiard(StadiumBilliard(0.5))
```

### SquashBilliard
[`SquashBilliard`](@ref)
```@example cat
show_billiard(SquashBilliard(0.5))
```

### CutCircleBilliard
[`CutCircleBilliard`](@ref)
```@example cat
show_billiard(CutCircleBilliard(0.5))
```

### PolygonBilliard
[`PolygonBilliard`](@ref)
```@example cat
show_billiard(PolygonBilliard([SVector(0.0, 0.0), SVector(1.0, 0.3), SVector(1.2, 1.0), SVector(0.2, 0.8)]))
```

## With holes

### AnnularBilliard
[`AnnularBilliard`](@ref)
```@example cat
show_billiard(AnnularBilliard(0.3, 0.2))
```

### SinaiBilliard
[`SinaiBilliard`](@ref)
```@example cat
show_billiard(SinaiBilliard(1.0, 0.3))
```

### GeneralizedSinaiBilliard
[`GeneralizedSinaiBilliard`](@ref)
```@example cat
show_billiard(GeneralizedSinaiBilliard(0.5, 0.3))
```

### SquareWithinSquareBilliard
[`SquareWithinSquareBilliard`](@ref)
```@example cat
show_billiard(SquareWithinSquareBilliard(1.0))
```

### JuliaBilliard
[`JuliaBilliard`](@ref)
```@example cat
show_billiard(JuliaBilliard(0.2, 0.5))
```

### C6C3HoleBilliard
[`C6C3HoleBilliard`](@ref)
```@example cat
show_billiard(C6C3HoleBilliard(0.1, 0.1))
```

## With barriers

### RectangleBarrierBilliard
[`RectangleBarrierBilliard`](@ref)
```@example cat
show_billiard(RectangleBarrierBilliard(0.5))
```
