# Synchray.jl

Special- and general-relativistic raytracing and radiative transfer for synchrotron emission, aimed at studying astrophysical jets and black holes (but applicable even more broadly!).


https://github.com/user-attachments/assets/7ef2649c-6297-4fa8-983c-9ea201995712


*Code for this example: https://plav.in/Synchray/viewing_angle (notebook).*

Current content: volumetric radiative transfer, SR, synchrotron Stokes I and linear polarization, autodiff, variety of built-in objects.

Designed for flexibility and extensibility, easy to define new objects, geometries, and emission models.

Fast – HD images in 60 FPS on a laptop in special relativity – suitable for interactive use and parameter exploration.

https://github.com/user-attachments/assets/c85f0d53-7d4c-458e-8102-b37cc7d0abb7

## Minimal quickstart: conical jet

```julia
using Synchray
import Synchray as S
using RectiGrids

# Image-plane grid
xs = range(-1.0, 1.0; length=256)
ys = range(-1.0, 1.0; length=256)
cam = S.CameraOrtho(;
    xys=grid(S.SVector, xs, ys),
    nz=200, ν=230.0, t=0.0)

jet = S.EmissionRegion(
    geometry = S.Geometries.Conical(;
        rotation_local_to_lab = RotY(0.0),
        φj = 0.03,
        z = 0.1..10.0,
    ),
    velocity = S.VelocitySpec(S.Directions.Axial(), S.beta, S.Profiles.Constant(0.99)),
    emission = S.SynchrotronEmission(
        B = S.BFieldSpec(
            S.Profiles.Axial(S.PowerLaw(-1; val0=1.0, s0=1.0)),
            S.Directions.Scalar(),
            b -> S.FullyTangled(b)
        ),
        electrons = S.Profiles.Axial(S.PowerLaw(-2; val0=1.0, s0=1.0)) => S.PowerLawElectrons(; p=2.5, γmin=1),
    ),
)

Iν = S.render(cam, S.prepare_for_computations(jet), S.Intensity())
# Iν is a 256×256 array of per-pixel specific intensities
```

`Unitful` inputs/outputs are supported: construct with unitful values then call `S.to_code_units(region)` and `S.to_code_units(cam)`, and use `S.withunits(S.render, cam, jet, S.Intensity())` to get unitful output intensity.

## From flat space to GR

A glowing ball at the origin with synchrotron power-law emission and an analytic radial profile. Same scene definitions, rendered with a Kerr-geodesic camera.:

```julia
using SynchrayGR
import Synchray as S, SynchrayGR as SGR
using RectiGrids, StaticArrays

bh = SGR.KerrBH(; spin = 0.9)   # at the origin, gravitational radius r_g = 1 lab unit (`position`, `rg` keywords)

# scene definition reused verbatim from Synchray.jl
ball = S.EmissionRegion(
    geometry = S.Geometries.Ball(S.Geometries.StationaryAtOrigin(), 8.0),   # ball radius, in lab units
    emission = S.SynchrotronEmission(
        B         = S.BFieldSpec(S.Profiles.Constant(1.0), S.Directions.Scalar(), b -> SVector(zero(b), zero(b), b)),
        electrons = S.Profiles.Radial(r -> exp(-(r / 4)^2)) =>                # analytic density profile
                    S.ScalingLawElectrons(; p = 2.5, Cj = 1.0, Ca = 1e-20),
    ),
) |> S.prepare_for_computations

# shared screen: 60° inclination, ±12 r_g field of view
camflat = S.CameraOrtho(;
    rotation_local_to_lab = RotY(60u"°"),
    xys = grid(SVector, x = range(-12, 12, length = 256), y = range(-12, 12, length = 256)),
    nz = 300, ν = 1.0, t = 0.0,
)

# any camera can render the same scene
# recommended full-GR camera in SynchrayGR.jl:
cam = SGR.CameraKerrGR(; camera = camflat, bh, nτ = 300, r_max = 8)   # integrate within 8 r_g of the hole
# other:
# cam = camflat  # flat-space camera from Synchray.jl (built above)
# cam = SGR.CameraKrangBare(; camera = camflat, bh, nτ = 300, r_max = 8)  # full-GR camera using Krang.jl geodesic computations; same results as CameraKerrGR, but less performant
# circular flows take the same black hole: SGR.CircularVelocity(; bh, rotation = SGR.Keplerian()), also SGR.ZAMO(), SGR.AngularVelocity(Ω), SGR.AngularMomentum(ℓ)

img = S.render(cam,  ball)                     # Stokes I     (intensity)
pol = S.render(cam,  ball, S.StokesLinear())   # Stokes I,Q,U   (StokesIQU; linear polarization)
# also S.OpticalDepth() and other options, as in flat space

# ...or run the same on the GPU (Metal, CUDA, ...)
using Metal, Adapt
ball32 = S.to_float_type(Float32, ball)                        # scene → Float32 (one float type throughout: camera, black hole, scene)
cam32  = Adapt.adapt(MtlArray, S.to_float_type(Float32, cam))  # camera → Float32, pixels on GPU
img = S.render(cam32, ball32)
# A lazy pixel grid (e.g. `grid(...)` built directly in Float32) is an isbits array that Adapt leaves on the host,
# so the render would silently run on the CPU: materialize it first (`to_float_type` above does), and keep its keys
# on the device with Adapt support in AxisKeys / NamedDims.
```

Render results for intensity (`img`) and linear polarization (`pol`, shown as polarized intensity with EVPA ticks) are below.<br>
Render times on an M5 MacBook Air: 🐢 CPU, 1 thread · 🐇 CPU, 4 threads · 🚀 GPU.

| camera | intensity | polarization |
|---|:---:|:---:|
| `CameraOrtho` — flat space, special relativity | ![flat](https://raw.githubusercontent.com/aplavin/SynchrayGR.jl/master/examples/images/minimal_ball_flat.png)<br>🐢 47 ms · 🐇 22 ms · 🚀 1.6 ms | ![flat pol](https://raw.githubusercontent.com/aplavin/SynchrayGR.jl/master/examples/images/minimal_ball_flat_pol.png)<br>🐢 134 ms · 🐇 61 ms · 🚀 2.5 ms |
| **`CameraKerrGR`** — Kerr geodesics | ![CameraKerrGR](https://raw.githubusercontent.com/aplavin/SynchrayGR.jl/master/examples/images/minimal_ball_kerrgr.png)<br>🐢 1.1 s · 🐇 473 ms · 🚀 32 ms | ![CameraKerrGR pol](https://raw.githubusercontent.com/aplavin/SynchrayGR.jl/master/examples/images/minimal_ball_kerrgr_pol.png)<br>🐢 1.2 s · 🐇 552 ms · 🚀 45 ms |
| `CameraKrangBare` — Kerr geodesics using Krang.jl, slower | ![CameraKrangBare](https://raw.githubusercontent.com/aplavin/SynchrayGR.jl/master/examples/images/minimal_ball_krangbare.png)<br>🐢 12 s · 🐇 4.2 s | ![CameraKrangBare pol](https://raw.githubusercontent.com/aplavin/SynchrayGR.jl/master/examples/images/minimal_ball_krangbare_pol.png)<br>🐢 12 s · 🐇 4.3 s |


## Validation

`SynchrayGR.jl` is validated against [ipole](https://github.com/AFD-Illinois/ipole) on a broad range of scenes.
