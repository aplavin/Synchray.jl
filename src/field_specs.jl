"""
    BFieldSpec{Tscale, Tdir, Twrap}

Specification for magnetic field with direction, magnitude profile, and wrapping.

When used in `SynchrotronEmission`, the resulting field is interpreted as the
**comoving-frame** (plasma rest frame) magnetic field.

# Fields
- `scale::Tscale`: Profile that returns scalar field strength, callable as `scale(geom, x4)`
- `dir::Tdir`: Direction type from `Directions` module
- `wrap::Twrap`: Function that wraps field magnitude into `AbstractMagneticField` type

# Example
```julia
B = BFieldSpec(
    Profiles.Axial(s -> s^-1),
    Directions.HelicalAT(π/4),
    b -> TangledOrderedMixture(b; ordered_fraction=0.8)
)
```
"""
struct BFieldSpec{Tscale,Tdir,Twrap}
    scale::Tscale
    dir::Tdir
    wrap::Twrap
end

"""
    BFieldSum{Tterms, Twrap}

Magnetic field whose vector is a sum of terms, each a strength profile times a direction: `wrap(Σ scale(geom, x4) * dir)`.
Comoving-frame in `SynchrotronEmission`, as `BFieldSpec`.

# Fields
- `terms::Tterms`: Tuple of `scale => dir` pairs, each as the `scale` and `dir` of `BFieldSpec`
- `wrap::Twrap`: Function that wraps the summed field vector into `AbstractMagneticField` type

# Example
```julia
# poloidal ∝ z⁻² plus toroidal ∝ z⁻¹: the pitch angle grows outward
B = BFieldSum((
    Profiles.Axial(PowerLaw(-2; val0=1e-3, s0=1.0)) => Directions.Axial(),
    Profiles.Axial(PowerLaw(-1; val0=2e-4, s0=1.0)) => Directions.Toroidal(),
), b -> b)
```
"""
struct BFieldSum{Tterms<:Tuple,Twrap}
    terms::Tterms
    wrap::Twrap
end

"""
    VelocitySpec{Tdir, Tkind, Tscale}

Specification for velocity field with direction, speed type, and magnitude profile.

# Fields
- `dir::Tdir`: Direction type from `Directions` module
- `kind::Tkind`: Function specifying speed type (`beta` or `gamma`)
- `scale::Tscale`: Profile that returns scalar speed value, callable as `scale(geom, x4)`

# Constructors
```julia
VelocitySpec(dir, scale)  # defaults to gamma
VelocitySpec(dir, kind, scale)
```

# Example
```julia
# Constant Lorentz factor
velocity = VelocitySpec(Directions.Axial(), Profiles.Constant(10.0))

# Beta varying with position
velocity = VelocitySpec(
    Directions.Radial(),
    beta,
    Profiles.Natural(c -> 0.9 * (1 - c.η^2))
)
```
"""
struct VelocitySpec{Tdir, Tkind, Tscale}
    dir::Tdir
    kind::Tkind
    scale::Tscale
end

VelocitySpec(dir, scale) = VelocitySpec(dir, gamma, scale)

"""
    CombinedVelocity{T1, T2}

Sum of two velocity specifications. β-vectors are added in the lab frame,
then the 4-velocity is constructed from the combined β.

# Example
```julia
# Radial + rotation
velocity = VelocitySpec(Directions.Radial(), beta, Profiles.Transverse(β_cross)) +
           VelocitySpec(Directions.Toroidal(), beta, Profiles.RigidRotation(0.1, 1u"pc"))
```
"""
struct CombinedVelocity{T1, T2}
    v1::T1
    v2::T2
end

Base.:(+)(v1::VelocitySpec, v2::VelocitySpec) = CombinedVelocity(v1, v2)
Base.:(+)(v1::VelocitySpec, v2::CombinedVelocity) = CombinedVelocity(v1, v2)
Base.:(+)(v1::CombinedVelocity, v2::VelocitySpec) = CombinedVelocity(v1, v2)
Base.:(+)(v1::CombinedVelocity, v2::CombinedVelocity) = CombinedVelocity(v1, v2)


# Time-independence trait: AND of components. `wrap` only sees the field vector.
@inline is_time_independent(b::BFieldSpec) =
    is_time_independent(b.scale) && is_time_independent(b.dir)
@inline is_time_independent(b::BFieldSum) =
    unrolled_all(((scale, dir),) -> is_time_independent(scale) && is_time_independent(dir), b.terms)
@inline is_time_independent(v::VelocitySpec) =
    is_time_independent(v.dir) && is_time_independent(v.scale)
@inline is_time_independent(v::CombinedVelocity) =
    is_time_independent(v.v1) && is_time_independent(v.v2)

@unstable begin
to_code_units_own_fields(bspec::BFieldSpec) = @modify(s -> _profile_to_code_units(s; valu=UCTX.B0), bspec.scale)
to_code_units_own_fields(bsum::BFieldSum) = @modify(s -> _profile_to_code_units(s; valu=UCTX.B0), bsum.terms |> Elements() |> _.first)
to_code_units_own_fields(vspec::VelocitySpec) = @modify(s -> _profile_to_code_units(s; valu=1), vspec.scale)
end
