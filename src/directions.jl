"""
Module for field direction types.

Direction types specify how field vectors (B-field, velocity) are oriented 
in space relative to the geometry.
"""
module Directions

"""
    AbstractDirection

Abstract type for field direction specifications.
"""
abstract type AbstractDirection end

"""
    Scalar <: AbstractDirection

No directional component - returns scalar 1.
Used for isotropically tangled fields where only the magnitude matters.
"""
struct Scalar <: AbstractDirection end

"""
    Axial <: AbstractDirection

Field direction along the geometry's primary axis.
"""
struct Axial <: AbstractDirection end

"""
    Radial <: AbstractDirection

Field direction radially outward from the origin.
"""
struct Radial <: AbstractDirection end

"""
    Streamline <: AbstractDirection

Along the geometry's surfaces of constant `η = ρ / R(z)`, for an envelope `R ∝ z^a`: in the meridional plane,
away from the apex, `∝ a·ρ ρ̂ + z ẑ`. The streamlines of a self-similar `Parabolic` jet; `Radial` for `Conical` (`a = 1`).
"""
struct Streamline <: AbstractDirection end

"""
    Toroidal <: AbstractDirection

Field direction perpendicular to both the axis and radial direction.
Forms azimuthal loops around the axis.
"""
struct Toroidal <: AbstractDirection end

"""
    HelicalAT{T} <: AbstractDirection

Field direction as a helical mix of axial and toroidal components.

# Fields
- `ψ::T`: Pitch angle (angle between field and axis). ψ=0 → axial, ψ=90° → toroidal.
"""
struct HelicalAT{T} <: AbstractDirection
    ψ::T
end

"""
    HelicalRT{T} <: AbstractDirection

Field direction as a mix of radial (from origin) and toroidal components.

# Fields
- `ψ::T`: Mixing angle. ψ=0 → radial (from origin), ψ=90° → toroidal (azimuthal around axis).
"""
struct HelicalRT{T} <: AbstractDirection
    ψ::T
end

end # module Directions

"""
    field_direction(dir::AbstractDirection, geometry, x4) -> SVector{3} or scalar

Compute the field direction unit vector (or scalar for Scalar direction) 
at spacetime position `x4` for the given geometry.

For `Scalar`, returns `1` (no direction).
For vector directions, returns a unit 3-vector derived from the geometry at position `x4`.
"""
function field_direction end

@inline is_time_independent(::Union{Directions.Scalar, Directions.Axial, Directions.Radial, Directions.Streamline,
    Directions.Toroidal, Directions.HelicalAT, Directions.HelicalRT}) = true

@inline field_direction(::Directions.Scalar, geom, x4) = 1

@inline field_direction(::Directions.Axial, geom, x4) = geometry_axis(geom)

@inline field_direction(::Directions.Radial, geom, x4) = begin
    r = @swiz x4.xyz
    r_norm = norm(r)
    return iszero(r_norm) ? zero(r) : r / r_norm
end

# dρ/dz = a·ρ/z along ρ = η·R(z)
@inline field_direction(::Directions.Streamline, geom, x4) = begin
    axis = geometry_axis(geom)
    (; z, r_perp) = _cylindrical_coords(axis, x4)
    v = _envelope_exponent(geom) * r_perp + z * axis
    v_norm = norm(v)
    return iszero(v_norm) ? zero(v) : v / v_norm
end

@inline field_direction(::Directions.Toroidal, geom, x4) = begin
    axis = geometry_axis(geom)
    (; r_perp, ρ) = _cylindrical_coords(axis, x4)

    return iszero(ρ) ? zero(axis) : cross(axis, r_perp / ρ)
end

prepare_own_fields(h::Directions.HelicalAT) = @modify(Geometries.AngleTrigCached_fromangle, h.ψ)
prepare_own_fields(h::Directions.HelicalRT) = @modify(Geometries.AngleTrigCached_fromangle, h.ψ)

@inline field_direction(h::Directions.HelicalAT, geom, x4) = begin
    axis = geometry_axis(geom)
    (; r_perp, ρ) = _cylindrical_coords(axis, x4)

    e_phi = iszero(ρ) ? zero(axis) : cross(axis, r_perp / ρ)

    sψ, cψ = sincos(h.ψ)
    v = cψ * axis + sψ * e_phi
    return iszero(v) ? zero(v) : v / norm(v)
end

@inline field_direction(h::Directions.HelicalRT, geom, x4) = begin
    axis = geometry_axis(geom)
    r = @swiz x4.xyz
    r_norm = norm(r)
    (; r_perp, ρ) = _cylindrical_coords(axis, x4)

    # Radial: from origin (same as Directions.Radial)
    e_r = iszero(r_norm) ? zero(r) : r / r_norm
    # Toroidal: azimuthal around axis (same as Directions.Toroidal)
    e_phi = iszero(ρ) ? zero(axis) : cross(axis, r_perp / ρ)

    sψ, cψ = sincos(h.ψ)
    v = cψ * e_r + sψ * e_phi
    # e_r and e_phi are orthogonal, so v is already unit length (when non-zero)
    return v
end
