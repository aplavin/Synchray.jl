"""
Module for geometry types and coordinate transformations.

Geometries define the shape, boundaries, and natural coordinate systems
for emission regions.
"""
module Geometries

using ..Synchray
import ..Synchray as S

"""
    AbstractGeometry

Abstract type for emission region geometries.

Required interface:
- `z_interval(geom, ray)` - ray intersection interval
- `is_inside(geom, x4)` - containment test
- `natural_coords(geom, x4)` - natural coordinates as NamedTuple

Oriented geometries also define `rotation_local_to_lab(geom)`, so `r_lab = rotation_local_to_lab(geom) * r_local`.
The local `ẑ` is the geometry axis (`geometry_axis(geom)`), and azimuths around it are measured
from the local `x̂` toward `ŷ`.
"""
abstract type AbstractGeometry end

# ============================================================================
# Conical Geometry
# ============================================================================

"""Helper struct for caching trig values"""
struct AngleTrigCached{T}
	sin::T
	cos::T
	tan::T
end

Base.sin(x::AngleTrigCached) = x.sin
Base.cos(x::AngleTrigCached) = x.cos
Base.tan(x::AngleTrigCached) = x.tan
Base.sincos(x::AngleTrigCached) = (x.sin, x.cos)
AngleTrigCached_fromangle(φ) = AngleTrigCached(sin(φ), cos(φ), tan(φ))

"""
    Conical(; rotation_local_to_lab, φj, z)

Cone around the local `ẑ` axis with apex at the origin, truncated to `z`.

# Fields
- `rotation_local_to_lab::TR`: a `Rotation{3}`, e.g. `RotY(θ)`; see `AbstractGeometry`
- `φj::Tφ`: Half-opening angle
- `z::Tz`: Axial extent interval (along-axis coordinate range); empty: nothing inside
"""
@kwdef struct Conical{TR<:S.Rotation{3}, Tφ, Tz} <: AbstractGeometry
	rotation_local_to_lab::TR
	φj::Tφ
	z::Tz
end



"""
    InertialWorldline{TX, TU}

Inertial (constant-velocity) worldline: `x(τ) = x0 + u * τ`.

# Fields
- `x0::TX`: Reference spacetime event (`FourPosition`)
- `u::TU`: Constant 4-velocity (`FourVelocity`)
"""
@kwdef struct InertialWorldline{TX, TU}
	x0::TX
	u::TU
end

"""
    StationaryAtOrigin

Singleton worldline: position fixed at the spatial origin, 4-velocity at rest in
the lab frame. Used as `Ball.center` to express a static spherical emission
region centered at the origin, with `+ẑ` as the conventional polar axis.
"""
struct StationaryAtOrigin end

"""
    Ellipsoid{TW, TS} <: AbstractGeometry

Ellipsoidal body moving along a worldline. The shape is defined in the rest frame.

# Fields
- `center::TW`: Worldline of the center of the ellipsoid (an `InertialWorldline`)
- `sizes::TS`: Rest-frame semi-axes `SVector{3}` (x, y, z in rest frame)
"""
@kwdef struct Ellipsoid{TW, TS} <: AbstractGeometry
	center::TW
	sizes::TS
end

"""
    Cylindrical(; rotation_local_to_lab, radius, z)

Cylinder around the local `ẑ` axis, truncated to `z`.

# Fields
- `rotation_local_to_lab::TR`: a `Rotation{3}`, e.g. `RotY(θ)`; see `AbstractGeometry`
- `radius::TRadius`: Cylinder radius (constant)
- `z::Tz`: Axial extent interval
"""
@kwdef struct Cylindrical{TR<:S.Rotation{3}, TRadius, Tz} <: AbstractGeometry
	rotation_local_to_lab::TR
	radius::TRadius
	z::Tz
end

"""
    Ball{TW, TS} <: AbstractGeometry

Spherical body moving along a worldline. Same as `Ellipsoid` but with a single radius.
The `z_interval` implementation is significantly faster because it avoids the rest-frame
Lorentz boost, using Minkowski inner product invariance instead.

# Fields
- `center::TW`: Worldline of the center (e.g., `InertialWorldline`)
- `size::TS`: Rest-frame radius (scalar)
"""
@kwdef struct Ball{TW, TS} <: AbstractGeometry
	center::TW
	size::TS
end

"""
    Parabolic(; rotation_local_to_lab, R_ref, z_ref, a, z)

Generalized power-law envelope around the local `ẑ` axis: `R(z) = R_ref · (z / z_ref)^a`.

Interpolates between cylindrical (`a → 0`), parabolic (`a = 1/2`),
and conical (`a = 1`) shapes. For self-consistent jet models,
conservation laws dictate profile scalings that depend on `a`:
- Poloidal B: `B_p ∝ z^(-2a)` (magnetic flux conservation)
- Toroidal B: `B_φ ∝ z^(-a)` (flux freezing)
- Density:    `n_e ∝ z^(-2a)` (particle flux conservation, constant Γ)

# Fields
- `rotation_local_to_lab::TR`: a `Rotation{3}`, e.g. `RotY(θ)`; see `AbstractGeometry`
- `R_ref::TR_ref`: Envelope radius at `z = z_ref`
- `z_ref::Tz_ref`: Reference axial distance
- `a::Ta`: Shape exponent (must satisfy `0 < a ≤ 1`)
- `z::Tz`: Axial extent interval; empty: nothing inside

A `Conical` with half-angle `φj` is equivalent to
`Parabolic(; rotation_local_to_lab, R_ref = z_ref * tan(φj), z_ref = <any>, a = 1, z)`.
"""
@kwdef struct Parabolic{TR<:S.Rotation{3}, TR_ref, Tz_ref, Ta, Tz} <: AbstractGeometry
	rotation_local_to_lab::TR
	R_ref::TR_ref
	z_ref::Tz_ref
	a::Ta
	z::Tz

	function Parabolic(rotation_local_to_lab::S.Rotation{3}, R_ref, z_ref, a, z)
		@assert 0 < S._value(a) ≤ 1 "shape exponent a must satisfy 0 < a ≤ 1, got a=$a"
		return new{typeof(rotation_local_to_lab), typeof(R_ref), typeof(z_ref), typeof(a), typeof(z)}(rotation_local_to_lab, R_ref, z_ref, a, z)
	end
end


"""
    PowerLawDisk{Tr, Th, Tref, Ta} <: AbstractGeometry

Accretion disk with power-law half-thickness profile `h(r) = h_ref · (r / r_ref)^a`.

The disk is centered at the origin with spin axis along +z. Contains points where
`r ∈ r_range` and `|z| ≤ h(r)`.

# Shape exponents
- `a = 0`: constant thickness (slab)
- `a = 1/2`: parabolic flaring
- `a = 1`: conical (h/r = const)

# Fields
- `r_range`: radial extent (e.g., `r_isco .. 50.0`)
- `h_ref`: half-thickness at the reference radius
- `r_ref`: reference radius for the thickness profile
- `a`: power-law exponent
"""
@kwdef struct PowerLawDisk{Tr, Th, Tref, Ta} <: AbstractGeometry
	r_range::Tr
	h_ref::Th
	r_ref::Tref
	a::Ta
end

"""
    GeometryUnion{T <: Tuple} <: AbstractGeometry

Union of multiple geometries. A point is inside if it is inside any component.
"""
struct GeometryUnion{T <: Tuple} <: AbstractGeometry
    geometries::T
end
GeometryUnion(geoms...) = GeometryUnion(geoms)

end # module Geometries


@inline rotation_local_to_lab(g::Union{Geometries.Conical, Geometries.Cylindrical, Geometries.Parabolic}) = g.rotation_local_to_lab
@inline geometry_axis(g::Geometries.AbstractGeometry) = rotation_local_to_lab(g)[:, 3]

@unstable begin
# Rotation parametrizations (e.g. Euler angles) recompute their trig on every use: store the matrix.
prepare_own_fields(g::Geometries.Conical) = @p let
	g
	@modify(Geometries.AngleTrigCached_fromangle, __.φj)
	@modify(RotMatrix, __.rotation_local_to_lab)
end
prepare_own_fields(g::Geometries.Cylindrical) = @modify(RotMatrix, g.rotation_local_to_lab)
prepare_own_fields(g::Geometries.Parabolic) = @p let
	g
	@modify(FixedExponent, __.a)
	@modify(RotMatrix, __.rotation_local_to_lab)
end

to_code_units_own_fields(g::Geometries.Conical) = @modify(x -> _u_to_code(x, UCTX.L0), g.z)
to_code_units_own_fields(g::Geometries.Cylindrical) = modify(x -> _u_to_code(x, UCTX.L0), g, @o _.radius _.z)
to_code_units_own_fields(g::Geometries.Parabolic) = modify(x -> _u_to_code(x, UCTX.L0), g, @o _.R_ref _.z_ref _.z)
to_code_units_own_fields(g::Geometries.Ellipsoid) = @modify(x -> _u_to_code(x, UCTX.L0), g.sizes)
to_code_units_own_fields(g::Geometries.Ball) = @modify(x -> _u_to_code(x, UCTX.L0), g.size)
to_code_units_own_fields(wl::Geometries.InertialWorldline) = @modify(x -> _u_to_code(x, UCTX.L0), wl.x0)
end

@inline four_velocity(g::Geometries.Ellipsoid, x4) = four_velocity(g.center)
@inline four_velocity(wl::Geometries.InertialWorldline) = wl.u

# Not the worldline-based geometries: their is_inside reads x4.t via x4 - g.center.x0.
@inline is_time_independent(::Union{Geometries.Conical, Geometries.Cylindrical, Geometries.Parabolic, Geometries.PowerLawDisk,
	Geometries.Ball{Geometries.StationaryAtOrigin}}) = true

@inline rotation_local_to_lab(g::Geometries.Ball{Geometries.StationaryAtOrigin}) = one(RotMatrix3{float(typeof(g.size))})


@inline four_velocity(g::Geometries.Ball, x4) = four_velocity(g.center)
@inline four_velocity(g::Geometries.Ball{Geometries.StationaryAtOrigin}, x4) =
	FourVelocity(one(eltype(x4)), zero(@swiz x4.xyz))

@inline function is_inside(g::Geometries.Ball, x4)
	u = g.center.u
	Δ = x4 - g.center.x0
	# Project out the worldline direction: Δ_perp = Δ + η(Δ,u) u, so η(Δ_perp,u) = 0.
	τ_offset = -minkowski_dot(Δ, u)
	Δ_perp = Δ - τ_offset * u
	# Rest-frame spatial distance²
	return minkowski_dot(Δ_perp, Δ_perp) ≤ g.size^2
end

@inline is_inside(g::Geometries.Ball{Geometries.StationaryAtOrigin}, x4) =
	x4.x^2 + x4.y^2 + x4.z^2 ≤ g.size^2

@inline function z_interval(g::Geometries.Ball, ray::Ray)
	# Worldtube of a rigid sphere moving with constant 4-velocity u.
	# For a sphere (all sizes equal), the quadratic can be solved directly from
	# Minkowski inner products, without Lorentz-boosting to the rest frame.
	# Key identity: for V ⊥ u (Minkowski), |v_rest|² = η(V,V).
	@assert g.center isa Geometries.InertialWorldline
	u = g.center.u
	Δ0 = ray.x0 - g.center.x0
	kdir = direction4(ray)

	a = minkowski_dot(u, kdir)
	b = minkowski_dot(u, Δ0)

	e00 = minkowski_dot(Δ0, Δ0)
	e11 = minkowski_dot(kdir, kdir)
	e01 = minkowski_dot(Δ0, kdir)

	p1_sq = e11 + a^2
	p01   = e01 + a * b

	R_sq = g.size^2
	A = p1_sq / R_sq
	B = 2 * p01 / R_sq

	# Numerically stable discriminant.  The naïve B²−4AC loses all Float32
	# precision when the sphere is far from the camera (B² and 4AC are both
	# ~O(d⁴/R⁴) while D is only ~O(d²/R²)).
	# Factor as D = 4/R² · (p1_sq − ΔCS/R²), where ΔCS = gram + quad
	# splits the Cauchy–Schwarz remainder into moderate-sized pieces.
	gram = e11 * e00 - e01^2
	v = a * Δ0 - b * kdir
	quad = minkowski_dot(v, v)
	D = 4 / R_sq * (p1_sq - (gram + quad) / R_sq)

	(!(D > 0) || iszero(A)) && return _empty_interval(A)

	sD = √(D)
	s1 = (-B - sD) / (2 * A)
	s2 = (-B + sD) / (2 * A)
	return min(s1, s2) .. max(s1, s2)
end

@inline function z_interval(g::Geometries.Ball{Geometries.StationaryAtOrigin}, ray::Ray)
	r0 = @swiz ray.x0.xyz
	n̂  = direction3(ray)
	b  = dot(n̂, r0)
	c  = dot(r0, r0) - g.size^2
	D  = b^2 - c
	!(D > 0) && return _empty_interval(D)
	sD = √D
	return (-b - sD) .. (-b + sD)
end

@inline function natural_coords(g::Geometries.Ball{Geometries.StationaryAtOrigin}, x4)
	x, y, z = x4.x, x4.y, x4.z
	r = sqrt(x^2 + y^2 + z^2)
	θ = atan(sqrt(x^2 + y^2), z)
	return (; r, θ)
end

z_interval(g::Geometries.Ellipsoid{<:Geometries.InertialWorldline}, ray::Ray) =
	_ellipsoid_worldtube_interval(g.center.u, g.center.x0, g.sizes, ray)

@inline is_inside(g::Geometries.Ellipsoid{<:Geometries.InertialWorldline}, x4) =
	sum(abs2, _rest_offset(g.center.u, g.center.x0, x4) ./ g.sizes) ≤ 1

"""
Cylindrical coordinates of `x4` about the unit `axis` through the origin: axial `z`,
the lab-frame component `r_perp` perpendicular to the axis, and its length `ρ`.
"""
@inline _cylindrical_coords(axis::SVector{3}, x4) = let r = @swiz x4.xyz
	z = dot(axis, r)
	r_perp = r - z * axis
	(; z, r_perp, ρ = norm(r_perp))
end

"""Envelope radius at axial distance z: R(z) = z · tan φj"""
@inline _envelope_radius(g::Geometries.Conical, z) = z * tan(g.φj)
@inline _envelope_exponent(::Geometries.Conical) = 1

"""
    natural_coords(g::Conical, x4) -> NamedTuple

Returns `(z, ρ, η)` where:
- `z`: axial coordinate (distance along axis)
- `ρ`: cylindrical radius (perpendicular distance from axis)
- `η`: normalized radial coordinate `η = ρ / (z * tan(φj))`
"""
@inline function natural_coords(g::Geometries.Conical, x4)
	(; z, ρ) = _cylindrical_coords(geometry_axis(g), x4)
	η = ρ / _envelope_radius(g, z)
	return (; z, ρ, η)
end

"""
    natural_coords(g::Conical, x4, ::Val{:z}) -> Number

Returns just the axial coordinate `z` (optimized version).
"""
@inline natural_coords(g::Geometries.Conical, x4, ::Val{:z}) =
	dot(geometry_axis(g), @swiz x4.xyz)

"""
    is_inside(g::Conical, x4) -> Bool

Test if position is inside the conical volume.
"""
@inline function is_inside(g::Geometries.Conical, x4)
	(; z, ρ) = _cylindrical_coords(geometry_axis(g), x4)
	return (z ∈ g.z) && ρ ≤ _envelope_radius(g, z)
end

"""
    z_interval(g::Conical, ray) -> Interval

Compute ray-cone intersection interval in the ray parameter `s`.

The ray is parameterized as `r(s) = r0 + s·n̂` where `n̂ = direction3(ray)`.
Returns the interval of `s` values for which the ray is inside the truncated cone.
"""
function z_interval(g::Geometries.Conical, ray::Ray)
	@boundscheck @assert isempty(g.z) || 0 ≤ leftendpoint(g.z)
	FT = eltype(ray.x0) |> float
	isempty(g.z) && return _empty_interval(FT)
	r0 = @swiz ray.x0.xyz
	n̂ = direction3(ray)
	axis = geometry_axis(g)
	a_n = dot(axis, n̂)    # projection of ray direction onto cone axis
	α0 = dot(axis, r0)
	# length unit of the cone intersection below: the anchor's distance from the apex (ℓ¹; 1 if 0)
	L = let l = sum(abs, r0)
		iszero(l) ? oneunit(l) : l
	end
	inv_L = inv(L)

	# 1) Restrict to truncation interval in along-axis coordinate: axis⋅r(s) ∈ g.z.
	#    axis⋅r(s) = α0 + a_n·s, so s = (z_boundary - α0) / a_n.
	ss_trunc = if iszero(a_n)
		(α0 ∈ g.z) ? FT(-Inf) .. FT(Inf) : _empty_interval(FT)
	else
		zmin, zmax = endpoints(g.z)
		s1 = (zmin - α0) / a_n
		s2 = (zmax - α0) / a_n
		(min(s1, s2) .. max(s1, s2))
	end

	isempty(ss_trunc) && return ss_trunc

	# 2) Intersect with the infinite cone |r⊥|² ≤ tan²φj·(axis⋅r)², r⊥ ⟂ axis, along r = L·(r̂_c + τ·n̂), s = L·τ − r0⋅n̂
	#    from the ray's closest point to the apex L·r̂_c:
	#   A·τ² + 2b·τ + C ≥ 0,  A = tan²φj·a_n² − |m|²,  b = tan²φj·ĉ·a_n − p⋅m,  C = tan²φj·ĉ² − |p|²,
	#   b² − A·C = tan²φj·|a_n·p − ĉ·m|² − |p × m|²,  ĉ = axis⋅r̂_c, p = r̂_c − ĉ·axis, m = n̂ − a_n·axis.
	# In units of L and with r⊥ apart: no products of two lengths (Float32 overflow), no cancellation at narrow φj.
	T2 = tan(g.φj)^2
	t0 = dot(r0, n̂)
	r_c = r0 - t0 * n̂
	r̂_c = r_c * inv_L
	ĉ = (α0 - t0 * a_n) * inv_L
	p = r̂_c - ĉ * axis
	m = n̂ - a_n * axis
	A = T2 * a_n^2 - dot(m, m)
	b = T2 * ĉ * a_n - dot(p, m)
	C = T2 * ĉ^2 - dot(p, p)
	D = T2 * sum(abs2, a_n * p - ĉ * m) - sum(abs2, cross(p, m))
	s_at(τ) = L * τ - t0

	s_cone = if iszero(A)
		# Linear case: 2b·τ + C ≥ 0.
		if iszero(b)
			(C >= 0) ? FT(-Inf) .. FT(Inf) : _empty_interval(FT)
		elseif b > 0
			s_at(-C / (2 * b)) .. FT(Inf)
		else
			FT(-Inf) .. s_at(-C / (2 * b))
		end
	elseif D < 0
		# No real roots: sign is constant (A and C have same sign when D<0).
		(C >= 0) ? FT(-Inf) .. FT(Inf) : _empty_interval(FT)
	else
		# roots q/A and C/q, without cancellation; q = 0 only for the double root τ = 0
		sD = √D
		q = -(b + (b ≥ 0 ? sD : -sD))
		slo, shi = minmax(s_at(q / A), s_at(iszero(q) ? zero(q) : C / q))
		# A > 0: outside the roots, one piece in each nappe; g.z ≥ 0 keeps the one the ray enters along a_n
		A < 0 ? slo .. shi : a_n > 0 ? shi .. FT(Inf) : FT(-Inf) .. slo
	end

	return ss_trunc ∩ s_cone
end


# ============================================================================
# Cylindrical geometry methods
# ============================================================================

@inline function natural_coords(g::Geometries.Cylindrical, x4)
	(; z, ρ) = _cylindrical_coords(geometry_axis(g), x4)
	η = ρ / g.radius
	return (; z, ρ, η)
end

@inline natural_coords(g::Geometries.Cylindrical, x4, ::Val{:z}) =
	dot(geometry_axis(g), @swiz x4.xyz)

@inline function is_inside(g::Geometries.Cylindrical, x4)
	(; z, ρ) = _cylindrical_coords(geometry_axis(g), x4)
	return (z ∈ g.z) && ρ ≤ g.radius
end

"""
    z_interval(g::Cylindrical, ray) -> Interval

Compute ray-cylinder intersection interval in the ray parameter `s`.

The ray is parameterized as `r(s) = r0 + s·n̂`.
Returns the interval of `s` values for which the ray is inside the truncated cylinder.
"""
function z_interval(g::Geometries.Cylindrical, ray::Ray)
	@boundscheck @assert leftendpoint(g.z) ≤ rightendpoint(g.z)
	r0 = @swiz ray.x0.xyz
	n̂ = direction3(ray)
	axis = geometry_axis(g)
	a_n = dot(axis, n̂)

	FT = eltype(ray.x0) |> float

	# 1) Axial truncation: axis⋅r(s) ∈ g.z
	α0 = dot(axis, r0)
	ss_trunc = if iszero(a_n)
		(α0 ∈ g.z) ? FT(-Inf) .. FT(Inf) : _empty_interval(FT)
	else
		zmin, zmax = endpoints(g.z)
		s1 = (zmin - α0) / a_n
		s2 = (zmax - α0) / a_n
		(min(s1, s2) .. max(s1, s2))
	end

	isempty(ss_trunc) && return ss_trunc

	# 2) Cylinder: |r_perp(s)|² ≤ R²
	#    r_perp(s) = r0_perp + s·n̂_perp  (strip axial component)
	r0_perp = r0 - α0 * axis
	n̂_perp = n̂ - a_n * axis
	A = dot(n̂_perp, n̂_perp)
	B = 2 * dot(r0_perp, n̂_perp)
	C = dot(r0_perp, r0_perp) - g.radius^2

	ss_cyl = if iszero(A)
		# Ray parallel to axis: either always inside or always outside
		(C ≤ 0) ? FT(-Inf) .. FT(Inf) : _empty_interval(FT)
	else
		D = B^2 - 4 * A * C
		if !(D > 0)
			_empty_interval(FT)
		else
			sD = √(D)
			s1 = (-B - sD) / (2 * A)
			s2 = (-B + sD) / (2 * A)
			min(s1, s2) .. max(s1, s2)
		end
	end

	return ss_trunc ∩ ss_cyl
end

# ============================================================================
# Parabolic geometry methods
# ============================================================================

"""Envelope radius at axial distance z: R(z) = R_ref · (z / z_ref)^a"""
@inline _envelope_radius(g::Geometries.Parabolic, z) = g.R_ref * (z / g.z_ref)^g.a

"""Exponent `a` of the envelope radius `R ∝ z^a`."""
@inline _envelope_exponent(g::Geometries.Parabolic) = _value(g.a)

@inline function natural_coords(g::Geometries.Parabolic, x4)
	(; z, ρ) = _cylindrical_coords(geometry_axis(g), x4)
	R_at_z = _envelope_radius(g, z)
	η = ρ / R_at_z
	return (; z, ρ, η)
end

@inline natural_coords(g::Geometries.Parabolic, x4, ::Val{:z}) =
	dot(geometry_axis(g), @swiz x4.xyz)

@inline function is_inside(g::Geometries.Parabolic, x4)
	(; z, ρ) = _cylindrical_coords(geometry_axis(g), x4)
	return (z ∈ g.z) && ρ ≤ _envelope_radius(g, z)
end

"""
    z_interval(g::Parabolic, ray) -> Interval

Ray–envelope intersection in the ray parameter `s`. Inside ⇔ h(s) = (ρ/R_ref)^(1/a) − z/z_ref ≤ 0 within the
truncation; h is convex along a straight ray for 0 < a ≤ 1, so the intersection is one interval and its ends are
found by Newton steps from outside (`_convex_boundary`). A ray perpendicular to the axis is a chord of a circle.
"""
function z_interval(g::Geometries.Parabolic, ray::Ray)
	@boundscheck @assert isempty(g.z) || 0 ≤ leftendpoint(g.z)
	FT = eltype(ray.x0) |> float
	isempty(g.z) && return _empty_interval(FT)
	r0 = @swiz ray.x0.xyz
	n̂ = direction3(ray)
	axis = geometry_axis(g)

	# along the ray: z(s) = α0 + a_n·s, ρ²(s) = ρc² + n⊥²·(s − s_c)²;
	# radii in units of R_ref (ρ̂ = ρ / R_ref): squares of lengths overflow Float32 at pc in cm
	a_n = dot(axis, n̂)
	α0 = dot(axis, r0)
	n⊥ = n̂ - a_n * axis
	n⊥_sq = dot(n⊥, n⊥)
	r0⊥ = r0 - α0 * axis
	s_c = iszero(n⊥_sq) ? zero(FT) : -dot(r0⊥, n⊥) / n⊥_sq
	inv_R_ref = inv(g.R_ref)
	ρ̂c_sq = sum(abs2, (r0⊥ + s_c * n⊥) * inv_R_ref)
	chord(R̂) = ρ̂c_sq ≤ R̂^2 ? (w = g.R_ref * √((R̂^2 - ρ̂c_sq) / n⊥_sq); (s_c - w) .. (s_c + w)) : _empty_interval(FT)

	iszero(a_n) && return α0 ∈ g.z ? chord(_envelope_radius(g, α0) * inv_R_ref) : _empty_interval(FT)

	# bracket: truncation ∩ cylinder ρ ≤ R(z_max)
	s1, s2 = (endpoints(g.z) .- α0) ./ a_n
	ss_trunc = min(s1, s2) .. max(s1, s2)
	R̂_max = _envelope_radius(g, maximum(g.z)) * inv_R_ref
	bracket = iszero(n⊥_sq) ? (ρ̂c_sq ≤ R̂_max^2 ? ss_trunc : _empty_interval(FT)) : ss_trunc ∩ chord(R̂_max)
	isempty(bracket) && return _empty_interval(FT)
	s_lo, s_hi = endpoints(bracket)

	# (h, dh/ds); z ≥ 0 on the bracket, clamped against rounding so that h > 0 implies ρ > 0
	p = inv(g.a)
	inv_z_ref = inv(g.z_ref)
	@inline _h(s) = begin
		Δ̂ = (s - s_c) * inv_R_ref
		ρ̂_sq = ρ̂c_sq + n⊥_sq * Δ̂^2
		P = ρ̂_sq^_half(p)
		(P - max(α0 + a_n * s, zero(α0)) * inv_z_ref, _value(p) * P * n⊥_sq * Δ̂ * inv_R_ref / ρ̂_sq - a_n * inv_z_ref)
	end

	(; s, hit) = _convex_boundary(_h, s_lo, s_hi)
	hit || return _empty_interval(FT)
	return s .. _convex_boundary(_h, s_hi, s).s
end

"""
    _convex_boundary(h, s0, s1) -> (; s, hit)

First boundary of {h ≤ 0} from `s0` towards `s1`, for convex `h` (`h(s)` returns `(h, dh/ds)`): `s0` if inside,
else Newton steps, which stay outside and approach it monotonically. `hit = false`: no inside point up to `s1`.
Converges linearly at multiple roots (tangent rays, the apex); the step cap ends those.
"""
@inline function _convex_boundary(h, s0, s1)
	fwd = s1 > s0
	s = s0
	for _ in 1:100
		hs, dhs = h(s)
		hs ≤ 0 && return (; s, hit=true)
		(fwd ? dhs ≥ 0 : dhs ≤ 0) && return (; s, hit=false)   # moving away from the inside
		s_new = s - hs / dhs
		(fwd ? s_new > s1 : s_new < s1) && return (; s=s1, hit=first(h(s1)) ≤ 0)
		s_new == s && return (; s, hit=true)
		s = s_new
	end
	return (; s, hit=true)
end

"""
Conservative bisection: ~16 iterations, returns the boundary on the "inside" side
so the interval is slightly larger than the true intersection.
"""
@inline function _bisect_conservative(f, a, b)
	fa_pos = f(a) > 0
	for _ in 1:16
		m = (a + b) / 2
		if (f(m) > 0) == fa_pos
			a = m
		else
			b = m
		end
	end
	# Return the side that's on the outside (f > 0) for a conservative (wider) interval
	return fa_pos ? a : b
end

# ============================================================================
# Coordinate transformation helpers
# ============================================================================

"""
    rotate_lab_to_local(geom, r::SVector{3}) -> SVector{3}

Convert a lab-frame spatial vector `r` (position or direction) to the geometry's local frame.
"""
@inline rotate_lab_to_local(geom::Geometries.AbstractGeometry, r::SVector{3}) = rotation_local_to_lab(geom)' * r

"""
    rotate_local_to_lab(geom, r_local::SVector{3}) -> SVector{3}

Convert a local-frame spatial vector (position or direction) to lab coordinates.
"""
@inline rotate_local_to_lab(geom::Geometries.AbstractGeometry, r_local::SVector{3}) = rotation_local_to_lab(geom) * r_local

"""
	ray_in_local_coords(ray, geom; s_range) -> StructArray{SVector{3}}

Compute the two endpoints of a ray segment in the geometry's local coordinate frame.

# Arguments
- `ray`: a `Ray`.
- `geom`: geometry (or `EmissionRegion`) whose local frame is used.
- `s_range`: `Interval` of the ray parameter `s` (distance along the ray direction).

# Returns
A 2-element `StructArray` of `SVector{3}`: the local-frame positions at the two `s_range` endpoints.
The local z-axis is aligned with `geometry_axis(geom)`.
"""
function ray_in_local_coords(ray::Ray, geom; s_range)
	n̂ = direction3(ray)
	r0 = @swiz ray.x0.xyz
	map(endpoints(s_range)) do s
		r_lab = r0 + s * n̂
		rotate_lab_to_local(geom, r_lab)
	end |> collect |> StructArray
end

"""
	ray_in_lab_coords(ray::Ray; s_range) -> StructArray{SVector{3}}

Compute the two endpoints of a ray segment in lab coordinates.
"""
function ray_in_lab_coords(ray::Ray; s_range)
	n̂ = direction3(ray)
	r0 = @swiz ray.x0.xyz
	map(endpoints(s_range)) do s
		r0 + s * n̂
	end |> collect |> StructArray
end

"""
	camera_fov_in_local_coords(cam, geom; v=0, s_range) -> StructArray{SVector{3}}

Compute the four corners of the camera's field-of-view rectangle in the geometry's local frame.

The rectangle is the cross-section of the camera ray bundle at a fixed camera coordinate `v`,
swept over the full `u`-range of `cam.xys` and the full `s_range` depth.

# Arguments
- `cam`: a `CameraOrtho`.
- `geom`: geometry (or `EmissionRegion`) whose local frame is used.
- `v`: fixed camera coordinate along the image `e2` axis (default `0`).
- `s_range`: `Interval` of the camera depth coordinate `s` (along `photon_direction(cam)`).

# Returns
A 4-element `StructArray` of `SVector{3}`: the local-frame positions of the four corners,
ordered `(umin,s1), (umax,s1), (umax,s2), (umin,s2)`.
"""
@unstable function camera_fov_in_local_coords(cam, geom; v=0, s_range)
	umin, umax = extrema(uv -> uv[1], cam.xys)
	s1, s2 = endpoints(s_range)

	corners_lab = map([(umin, s1), (umax, s1), (umax, s2), (umin, s2)]) do (u, s)
		cam.origin + cam.rotation_local_to_lab * SVector(u, v, s)
	end |> StructArray

	map(corners_lab) do r_lab
		rotate_lab_to_local(geom, r_lab)
	end
end


# ============================================================================
# PowerLawDisk geometry methods
# ============================================================================

"""Half-thickness at radius r: h(r) = h_ref · (r / r_ref)^a"""
@inline _disk_half_thickness(g::Geometries.PowerLawDisk, r) = g.h_ref * (r / g.r_ref)^g.a

@inline function is_inside(g::Geometries.PowerLawDisk, x4)
	r_xyz = @swiz x4.xyz
	r = norm(r_xyz)
	z = r_xyz[3]  # disk spin axis is always +z
	return (r ∈ g.r_range) && abs(z) ≤ _disk_half_thickness(g, r)
end

@unstable prepare_own_fields(g::Geometries.PowerLawDisk) = @modify(FixedExponent, g.a)
@unstable to_code_units_own_fields(g::Geometries.PowerLawDisk) = modify(x -> _u_to_code(x, UCTX.L0), g, @o _.r_range _.h_ref _.r_ref)

@inline is_inside(gu::Geometries.GeometryUnion, x4) = _any(@inline(g -> is_inside(g, x4)), gu.geometries)
@inline is_time_independent(gu::Geometries.GeometryUnion) = unrolled_all(is_time_independent, gu.geometries)

Base.union(g1::Geometries.AbstractGeometry, g2::Geometries.AbstractGeometry, gs::Geometries.AbstractGeometry...) = Geometries.GeometryUnion(g1, g2, gs...)

@inline four_velocity(::Geometries.PowerLawDisk, x4) = FourVelocity(one(eltype(x4)), zero(@swiz x4.xyz))

function z_interval(g::Geometries.PowerLawDisk, ray::Ray)
	r0 = @swiz ray.x0.xyz
	n̂ = direction3(ray)
	z0 = r0[3]       # disk spin axis is +z
	nz = n̂[3]

	FT = eltype(ray.x0) |> float

	r_min, r_max = endpoints(g.r_range)

	# ── Step A: Conservative bracket from spherical shell ∩ z-slab ──

	# Outer sphere: ||r0 + s·n̂||² ≤ r_max²
	d0 = dot(r0, n̂)
	r0_sq = dot(r0, r0)
	D_out = d0^2 - r0_sq + r_max^2
	D_out < 0 && return _empty_interval(FT)
	sD_out = √D_out
	ss_sphere = (-d0 - sD_out) .. (-d0 + sD_out)

	# Z-slab: |z0 + nz·s| ≤ h_max
	h_max = max(_disk_half_thickness(g, r_min), _disk_half_thickness(g, r_max))
	bracket = if !iszero(nz)
		s1 = (-h_max - z0) / nz
		s2 = (h_max - z0) / nz
		ss_sphere ∩ (min(s1, s2) .. max(s1, s2))
	elseif abs(z0) > h_max
		return _empty_interval(FT)
	else
		ss_sphere  # ray parallel to the midplane, within the slab: no z restriction
	end
	isempty(bracket) && return _empty_interval(FT)
	s_lo, s_hi = endpoints(bracket)

	# ── Step B: Boundary function f(s) = z² - h(r)² ──
	# f < 0 inside the disk (and r ∈ r_range); f > 0 outside

	h_ref_sq = g.h_ref^2
	r_ref = g.r_ref
	two_a = g.a * StaticNum{2}()

	@inline _f(s) = begin
		z_s = z0 + nz * s
		r_sq = max(r0_sq + 2 * d0 * s + s^2, zero(r0_sq))
		r_s = √r_sq
		# Outside radial range → positive (outside)
		(r_s < r_min || r_s > r_max) && return oneunit(z_s^2)
		h_sq = h_ref_sq * (r_s / r_ref)^two_a
		z_s^2 - h_sq
	end

	# ── Step C: Splitting point (closest to equatorial plane z=0) ──
	s_star = if iszero(nz)
		(s_lo + s_hi) / 2
	else
		clamp(-z0 / nz, s_lo, s_hi)
	end

	# ── Step D: Evaluate f at 3 points, classify sign pattern ──
	f_lo = _f(s_lo)
	f_star = _f(s_star)
	f_hi = _f(s_hi)

	left_sign_change  = (f_lo > 0) != (f_star > 0)
	right_sign_change = (f_star > 0) != (f_hi > 0)
	left_is_entry  = left_sign_change && f_lo > 0
	left_is_exit   = left_sign_change && !(f_lo > 0)
	right_is_entry = right_sign_change && f_star > 0
	right_is_exit  = right_sign_change && !(f_star > 0)

	s_entry = if left_is_entry
		_bisect_conservative(_f, s_lo, s_star)
	elseif !(f_lo > 0)
		s_lo
	elseif right_is_entry
		_bisect_conservative(_f, s_star, s_hi)
	else
		return _empty_interval(FT)
	end

	s_exit = if right_is_exit
		_bisect_conservative(_f, s_star, s_hi)
	elseif !(f_hi > 0)
		s_hi
	elseif left_is_exit
		_bisect_conservative(_f, s_lo, s_star)
	else
		return _empty_interval(FT)
	end

	return s_entry .. s_exit
end
