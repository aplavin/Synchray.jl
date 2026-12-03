"""
	StokesIQU(I, Q, U)

Linearly polarized Stokes vector in a screen basis: no circular polarization.
Changing the basis rotates `(Q, U)` by 2χ; `I` is invariant.

Supports the PolarizedTypes.jl API with `V = 0`: `StokesParams(s)`, `CoherencyMatrix(s, basis...)`,
`evpa`, `linearpol`, `mpol`, `polarization`, `fracpolarization`, `polellipse`.
"""
struct StokesIQU{T} <: FieldVector{3,T}
	I::T
	Q::T
	U::T
end

StaticArrays.similar_type(::Type{<:StokesIQU}, ::Type{T}, s::Size{(3,)}) where {T} = StokesIQU{T}

PolarizedTypes.StokesParams(s::StokesIQU) = StokesParams(s.I, s.Q, s.U, zero(s.I))
PolarizedTypes.CoherencyMatrix(s::StokesIQU, bases...) = CoherencyMatrix(StokesParams(s), bases...)
PolarizedTypes.CoherencyMatrix{B1,B2}(s::StokesIQU) where {B1,B2} = CoherencyMatrix{B1,B2}(StokesParams(s))

PolarizedTypes.evpa(s::StokesIQU) = evpa(StokesParams(s))
PolarizedTypes.linearpol(s::StokesIQU) = linearpol(StokesParams(s))
PolarizedTypes.mpol(s::StokesIQU) = mpol(StokesParams(s))
PolarizedTypes.polarization(s::StokesIQU) = polarization(StokesParams(s))
PolarizedTypes.fracpolarization(s::StokesIQU) = fracpolarization(StokesParams(s))
PolarizedTypes.polellipse(s::StokesIQU) = polellipse(StokesParams(s))


# Project v into the plane orthogonal to n (i.e. remove the component along n).
@inline _project_to_plane(v::SVector{3}, n::SVector{3}) = v - dot(v, n) * n

@inline _arbitrary_screen_basis(n::SVector{3,T}) where {T} = begin
	# Pick a reference axis not too parallel to n and build a right-handed basis.
	FT = float(T)
	ref = abs(n.x) < FT(0.9) ? SVector(1, 0, 0) : SVector(0, 1, 0)
	e1 = normalize(cross(n, ref))
	e2 = cross(n, e1)
	return (e1, e2)
end

"""
	comoving_screen_basis(u, k, e1_cam, e2_cam)

Build an orthonormal spatial basis `(e1′, e2′)` spanning the plane orthogonal to the
comoving photon direction `n′`, derived from the camera's polarization frame vectors.

Algorithm:

- Unboost the camera basis vectors with `lorentz_unboost(u, ⋅)`.
- Project them into the plane orthogonal to the comoving ray direction.
- Orthonormalize and enforce right-handedness with `e2′ = n′ × e1′`.

Returns `(n′, e1′, e2′)` where all are unit 3-vectors in the comoving frame.
"""
@inline comoving_screen_basis(u::FourVelocity, k::FourFrequency, e1_cam::SVector{3}, e2_cam::SVector{3}) = begin
	k′ = lorentz_unboost(u, k)
	# Comoving photon direction (unit 3-vector): n′ = k′⃗ / k′ᵗ.
	n′ = direction3(k′)

	# Unboost camera basis vectors (treated as spatial four-vectors),
	# then project them into the screen plane ⟂ n′.
	e1′raw = @swiz lorentz_unboost(u, FourPosition(0, e1_cam)).xyz
	e2′raw = @swiz lorentz_unboost(u, FourPosition(0, e2_cam)).xyz

	e1′p = _project_to_plane(e1′raw, n′)
	e1′ = e1′p / norm(e1′p)
	e2′ = cross(n′, e1′)

	# Align the sign with the projected unboosted camera e2 (a 180° flip is Stokes-invariant).
	e2′p = _project_to_plane(e2′raw, n′)
	if dot(e2′, e2′p) < 0
		e1′ = -e1′
		e2′ = -e2′
	end
	@boundscheck @assert !iszero(e1′p) && !iszero(e2′p)

	return (n′, e1′, e2′)
end

@inline comoving_screen_basis(u::FourVelocity, st::RayState) =
	comoving_screen_basis(u, st.k, st.e1, st.e2)

"""
	linear_polarization_basis_from_B(n′, B′)

Construct a right-handed comoving screen basis aligned to the projected magnetic field.

Returns `(e_par, e_perp)` where:

- `e_par` is the unit vector along the projection of `B′` into the plane ⟂ `n′`.
- `e_perp = n′ × e_par`.

Convention note (used throughout the polarized transfer code):

- The *field-aligned Stokes basis* takes the +Q axis along `e_perp` (electric field
	perpendicular to the projected magnetic field).
- With this choice, the normal modes I_⊥ = (I + Q)/2 and I_∥ = (I − Q)/2 are intensities with the
	E-vector along `(e_perp, e_par)` respectively.

If `B′ ∥ n′` (vanishing projection), uses an arbitrary screen basis instead.
"""
@inline linear_polarization_basis_from_B(n′::SVector{3}, B′::SVector{3}) = begin
	# Return both screen-plane axes tied to B′: e_par ∥ proj(B′), e_perp ⟂ proj(B′).
	b̂ = iszero(B′) ? B′ : normalize(B′)
	@boundscheck @assert all(!isnan, b̂)
	bp = _project_to_plane(b̂, n′)
	if dot(bp, bp) == 0
		# in the number type of the field-aligned axes (e.g. a Dual field): one return type for both branches
		FT = float(promote_type(eltype(n′), eltype(B′)))
		return map(e -> convert(SVector{3, FT}, e), _arbitrary_screen_basis(n′))
	end
	e_par = bp / norm(bp)
	e_perp = cross(n′, e_par)
	return (e_par, e_perp)
end

"""
	stokes_QU_rotation(e1_old, e2_old, e1_new)

Rotation matrix acting on the Stokes `(Q,U)` components when changing the linear
polarization basis from `(e1_old, e2_old)` to `(e1_new, e2_new)` in the *same* screen plane.

The returned 2×2 matrix `R` satisfies:

```
[Q; U]_new = R * [Q; U]_old
```

and uses the standard 2χ law for Stokes parameters.
	
"""
@inline stokes_QU_rotation(e1_old::SVector{3}, e2_old::SVector{3}, e1_new::SVector{3}) = begin
	# Compute cosχ,sinχ via dot products (no explicit angle extraction), then apply 2χ law.
	cosχ = dot(e1_new, e1_old)
	sinχ = dot(e1_new, e2_old)
	c2 = muladd(cosχ, cosχ, -(sinχ * sinχ))
	s2 = 2 * sinχ * cosχ
	@SMatrix [c2 s2; -s2 c2]
end

# Rotate the (Q, U) of a Stokes vector; I and V are invariant under basis rotations.
@inline rotate_QU(R, s::StokesIQU) = let QU = R * SVector(s.Q, s.U)
	StokesIQU(s.I, QU...)
end
@inline rotate_QU(R, s::StokesParams) = let QU = R * SVector(s.Q, s.U)
	StokesParams(s.I, QU..., s.V)
end

# The rotation (Q, U)_field = R·(Q, U)_camera into the field-aligned basis (+Q along e_perp) of the comoving field
# direction `B′`, for the photon state `st` in a medium moving with `u`; `nothing` without a field direction.
@inline field_basis_rotation(u::FourVelocity, st::RayState, B′::SVector{3}) = let (n′, e1′, e2′) = comoving_screen_basis(u, st)
	stokes_QU_rotation(e1′, e2′, last(linear_polarization_basis_from_B(n′, B′)))
end
@inline field_basis_rotation(u, st, ::Nothing) = nothing
