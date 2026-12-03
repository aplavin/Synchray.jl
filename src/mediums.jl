abstract type AbstractMedium end

# Medium API: a simple medium defines `four_velocity(obj, x4)` and `coefficients(K, obj, x4, k′)`.
# A medium whose velocity and coefficients share local work overrides `medium_at` instead.


# ── Transfer coefficients ────────────────────────────────────────────────────────────────────────
# Comoving coefficients, each times the comoving frequency ν′ = frequency(k′): ν′·j_ν′ and ν′·α_ν′.
# These products stay within Float32 range in cgs units where j_ν′ itself does not (faint extended sources).
# Populations add and coefficients scale by a number: that is all the algebra they support.

"""
	UnpolarizedCoefficients(j, α)

Stokes-I transfer coefficients times the comoving frequency ν′: `j = ν′·j_ν′`, `α = ν′·α_ν′`.
Requested by [`Unpolarized`](@ref).
"""
struct UnpolarizedCoefficients{T}
	j::T
	α::T
end
UnpolarizedCoefficients(j, α) = UnpolarizedCoefficients(promote(j, α)...)

"""
	LinearCoefficients(jI, jQ, αI, αQ)

Linearly polarized transfer coefficients times the comoving frequency ν′, in the field-aligned basis: +Q is the
electric vector perpendicular to the projected comoving field, and the U terms are zero.
Normal modes: `j⊥,∥ = (jI ± jQ)/2`, `α⊥,∥ = αI ± αQ`. Requested by [`LinearlyPolarized`](@ref).
"""
struct LinearCoefficients{T}
	jI::T
	jQ::T
	αI::T
	αQ::T
end
LinearCoefficients(jI, jQ, αI, αQ) = LinearCoefficients(promote(jI, jQ, αI, αQ)...)
LinearCoefficients(c::UnpolarizedCoefficients) = LinearCoefficients(c.j, zero(c.j), c.α, zero(c.α))

"""
	PolarizedCoefficients(jI, jQ, jV, αI, αQ, αV, ρQ, ρV)

Full-Stokes transfer coefficients times the comoving frequency ν′, in the field-aligned basis of
[`LinearCoefficients`](@ref): emission `jI, jQ, jV`, absorption `αI, αQ, αV`, Faraday conversion `ρQ` and Faraday
rotation `ρV`; the U terms are zero. Their signs are defined by the transfer equation in [`Stokes`](@ref). Physical
coefficients have `αI ≥ √(αQ² + αV²)`. Requested by [`Polarized`](@ref).
"""
struct PolarizedCoefficients{T}
	jI::T
	jQ::T
	jV::T
	αI::T
	αQ::T
	αV::T
	ρQ::T
	ρV::T
end
PolarizedCoefficients(jI, jQ, jV, αI, αQ, αV, ρQ, ρV) = PolarizedCoefficients(promote(jI, jQ, jV, αI, αQ, αV, ρQ, ρV)...)
PolarizedCoefficients(c::UnpolarizedCoefficients) = let zj = zero(c.j), zα = zero(c.α)
	PolarizedCoefficients(c.j, zj, zj, c.α, zα, zα, zα, zα)
end

Base.:+(a::UnpolarizedCoefficients, b::UnpolarizedCoefficients) = UnpolarizedCoefficients(a.j + b.j, a.α + b.α)
Base.:+(a::LinearCoefficients, b::LinearCoefficients) = LinearCoefficients(a.jI + b.jI, a.jQ + b.jQ, a.αI + b.αI, a.αQ + b.αQ)
Base.:+(a::PolarizedCoefficients, b::PolarizedCoefficients) = PolarizedCoefficients(map(+, _fields(a), _fields(b))...)
Base.:*(x::Number, c::UnpolarizedCoefficients) = UnpolarizedCoefficients(x * c.j, x * c.α)
Base.:*(x::Number, c::LinearCoefficients) = LinearCoefficients(x * c.jI, x * c.jQ, x * c.αI, x * c.αQ)
Base.:*(x::Number, c::PolarizedCoefficients) = PolarizedCoefficients(map(f -> x * f, _fields(c))...)
Base.zero(c::UnpolarizedCoefficients) = UnpolarizedCoefficients(zero(c.j), zero(c.α))
Base.zero(c::LinearCoefficients) = LinearCoefficients(zero(c.jI), zero(c.jQ), zero(c.αI), zero(c.αQ))
Base.zero(c::PolarizedCoefficients) = PolarizedCoefficients(map(zero, _fields(c))...)
Base.isapprox(a::UnpolarizedCoefficients, b::UnpolarizedCoefficients; kwargs...) =
	isapprox(SVector(a.j, a.α), SVector(b.j, b.α); kwargs...)
Base.isapprox(a::LinearCoefficients, b::LinearCoefficients; kwargs...) =
	isapprox(SVector(a.jI, a.jQ, a.αI, a.αQ), SVector(b.jI, b.jQ, b.αI, b.αQ); kwargs...)
Base.isapprox(a::PolarizedCoefficients, b::PolarizedCoefficients; kwargs...) = isapprox(SVector(_fields(a)), SVector(_fields(b)); kwargs...)

@inline _fields(c::PolarizedCoefficients) = (c.jI, c.jQ, c.jV, c.αI, c.αQ, c.αV, c.ρQ, c.ρV)

"""
	Unpolarized()

Request for [`UnpolarizedCoefficients`](@ref), by the scalar render targets (see [`coefficient_kind`](@ref)).
"""
struct Unpolarized end

"""
	LinearlyPolarized()

Request for [`LinearCoefficients`](@ref), with the field direction defining their +Q axis, by [`StokesLinear`](@ref).
"""
struct LinearlyPolarized end

"""
	Polarized()

Request for [`PolarizedCoefficients`](@ref), with the field direction defining their +Q axis, by [`Stokes`](@ref).
"""
struct Polarized end

# Coefficients of the kind requested by `K`, from unpolarized ones `c`.
@inline _lift(::Unpolarized, c::UnpolarizedCoefficients) = c
@inline _lift(::LinearlyPolarized, c::UnpolarizedCoefficients) = LinearCoefficients(c)
@inline _lift(::Polarized, c::UnpolarizedCoefficients) = PolarizedCoefficients(c)

# Emission terms times `sj`, absorption (and Faraday) terms times `sα`.
@inline _scale(c::UnpolarizedCoefficients, sj, sα) = UnpolarizedCoefficients(c.j * sj, c.α * sα)
@inline _scale(c::LinearCoefficients, sj, sα) = LinearCoefficients(c.jI * sj, c.jQ * sj, c.αI * sα, c.αQ * sα)
@inline _scale(c::PolarizedCoefficients, sj, sα) =
	PolarizedCoefficients(c.jI * sj, c.jQ * sj, c.jV * sj, c.αI * sα, c.αQ * sα, c.αV * sα, c.ρQ * sα, c.ρV * sα)


"""
	coefficients(K, p, k′)

Transfer coefficients of the medium point `p = medium_at(obj, x4)` for the comoving photon `k′`, of the kind requested by `K`:
- `K = Unpolarized()`: an `UnpolarizedCoefficients`.
- `K = LinearlyPolarized()`, `Polarized()`: `(c, b′)`, a `LinearCoefficients` or `PolarizedCoefficients` and the
  comoving field direction `b′` that defines its +Q axis. A medium with no preferred direction answers
  `(c::UnpolarizedCoefficients, nothing)`: see [`with_axis`](@ref).

A medium defines `coefficients(K, obj, x4, k′)` (called by the default point `MediumAt`), or the method on its own point type.
"""
function coefficients end

"""
	with_axis(K, c, axis)

The answer to a request of kind `K` (see [`coefficients`](@ref)): `c` itself for an unpolarized request, `(c, axis)` for
a polarized one. `axis` is the comoving field direction for polarized `c`, and `nothing` for `c::UnpolarizedCoefficients`
(no preferred direction: the transfer step attenuates every Stokes component equally).
"""
@inline with_axis(::Unpolarized, c::UnpolarizedCoefficients, axis) = c
@inline with_axis(::LinearlyPolarized, c::LinearCoefficients, axis::SVector{3}) = (c, axis)
@inline with_axis(::LinearlyPolarized, c::UnpolarizedCoefficients, ::Nothing) = (c, nothing)
@inline with_axis(::Polarized, c::PolarizedCoefficients, axis::SVector{3}) = (c, axis)
@inline with_axis(::Polarized, c::UnpolarizedCoefficients, ::Nothing) = (c, nothing)


struct MediumAt{O<:AbstractMedium, X}
	obj::O
	x4::X
end

"""
	medium_at(obj, x4)

The medium `obj` at event `x4`, queried by a transfer step via `four_velocity(p)` and `coefficients(K, p, k′)`.

Default: a lazy `(obj, x4)` pair whose queries call `four_velocity(obj, x4)` and `coefficients(K, obj, x4, k′)`.
A medium whose velocity and coefficients share expensive local work overrides `medium_at`
to return its own point type (computed once) and defines those queries on it.
Callers always go through `medium_at`.
"""
@inline medium_at(obj::AbstractMedium, x4) = MediumAt(obj, x4)
@inline four_velocity(p::MediumAt) = four_velocity(p.obj, p.x4)
@inline coefficients(K, p::MediumAt, k′) = coefficients(K, p.obj, p.x4, k′)

# The integrator works in frequency-scaled transfer quantities, normalized by a per-ray
# reference frequency ν_ref (the observer frequency) so they sit at the physical-intensity
# scale and stay within Float32 range:
#   𝓘̂ ≡ I_ν·(ν_ref/ν)³   (carried; equals physical I_ν at the observer, where ν = ν_ref)
#   𝓙̂ ≡ j_ν·ν_ref³/ν²    (emission)
#   𝓐  ≡ α_ν·ν            (absorption / optical depth; independent of ν_ref)
# along the affine parameter λ:  d𝓘̂/dλ = 𝓙̂ - 𝓐·𝓘̂.
#
# The answer of `coefficients(K, p, k′)` with each coefficient object holding (𝓙̂, 𝓐) instead of (ν′·j_ν′, ν′·α_ν′):
# 𝓙̂ = ν′j_ν′·(ν_ref/ν′)³, 𝓐 = ν′α_ν′.
@inline invariant_coefficients(K, p, k′, ν_ref) = _invariant(coefficients(K, p, k′), (ν_ref / frequency(k′))^3)
@inline _invariant(c, s) = _scale(c, s, true)
@inline _invariant((c, axis)::Tuple{Any,Any}, s) = (_invariant(c, s), axis)

# 𝓐 alone, for optical depth
@inline absorption_invariant(p, k′) = coefficients(coefficient_kind(OpticalDepth()), p, k′).α


"""
    is_time_independent(x) -> Bool

Trait: `true` if the object's `is_inside`, `four_velocity`, and `coefficients`
(or their leaf equivalents; or `medium_at` and its point's queries) do not depend on `x4.t`
(the time coordinate).
Default is `false`; a type that cannot see the time declares `true`.

GR integrators may use this to skip computing the emission-time integral `t_em`,
which removes substantial work in the inner τ-loop (saves the It / Gt / I1 / I2 chain
in `SynchrayGR`).

Composite types (`EmissionRegion`, `CombinedMedium`, `BFieldSpec`, ...) are
the AND of their components.
"""
@inline is_time_independent(::Any) = false

"""
    TimeIndependent(f)

Callable `f` declared [`is_time_independent`](@ref), e.g. a `Profiles.Raw` function that does not read `x4.t`.
"""
struct TimeIndependent{F}
	f::F
end
@inline (w::TimeIndependent)(args...) = w.f(args...)
@inline is_time_independent(::TimeIndependent) = true



abstract type AbstractMagneticField end

"""
	FullyTangled(B)

Comoving magnetic field of constant magnitude `B` with isotropically distributed directions on unresolved scales.
Its coefficients are the direction average of the ordered-field ones, hence unpolarized.
"""
struct FullyTangled{T<:Number} <: AbstractMagneticField
	strength::T
end
Base.:≈(a::FullyTangled, b::FullyTangled; kwargs...) = isapprox(a.strength, b.strength; kwargs...)
Base.:*(a::Number, b::FullyTangled) = FullyTangled(a * b.strength)
Base.:*(a::FullyTangled, b::Number) = FullyTangled(a.strength * b)
Base.zero(::FullyTangled) = FullyTangled(0)

"""
	TangledOrderedMixture(b; ordered_fraction)

Comoving magnetic field that is a two-phase mixture within each cell: a volume fraction `ordered_fraction` (f, with
0 ≤ f ≤ 1) has the ordered field `b`, the rest is isotropically tangled with the same magnitude |b|
([`FullyTangled`](@ref)), with the same electrons in both. Every coefficient is f·(ordered-field result) +
(1−f)·(tangled average).

It is not the superposition of an ordered and a random field vector used in much of the literature, and
depolarization by random Faraday rotation within a cell is not modelled.
"""
struct TangledOrderedMixture{Tb<:SVector{3},Tf<:Number} <: AbstractMagneticField
	b::Tb
	ordered_fraction::Tf
end

TangledOrderedMixture(b; ordered_fraction) = TangledOrderedMixture(b, ordered_fraction)

Base.:≈(a::TangledOrderedMixture, b::TangledOrderedMixture; kwargs...) =
	# atol/rtol (if given) are applied independently to both fields
	isapprox(a.b, b.b; kwargs...) && isapprox(a.ordered_fraction, b.ordered_fraction; kwargs...)

Base.:*(a::Number, f::TangledOrderedMixture) = TangledOrderedMixture(a * f.b, f.ordered_fraction)
Base.:*(f::TangledOrderedMixture, a::Number) = TangledOrderedMixture(f.b * a, f.ordered_fraction)


# ── Field structure ──────────────────────────────────────────────────────────────────────────────
# How a comoving field combines electron microphysics: written once for every electron model.

"""
	OrderedFieldView(b, k′)

What electron microphysics sees of an ordered comoving field `b` for the comoving photon `k′`: the frequency `ν`, the
field component `Bperp` perpendicular to the photon, its signed component `Bpar` along the photon (`|b|·cosθ`, θ the
field–photon angle), and `sin²θ = Bperp²/|b|²` (0 at zero field). Computed once per step, shared by all electron populations.
"""
struct OrderedFieldView{Tν, TBp, TBl, Ts}
	ν::Tν
	Bperp::TBp
	Bpar::TBl
	sin²θ::Ts
end

# B⊥ from |b × n̂|, accurate at small angles (|b|² − (b·n̂)² cancels there); sqrt₀: AD-safe at B⊥ = 0 (B ∥ line of sight).
# B∥ and sin²θ without |b|, whose AD derivative is not finite at zero field.
@inline OrderedFieldView(b::SVector{3}, k′::FourFrequency) = let ν = frequency(k′), n̂ = (@swiz k′.xyz) * inv(ν), Bperp² = sum(abs2, cross(b, n̂))
	OrderedFieldView(ν, sqrt₀(Bperp²), dot(b, n̂), Bperp² * pinv(dot(b, b)))
end

"""
	TangledFieldView(ν, B)

What electron microphysics sees of an isotropically tangled comoving field of strength `B`: the frequency `ν` and `B`.
"""
struct TangledFieldView{Tν, TB}
	ν::Tν
	B::TB
end

"""
	electron_coefficients(K, model, ne, field)

Coefficients of the kind requested by `K` of electrons of the model `model` (parameters plain numbers) with density
`ne`, in `field`: an `OrderedFieldView` (any kind the model supports), or a `TangledFieldView` (`K = Unpolarized()`
only: the direction average, for models that have one).
"""
function electron_coefficients end

# Electron populations at a point, a tuple of `(; ne, model)`, summed in one field view.
@inline _electron_sum(K, pops::Tuple, field) = unrolled_sum(@inline(pop -> electron_coefficients(K, pop.model, pop.ne, field)), pops)

"""
	field_coefficients(K, pops, field, k′)

Coefficients of kind `K` of the electron populations `pops` (a tuple of `(; ne, model)`) in the comoving field `field`
for the comoving photon `k′`: an ordered field vector, `FullyTangled` (unpolarized whatever `K`), or
`TangledOrderedMixture`.
"""
@inline field_coefficients(K, pops, b::SVector{3}, k′) = _electron_sum(K, pops, OrderedFieldView(b, k′))
@inline field_coefficients(K, pops, field::FullyTangled, k′) =
	_electron_sum(Unpolarized(), pops, TangledFieldView(frequency(k′), field.strength))
@inline field_coefficients(K, pops, field::TangledOrderedMixture, k′) = begin
	f = field.ordered_fraction
	@boundscheck @assert 0 ≤ f ≤ 1
	f * field_coefficients(K, pops, field.b, k′) + (1 - f) * _lift(K, field_coefficients(K, pops, FullyTangled(norm(field.b)), k′))
end

# The direction defining the +Q axis of polarized coefficients in `field`, `nothing` if none.
@inline polarization_axis(b::SVector{3}) = b
@inline polarization_axis(::FullyTangled) = nothing
@inline polarization_axis(field::TangledOrderedMixture) = field.b

"""
	synchrotron_coefficients(K, pops, field, k′)

The answer to a request of kind `K` (see [`coefficients`](@ref)) of the electron populations `pops` in the comoving
field `field`: [`field_coefficients`](@ref), with the field direction for a polarized request.
"""
@inline synchrotron_coefficients(K, pops, field, k′) = with_axis(K, field_coefficients(K, pops, field, k′), polarization_axis(field))


"""
    CombinedMedium <: AbstractMedium

Multiple non-overlapping media rendered as a single object.

Flat-space `integrate_ray` gives each intersected component `ray.nz` equal-width integration
cells, sampled at `ray.cell_offset`. Pointwise (e.g. GR geodesic stepping) it acts as the component containing
the point.

Objects must be ordered back-to-front (increasing z, i.e. from source toward observer).
This is the direction of photon propagation: the first object in the tuple is furthest
from the camera, and its light is attenuated by all subsequent objects.

Construct with positional arguments: `CombinedMedium(obj_back, obj_mid, obj_front)`,
or pass a vector: `CombinedMedium([obj_back, obj_mid, obj_front])`.
"""
struct CombinedMedium{T <: Union{Tuple,AbstractVector}} <: AbstractMedium
	objects::T
end
CombinedMedium(objs...) = CombinedMedium(objs)

@inline is_time_independent(cm::CombinedMedium) = _all(is_time_independent, cm.objects)


@inline is_inside(cm::CombinedMedium, x4) = _any(@inline(obj -> is_inside(obj, x4)), cm.objects)

# Pointwise: the first component containing x4 (one frame cannot represent overlapping components
# moving differently). Outside all: vacuum coefficients in the first component's frame.
@inline four_velocity(cm::CombinedMedium, x4) =
	_with_inside(obj -> four_velocity(medium_at(obj, x4)), cm.objects, x4, () -> four_velocity(medium_at(first(cm.objects), x4)))

@inline coefficients(K, cm::CombinedMedium, x4, k′) =
	_with_inside(obj -> coefficients(K, medium_at(obj, x4), k′), cm.objects, x4, () -> _vacuum(K, medium_at(first(cm.objects), x4), k′))

# Zero coefficients; for a polarized request, with the axis of the point `p`.
@inline _vacuum(::Unpolarized, p, k′) = UnpolarizedCoefficients(zero(frequency(k′)), zero(frequency(k′)))
@inline _vacuum(K, p, k′) = let (c, axis) = coefficients(K, p, k′)
	(zero(c), axis)
end

# f(first component containing x4), or orelse() if none. Tuple: the branch chain
# `is_inside(o₁) ? f(o₁) : is_inside(o₂) ? f(o₂) : … : orelse()`, built as nested inlined thunks.
@inline _with_inside(f, objs::Tuple, x4, orelse) =
	unrolled_reduce(@inline((rest, obj) -> @inline(() -> is_inside(obj, x4) ? f(obj) : rest())), Iterators.reverse(objs); init=orelse)()
@inline _with_inside(f, objs::AbstractVector, x4, orelse) = begin
	for obj in objs
		is_inside(obj, x4) && return f(obj)
	end
	orelse()
end
