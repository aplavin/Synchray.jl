"""Compute ray-slab intersection: slab defined by lab-z ∈ `zint`, ray parameterized by `s`."""
_slab_z_interval(zint, ray::Ray) = begin
	n̂ = direction3(ray)
	nz = n̂[3]
	s1 = (leftendpoint(zint) - ray.x0.z) / nz
	s2 = (rightendpoint(zint) - ray.x0.z) / nz
	min(s1, s2) .. max(s1, s2)
end

@kwdef struct UniformSlab{TZ,TU,TJ,TA} <: AbstractMedium
	z::TZ
	u0::TU
	j0::TJ
	a0::TA
end

is_time_independent(::UniformSlab) = true
z_interval(obj::UniformSlab, ray::Ray) = _slab_z_interval(obj.z, ray)
four_velocity(obj::UniformSlab, x4) = obj.u0
coefficients(K, obj::UniformSlab, x4, k′) = with_axis(K, UnpolarizedCoefficients(frequency(k′) * obj.j0, frequency(k′) * obj.a0), nothing)


"""
	UniformPolarizedSlab(; z, u0, b, coeffs)

Slab `z` moving with `u0`, with frequency-independent comoving coefficients `coeffs`, a `PolarizedCoefficients` of
(j_ν′, α_ν′, ρ_ν′), in the field-aligned basis of the comoving field direction `b`. A linear or unpolarized request
gets their linear or Stokes-I terms.
"""
@kwdef struct UniformPolarizedSlab{TZ,TU,TB,TC} <: AbstractMedium
	z::TZ
	u0::TU
	b::TB
	coeffs::TC
end

is_time_independent(::UniformPolarizedSlab) = true
z_interval(obj::UniformPolarizedSlab, ray::Ray) = _slab_z_interval(obj.z, ray)
four_velocity(obj::UniformPolarizedSlab, x4) = obj.u0
coefficients(K, obj::UniformPolarizedSlab, x4, k′) = with_axis(K, _terms(K, frequency(k′) * obj.coeffs), obj.b)

_terms(::Polarized, c::PolarizedCoefficients) = c
_terms(::LinearlyPolarized, c::PolarizedCoefficients) = LinearCoefficients(c.jI, c.jQ, c.αI, c.αQ)
_terms(::Unpolarized, c::PolarizedCoefficients) = UnpolarizedCoefficients(c.jI, c.αI)


# `electrons`: populations as in `SynchrotronEmission`, `ne => model`, their profiles evaluated with `geom = nothing`
struct UniformSynchrotronSlab{TZ,TU,TB,Te} <: AbstractMedium
	z::TZ
	u0::TU
	B0::TB
	electrons::Te
	UniformSynchrotronSlab(z, u0, B0, electrons) = let pops = _populations(electrons)
		new{typeof(z), typeof(u0), typeof(B0), typeof(pops)}(z, u0, B0, pops)
	end
end
UniformSynchrotronSlab(; z, u0, B0, electrons) = UniformSynchrotronSlab(z, u0, B0, electrons)

is_time_independent(obj::UniformSynchrotronSlab) = unrolled_all(is_time_independent, _as_tuple(obj.electrons))
z_interval(obj::UniformSynchrotronSlab, ray::Ray) = _slab_z_interval(obj.z, ray)
four_velocity(obj::UniformSynchrotronSlab, x4) = obj.u0

electron_density(obj::UniformSynchrotronSlab, x4) = _total_density(obj.electrons, nothing, x4)
magnetic_field(obj::UniformSynchrotronSlab, x4) = obj.B0
coefficients(K, obj::UniformSynchrotronSlab, x4, k′) = synchrotron_coefficients(K, _populations_at(obj.electrons, nothing, x4), obj.B0, k′)
