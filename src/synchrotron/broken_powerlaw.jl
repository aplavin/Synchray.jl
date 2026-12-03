"""
    BrokenPowerLaw(inner_type; p_low, p_high, γ_break, γmin, γmax=Inf, pitch=IsotropicPitch(), kwargs...)

Electrons with a broken power-law distribution, continuous at γ_b:

    N(γ) = K (γ/γ_b)^(-p_low)     γmin ≤ γ < γ_b
         = K (γ/γ_b)^(-p_high)    γ_b ≤ γ ≤ γmax

with K set by the density n_e of its population in `SynchrotronEmission`. `inner_type` (`PowerLawElectrons` or
`ScalingLawElectrons`, with its `kwargs`) gives the power-law coefficients.
`pitch`: [`IsotropicPitch`](@ref) or [`SinPowerPitch`](@ref), whose φ(θ) is independent of p, so one on both sides of the break.

The spectrum is two power-law spectra joined continuously at the break frequency ν_break = (3e/4πmₑc)·B⊥·γ_b², B⊥ the
field component perpendicular to the photon: below it the p_low spectrum, above it the p_high power law in B⊥ and ν
whose constant makes the two meet at ν_break; both with the pitch-angle factor φ(θ). Far above the break,
the constant differs from the exact synchrotron coefficient for p_high by a factor of order one; the true spectrum is
smooth across the break. Ordered fields and unpolarized coefficients only. `γ_break` is a profile `(geom, x4) -> γ_b`
in a medium, a number at a point.

# Usage
```julia
BrokenPowerLaw(PowerLawElectrons; γmin=1, p_low=2.0, p_high=3.0,
    γ_break=Profiles.Transverse(η -> 1e3 + 9e3*η))

# electrons concentrated perpendicular to the field, constant break
BrokenPowerLaw(PowerLawElectrons; γmin=1, p_low=2.0, p_high=3.0, pitch=SinPowerPitch(2.0),
    γ_break=Profiles.Constant(1e4))
```
"""
struct BrokenPowerLaw{Tinner, Tp, Tγb, Tγ}
	inner::Tinner
	p_high::Tp
	γ_break::Tγb
	γmin::Tγ
	γmax::Tγ
end

function BrokenPowerLaw(inner_type; p_low, p_high, γ_break, γmin, γmax=Inf, pitch::Union{IsotropicPitch, SinPowerPitch}=IsotropicPitch(), kwargs...)
	@assert p_low > 1 && p_high > 1
	BrokenPowerLaw(_broken_inner(inner_type, p_low; pitch, kwargs...), p_high, γ_break, promote(γmin, γmax)...)
end

# The low segment: the inner model normalized on [1, ∞), K_per_ne = p-1, rescaled in `electron_coefficients`.
_broken_inner(::Type{PowerLawElectrons}, p; kwargs...) = PowerLawElectrons(; p, γmin=1, γmax=Inf, kwargs...)
_broken_inner(::Type{ScalingLawElectrons}, p; kwargs...) = ScalingLawElectrons(; p, kwargs...)

@unstable prepare_own_fields(model::BrokenPowerLaw) = @modify(FixedExponent, model.p_high)
@inline is_time_independent(model::BrokenPowerLaw) = is_time_independent(model.inner) && is_time_independent(model.γ_break)
@inline model_at(model::BrokenPowerLaw, geom, x4) = @set model.γ_break = model.γ_break(geom, x4)

# K_per_ne for broken power law: n_e = K × (I₁ + I₂), returns 1/(I₁+I₂)
@inline function _K_per_ne_broken(γ_b, γmin, γmax, p_low_raw, p_high_raw)
	p1 = _value(p_low_raw)
	p2 = _value(p_high_raw)
	I1 = γ_b / (p1 - 1) * ((γmin / γ_b)^(1 - p1) - 1)
	I2 = isfinite(γmax) ?
		γ_b / (p2 - 1) * (1 - (γmax / γ_b)^(1 - p2)) :
		γ_b / (p2 - 1)
	return inv(I1 + I2)
end

# Synchrotron break frequency: ν_break = prefactor × B⊥ × γ_b²
const _NU_BREAK_PREFACTOR = let (; e, me, c) = _CGS
	3e / (4π * me * c)
end

# ν_break = νb_per_Bperp·B⊥. Above it: the p_high power law with the inner constants times νb_per_Bperp^((p_high - p_low)/2),
# equal to the p_low one at ν_break.
@inline function electron_coefficients(::Unpolarized, model::BrokenPowerLaw{<:Any, <:Any, <:Real}, n_e, f::OrderedFieldView)
	(; inner, p_high, γ_break) = model
	K_broken = _K_per_ne_broken(γ_break, model.γmin, model.γmax, inner.p, p_high)
	# Inner model was constructed with γmin=1, γmax=∞ → its K_per_ne = p-1, baked into Cj, Ca.
	# Adjust n_e so that inner's (j,α) = c5(p)*(p-1)*n_e_adj*... gives the correct c5(p)*K_eff*n_e*...
	n_e_adj = n_e * K_broken * γ_break^inner.p / (_value(inner.p) - 1)
	νb_per_Bperp = oftype(f.ν, _NU_BREAK_PREFACTOR) * γ_break^2
	φ = _pitch_factor(inner.pitch, inner, f)
	if f.ν < νb_per_Bperp * f.Bperp
		_power_law(inner, n_e_adj, f.Bperp, f.ν, φ, φ)
	else
		c = νb_per_Bperp^_half(p_high - inner.p)
		_power_law((; p = p_high, Cj = inner.Cj * c, Ca = inner.Ca * c), n_e_adj, f.Bperp, f.ν, φ, φ)
	end
end
