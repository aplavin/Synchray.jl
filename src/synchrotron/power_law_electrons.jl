# ── Pitch-angle distributions ────────────────────────────────────────────────────────────────────
# The factor φ(θ_Bn) multiplying the ordered-field coefficients of power-law electrons, θ_Bn the angle between the
# comoving field and photon directions. In the ultrarelativistic beaming limit an electron pitch-angle distribution
# f(ξ) modulates the coefficients as φ(θ_Bn) ∝ f(ξ = θ_Bn), normalized to unit mean over directions: ∫₀¹ dμ φ = 1.

"""
	IsotropicPitch()

Isotropic electron momenta: φ(θ) = 1.
"""
struct IsotropicPitch end

"""
	AnisotropicPitch(η)

Gyrotropic pitch-angle anisotropy, the prescription of Tsunetoe et al. (2025) following Dexter (2016) / Melrose (1971):

	φ(θ) = [1 + (η-1) cos²θ]^{-p/2} / P(p,η),    P(p,η) = ∫₀¹ dμ [1 + (η-1) μ²]^{-p/2}.

- η = 1: isotropic
- η < 1: electrons concentrated along the field (small pitch angles)
- η > 1: electrons concentrated perpendicular to the field

`P` depends on the electron index `p`: the electron model holds it.
"""
struct AnisotropicPitch{Tη}
	η::Tη
	AnisotropicPitch(η) = (@assert η > 0; new{typeof(η)}(η))
end

"""
	SinPowerPitch(k)

`sin(ξ)^k` pitch-angle distribution (ξ the electron pitch angle), matching rimphony `PitchyPowerLawDistribution`:

	φ(θ) = sin(θ)^k / P(k),    P(k) = ∫₀¹ dμ (1-μ²)^{k/2} = √π Γ(k/2+1) / (2 Γ(k/2+3/2)).

- k = 0: isotropic
- k > 0: electrons concentrated perpendicular to the field (large pitch angles)
"""
struct SinPowerPitch{Tk}
	k::Tk
	SinPowerPitch(k) = (@assert k ≥ 0; new{typeof(k)}(k))
end

# The normalization P of φ for electron index p
_pitch_norm(::IsotropicPitch, p) = 1
_pitch_norm(pitch::AnisotropicPitch, p) = _integral(μ -> (1 + (pitch.η - 1) * μ^2)^(-p / 2), 0, 1)
_pitch_norm(pitch::SinPowerPitch, p) = _avg_sin_pow(pitch.k)

# ⟨φ sin^q θ⟩ over isotropic directions, ∫₀¹ dμ φ(μ) (1-μ²)^{q/2}, for the normalization P of φ
_avg_pitch_sin_pow(::IsotropicPitch, P, p, q) = _avg_sin_pow(q)
_avg_pitch_sin_pow(pitch::AnisotropicPitch, P, p, q) = _integral(μ -> (1 - μ^2)^(q / 2) * (1 + (pitch.η - 1) * μ^2)^(-p / 2), 0, 1) / P
_avg_pitch_sin_pow(pitch::SinPowerPitch, P, p, q) = _avg_sin_pow(pitch.k + q) / P

_integral(f, a, b) = let (val, err) = quadgk(f, a, b; rtol=1e-10)
	@assert err < 1e-5 * val
	val
end

# φ(θ) of the electron model `model` in the field view `f`
@inline _pitch_factor(::IsotropicPitch, model, f) = 1
# 1 + (η-1)cos²θ = η + (1-η)sin²θ
@inline _pitch_factor(pitch::AnisotropicPitch, model, f) = (pitch.η + (1 - pitch.η) * clamp(f.sin²θ, 0, 1))^(-_half(model.p)) / model.pitch_norm
@inline _pitch_factor(pitch::SinPowerPitch, model, f) = clamp(f.sin²θ, 0, 1)^_half(pitch.k) / model.pitch_norm


# ── Power-law electrons ──────────────────────────────────────────────────────────────────────────

"""
Power-law synchrotron electrons, N(γ) ∝ γ^{-p}: [`PowerLawElectrons`](@ref) (cgs) and [`ScalingLawElectrons`](@ref)
(unitless). Both hold `p`, the coefficients `Cj`, `Ca`, the direction averages
`sinavg_j = ⟨φ(θ) sin^((p+1)/2) θ⟩`, `sinavg_a = ⟨φ(θ) sin^((p+2)/2) θ⟩`, the `pitch` distribution and its
normalization `pitch_norm` (`P` of the pitch docstrings, for this `p`):

	j_ν = Cj·n_e·B⊥^((p+1)/2)·ν^(-(p-1)/2)·φ(θ),   α_ν = Ca·n_e·B⊥^((p+2)/2)·ν^(-(p+4)/2)·φ(θ)

in an ordered field, with linear polarization fractions Π_j = (p+1)/(p+7/3), Π_α = (p+2)/(p+10/3) (φ cancels in
them). In a tangled field of strength B, the direction average: the same with B⊥ → B and φ(θ) → `sinavg_j`, `sinavg_a`.

Valid for ultrarelativistic electrons radiating inside the power law: γmin²ν_B ≪ ν ≪ γmax²ν_B, ν_B = eB/(2πmₑc).
"""
abstract type AbstractPowerLawElectrons end

"""
	PowerLawElectrons(; p, γmin, γmax=Inf, pitch=IsotropicPitch())

Power-law electrons N(γ) = K γ^{-p} on [γmin, γmax], normalized to the density `n_e`, with standard cgs synchrotron
coefficients (Rybicki–Lightman-style `c₅(p)`, `c₆(p)`): `n_e` in cm⁻³, `|B′|` in Gauss, `ν` in Hz, typically via the
Unitful boundary helpers (`withunits`). `pitch`: [`IsotropicPitch`](@ref), [`AnisotropicPitch`](@ref) or [`SinPowerPitch`](@ref).
See [`AbstractPowerLawElectrons`](@ref).

With isotropic pitch, also the full coefficients of [`Stokes`](@ref) (a [`Polarized`](@ref) request), with θ the
field–photon angle and x = ν/(γmin²ν_B sinθ):
- j_V, α_V: Dexter (2016, MNRAS 462, 115) eqs. A24, A44 with the cutoff-free integrals A36, A50 (Legg & Westfold 1968),
  ∝ cotθ: j_V = 2e²K·ν_p·cotθ/(3√3c)·(ν/ν_p)^(-p/2)·G_V(0), α_V = e²K(p+2)·cotθ/(3√3mₑcν_p)·(ν/ν_p)^(-(p+5)/2)·Ga_V(0),
  ν_p = (3/2)ν_B sinθ, K = n_e·(p-1)/(γmin^(1-p) - γmax^(1-p)).
- ρ_V: the cold-plasma rotation of [`ColdElectrons`](@ref) times ∫ N(γ)/n_e·acosh γ/(γ√(γ²-1)) dγ, the high-frequency
  kernel of Heyvaerts et al. (2013, MNRAS 432, 3184) eq. 38 with the edge at γmin (→ the cold value for γ → 1).
- ρ_Q: Jones & O'Dell (1977, ApJ 214, 522) App. C as in Dexter (2016) eq. B1,
  ρ_Q = e²K/(mₑc)·ν_B⊥²/ν³·γmin^(2-p)·[1 - (γmin²ν_B⊥/ν)^(p/2-1)]/(p/2-1), ν_B⊥ = ν_B sinθ.
Signs: j_V, α_V and ρ_V have the sign of the field component toward the observer; ρ_Q > 0 (for x > 1), as for cold electrons.

Accuracy against exact integration (rimphony; p = 2–3.5, γmin = 1–100, 0.5 ≤ θ ≤ 1.4 rad or its supplement):
- j_V, α_V: within 3% for x ≥ 10 and γmin ≥ 10, 5% for x ≥ 30 and γmin ≥ 2, 8% for x ≥ 100, 2% for x ≥ 10³. Larger at
  small θ (at θ = 0.1, within 1.3% for x ≥ 100, 10³, 10⁴ at γmin ≥ 10, 2–3, 1) and near θ = π/2, where they vanish
  (12–22% at θ = π/2 - 0.02 for any x).
- ρ_V: within 3% for x ≥ 10 and γmin ≥ 10, 5% for x ≥ 10, 1.6% for x ≥ 30 (also at θ = 0.1, there from x = 10³ at γmin = 1).
- ρ_Q: an overestimate, for γmin ≥ 2 by up to 50% at x ≥ 30, 35% at x ≥ 100, 20% at x ≥ 10³, 15% at x ≥ 10⁴, most for
  p = 2 (for p = 3.5: 10%, 7%, 6% at x ≥ 100, 10³, 10⁴); for γmin = 1 by 30% even at x ≥ 10³. It changes sign at x = 1,
  the exact ρ_Q at a few.
"""
struct PowerLawElectrons{Tp, Tγ, TC, Tavg, Tpitch, TP, Tpol} <: AbstractPowerLawElectrons
	p::Tp
	γmin::Tγ
	γmax::Tγ
	Cj::TC
	Ca::TC
	sinavg_j::Tavg
	sinavg_a::Tavg
	pitch::Tpitch
	pitch_norm::TP
	polarized::Tpol
end

PowerLawElectrons(; p, γmin, γmax=Inf, pitch=IsotropicPitch()) = let K_per_ne = _K_per_ne(p, γmin, γmax), (c5, c6) = _synchrotron_c5_c6_ordered(p), P = _pitch_norm(pitch, p)
	PowerLawElectrons(p, promote(γmin, γmax)..., promote(c5 * K_per_ne, c6 * K_per_ne)..., _sinavgs(pitch, P, p)..., pitch, P,
		_polarized_constants(pitch, p, γmin, γmax, K_per_ne))
end

# Physical power law with isotropic pitch: the one electron model with circular and Faraday terms
const IsotropicPowerLawElectrons = PowerLawElectrons{<:Any, <:Any, <:Any, <:Any, IsotropicPitch}

"""
	ScalingLawElectrons(; p, Cj, Ca, pitch=IsotropicPitch())

Unitless power-law scaling law, with `Cj`, `Ca` the coefficients of B⊥ in [`AbstractPowerLawElectrons`](@ref): in a
field perpendicular to the line of sight with isotropic pitch, j_ν = Cj·n_e·B^((p+1)/2)·ν^(-(p-1)/2) and
α_ν = Ca·n_e·B^((p+2)/2)·ν^(-(p+4)/2). Unpolarized and linearly polarized coefficients.
"""
struct ScalingLawElectrons{Tp, TC, Tavg, Tpitch, TP} <: AbstractPowerLawElectrons
	p::Tp
	Cj::TC
	Ca::TC
	sinavg_j::Tavg
	sinavg_a::Tavg
	pitch::Tpitch
	pitch_norm::TP
end

ScalingLawElectrons(; p, Cj, Ca, pitch=IsotropicPitch()) = let P = _pitch_norm(pitch, p)
	ScalingLawElectrons(p, promote(Cj, Ca)..., _sinavgs(pitch, P, p)..., pitch, P)
end

@unstable prepare_own_fields(model::AbstractPowerLawElectrons) = @modify(FixedExponent, model.p)
@inline is_time_independent(::AbstractPowerLawElectrons) = true

# (sinavg_j, sinavg_a) for the pitch distribution `pitch` with normalization P
_sinavgs(pitch, P, p) = promote(_avg_pitch_sin_pow(pitch, P, p, _half(p + 1)), _avg_pitch_sin_pow(pitch, P, p, _half(p + 2)))

# Average of sin^q θ for isotropically distributed directions.
#
# θ is the *viewing angle* θ_{Bn} between the magnetic-field direction and the (comoving) photon propagation
# direction, so B_perp = |B'| sinθ_{Bn}.
#
# If directions are isotropic on the sphere, the relative-angle PDF is p(θ) = (1/2)sinθ on [0, π].
#   ⟨sin^q θ⟩ = (1/2)∫₀^π sin^{q+1}θ dθ
#            = √π · Γ((q+2)/2) / (2 · Γ((q+3)/2)).
@inline _avg_sin_pow(q) = √pi * SpecialFunctions.gamma((q + 2) / 2) / (2 * SpecialFunctions.gamma((q + 3) / 2))

# Normalization for a power-law electron distribution N(γ) = K γ^{-p} on [γmin, γmax].
# The number density is
#   n_e = ∫ N(γ) dγ = K/(p-1) · (γmin^(1-p) - γmax^(1-p))  (for p>1).
# Therefore K/n_e = (p-1)/(γmin^(1-p) - γmax^(1-p)); for γmax=Inf, the γmax term → 0.
@inline _K_per_ne(p, γmin, γmax) = begin
	@assert p > 1 && γmin > 0 && γmax > γmin
	invnorm = isfinite(γmax) ? (γmin^(1 - p) - γmax^(1 - p)) : γmin^(1 - p)
	return (p - 1) / invnorm
end

# Analytic coefficient helpers (CGS).
# Returns the pair (c5(p), c6(p)) used for power-law synchrotron emissivity/absorption.
#
# Emissivity:   j_ν = c5 · K · B_perp^{(p+1)/2} · ν^{-(p-1)/2}
# Absorptivity: α_ν = c6 · K · B_perp^{(p+2)/2} · ν^{-(p+4)/2}
#
# where K = n_e·K_per_ne is the power-law normalization constant [N(γ) = K γ^{-p}].
#
# Derivation: Rybicki & Lightman (1979) eqs. 6.36 and 6.52 for a power-law electron
# distribution N(γ) = K γ^{-p}, using the Bessel integral identity
#   ∫₀^∞ t^s K_ν(t) dt = 2^{s-1} Γ((s+1+ν)/2) Γ((s+1-ν)/2).
# Validated against Symphony (Pandya+ 2016) numerical integration.

# Ordered-field coefficients (no viewing-angle average).
@inline _synchrotron_c5_c6_ordered(p) = begin
	(; e, me, c) = _CGS

	A = (2 * pi * me * c) / (3 * e)
	pref0 = √3 * e^3 / (4 * pi * me * c^2)

	c5 = pref0 / (p + 1) *
	     A^(-(p - 1) / 2) *
	     SpecialFunctions.gamma((3p - 1) / 12) * SpecialFunctions.gamma((3p + 19) / 12)
	c6 = pref0 / (2 * me) *
	     A^(-p / 2) *
	     SpecialFunctions.gamma((3p + 2) / 12) * SpecialFunctions.gamma((3p + 22) / 12)
	return c5, c6
end

# Fractional linear polarization for power-law electrons, for emissivity and absorption:
# Π_j(p) ≡ j_Q / j_I,  Π_α(p) ≡ α_Q / α_I.
@inline _Pi_j(p::T) where {T} = (p + 1) / (p + T( 7 / 3))
@inline _Pi_a(p::T) where {T} = (p + 2) / (p + T(10 / 3))

@inline electron_coefficients(::Unpolarized, model::AbstractPowerLawElectrons, n_e, f::OrderedFieldView) = let φ = _pitch_factor(model.pitch, model, f)
	_power_law(model, n_e, f.Bperp, f.ν, φ, φ)
end

@inline electron_coefficients(::LinearlyPolarized, model::AbstractPowerLawElectrons, n_e, f::OrderedFieldView) = begin
	(; j, α) = electron_coefficients(Unpolarized(), model, n_e, f)
	p = _value(model.p)
	LinearCoefficients(j, _Pi_j(p) * j, α, _Pi_a(p) * α)
end

@inline electron_coefficients(::Unpolarized, model::AbstractPowerLawElectrons, n_e, f::TangledFieldView) =
	_power_law(model, n_e, f.B, f.ν, model.sinavg_j, model.sinavg_a)

# Power-law (ν·j_ν, ν·α_ν) from the comoving frequency ν, the field strength `B` (B⊥ for an ordered field) and the
# angular factors `Aj`, `Aa`:
#   j_ν = Cj·n_e·B^((p+1)/2)·ν^(-(p-1)/2)·Aj,   α_ν = Ca·n_e·B^((p+2)/2)·ν^(-(p+4)/2)·Aa
@inline function _power_law(model, n_e, B, ν, Aj, Aa)
	(;p, Cj, Ca) = model
	x = B / ν
	c = _power_law_factor(p, x)
	# factors ordered large to small (x ≪ 1 in cgs), for the Float32 range
	UnpolarizedCoefficients(Cj * ν * n_e * B * Aj * c, Ca * n_e * Aa * c * sqrt₀(x) * x)
end

# x^((p-1)/2); zero branch: finite AD derivative at x = 0 when the exponent is < 1
@inline _power_law_factor(p, x) = iszero(x) ? zero(x) : x^_half(p + StaticNum{-1}())


# ── Circular and Faraday terms: isotropic physical power law ─────────────────────────────────────
# The formulas of the `PowerLawElectrons` docstring, as constants of the model. ρ_V, ρ_Q are the cold-plasma coefficients
# (`ColdElectrons`) times per-electron weights averaged over N(γ)/n_e: the high-frequency kernels of Heyvaerts et al. (2013)
# eqs. 38, 39, integrated by parts with the edge at γmin, give acosh γ/(γ√(γ²-1)) for ρ_V and (2γ²-1)/γ for ρ_Q (both → 1
# for γ → 1; thermal averages K₀/K₂ and K₁/K₂ + 6Θ, Shcherbakov 2008). Jones & O'Dell's ρ_Q is the latter as 2γ, cut off
# where ν = γ²ν_B⊥.
_polarized_constants(pitch, p, γmin, γmax, K_per_ne) = nothing
_polarized_constants(::IsotropicPitch, p, γmin, γmax, K_per_ne) = let (; e, me, c) = _CGS, νB_per_B = e / (2π * me * c), νp_per_B = 3νB_per_B / 2,
		Γ = SpecialFunctions.gamma
	G_V0 = 2^(p/2 - 1) * (p + 2) / p * Γ(p/4 + 1/3) * Γ(p/4 + 2/3)
	Ga_V0 = (p + 3) / (p + 1) * 2^((p - 1)/2) * Γ(p/4 + 7/12) * Γ(p/4 + 11/12)
	# ∫ γ^(-p) acosh γ/(γ√(γ²-1)) dγ over [γmin, γmax], with γ = cosh t
	rotation_weight = _integral(t -> t * cosh(t)^(-p - 1), acosh(γmin), acosh(γmax))
	(;
		# ν·j_V = CjV·ν·n_e·B∥·x^(p/2), ν·α_V = CaV·n_e·(B∥/ν)·x^((p+1)/2), x = B⊥/ν
		CjV = 2e^2 * νp_per_B^(1 + p/2) * G_V0 / (3√3 * c) * K_per_ne,
		CaV = e^2 * (p + 2) * νp_per_B^((p + 3)/2) * Ga_V0 / (3√3 * me * c) * K_per_ne,
		# ν·ρ_V = CρV·n_e·B∥/ν; ν·ρ_Q = CρQ·n_e·x²·[1 - y^(p/2-1)]/(p/2-1), y = yQ_per_x·x = γmin²ν_B⊥/ν
		CρV = _COLD_FARADAY.CρV * K_per_ne * rotation_weight,
		CρQ = _COLD_FARADAY.CρQ * K_per_ne * γmin^(2 - p),
		yQ_per_x = γmin^2 * νB_per_B,
	)
end

@inline function electron_coefficients(::Polarized, model::IsotropicPowerLawElectrons, n_e, f::OrderedFieldView)
	(; p, Cj, Ca) = model
	(; CjV, CaV, CρV, CρQ, yQ_per_x) = model.polarized
	(; ν, Bperp, Bpar) = f
	x = Bperp / ν
	c = _power_law_factor(p, x)
	rx = sqrt₀(x)
	(jI, αI) = (Cj * ν * n_e * Bperp * c, Ca * n_e * c * rx * x)
	# [1 - y^a]/a, a = p/2 - 1 (-ln y at p = 2); zero branch at x = 0, where it is not finite for p ≤ 2
	pv = _value(p)
	a = pv / 2 - 1
	ln_y = log(yQ_per_x * x)
	g = iszero(x) ? zero(x) : iszero(a) ? -ln_y : -expm1(a * ln_y) / a
	# factors ordered large to small, as in `_power_law`
	PolarizedCoefficients(
		jI, _Pi_j(pv) * jI, CjV * ν * n_e * Bpar * c * rx,
		αI, _Pi_a(pv) * αI, CaV * n_e * c * x * (Bpar / ν),
		CρQ * n_e * x * x * g, CρV * n_e * (Bpar / ν))
end
