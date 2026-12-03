"""
		ThermalElectrons(Θe)

Thermal (Maxwell–Jüttner) synchrotron electrons. `Θe = k·Te/(mₑc²)` is the dimensionless electron temperature: a
profile `(geom, x4) -> Θe` in a medium (e.g. `Profiles.Constant(1.0)`), a number for coefficients at a point.
Coefficients in an ordered comoving field (`SVector{3}`), of every request kind; cgs inputs, as for the power-law models.

With ν_B = eB/(2πmₑc), θ the field–photon angle, x = ν/ν_c and ν_c = (3/2)ν_B·sinθ·Θe²:
- Emission: Dexter (2016, MNRAS 462, 115) App. A fits I_I, I_Q, I_V of the ultrarelativistic thermal integrals, with
  the exact Maxwell–Jüttner normalization: j_I = n_e·e²ν/(√3c·K₂(1/Θe))·I_I(x), j_Q the same with I_Q,
  j_V = j_I·(4cotθ/(3Θe))·I_V/I_I.
- Absorption: Kirchhoff's law, `α_S = j_S / B_ν(Te)` for every Stokes component (exact for thermal electrons).
- Faraday rotation and conversion: the [`ColdElectrons`](@ref) coefficients times K₀/K₂ (ρ_V) and K₁/K₂ + 6Θe (ρ_Q),
  their high-frequency thermal values (Shcherbakov 2008, ApJ 688, 695), times Shcherbakov's corrections g(X) (ρ_V) and
  f(X) with Dexter's (2016, App. B) low-frequency term (ρ_Q), X = Θe·(√2·10³·ν_B·sinθ/ν)^{1/2}. Θe → 0 gives `ColdElectrons`.
Signs as for [`PowerLawElectrons`](@ref): +Q is E ⊥ the projected field, j_V, α_V and ρ_V have the sign of the field
component toward the observer.

The fits are expansions in 1/γ and cotθ/γ, γ ≈ 1.89·Θe·x^{1/3} the Lorentz factor of the emitting electrons. Where
cotθ/γ ≳ 0.2 (small field–photon angles, low Θe), they exceed 100% polarization while the exact emission is 85–99.6%
polarized: there j_Q and j_V are scaled down together to 100% for full coefficients (`Polarized`). The linear
coefficients (`LinearlyPolarized`, j_Q < j_I always) are not scaled, so in those directions `StokesLinear` has more
linear polarization than `Stokes`.

Zero emission where the emitting electrons have γ ≤ 1 + hν/(mₑc²), i.e. kinetic energy below the photon energy. This
happens only at ν ≲ 0.2·sinθ/Θe·ν_B, outside the fits' validity, and keeps them finite there. Other codes instead
handle low Θe separately, e.g. ebhlight zeroes emission below Θe = 0.3.

Accuracy against exact integration (rimphony; symphony agrees with it on j, α within 0.4%, on ρ within 8% at
ν ≥ 30ν_B), θ = 10°–85°; α has the same relative error as j:
- j_I, j_Q, j_V: for Θe ≥ 3, within 2% at ν ≥ 300ν_B and θ ≥ 30° (5% at smaller θ), 5% at ν ≥ 30ν_B (15%), 10% at
  ν ≥ 10ν_B (15%), 18% at ν = 3–10ν_B (44%); for Θe = 1, within 6% at ν ≥ 300ν_B and θ ≥ 30°, 15% at ν ≥ 30ν_B (31%),
  29% at ν ≥ 10ν_B (31%), 44% at ν = 3–10ν_B (65%). Θe ≤ 0.3: off by up to 70% at ν = 30–300ν_B, by factors up to 19
  below; not valid.
- ρ_V, at ν ≥ 30ν_B: within 2% at x ≥ 10, 11% at x ≥ 1, 30% down to x = 2·10⁻³.
- ρ_Q, at ν ≥ 30ν_B: within 11% at x ≥ 10; up to 50% at x = 1–10, where it changes sign; 30% down to x = 2·10⁻³.
Shcherbakov fitted f and g up to X ≈ 200 (x ≈ 0.02); g changes sign at X ≈ 2.5·10⁵ (x ≈ 10⁻⁸), far outside validity.
"""
struct ThermalElectrons{T}
	Θe::T
end

@unstable to_code_units_own_fields(model::ThermalElectrons) = @modify(Θe -> _profile_to_code_units(Θe; valu=1), model.Θe)
@inline is_time_independent(model::ThermalElectrons) = is_time_independent(model.Θe)

@inline model_at(model::ThermalElectrons, geom, x4) = ThermalElectrons(model.Θe(geom, x4))

const _THERMAL_CONSTS = let (; e, me, c, h) = _CGS
	(;
		νc_per_G = 3e / (4π * me * c),            # ν_c/(B⊥·Θe²)
		X²_per_G = √2 * 1e3 * e / (2π * me * c),  # X²/(Θe²·B⊥/ν), X the parameter of the Faraday fits
		Cj = e^2 / (√3 * c),
		h_over_mec² = h / (me * c^2),
		c, two_h = 2h,
	)
end

# K₀, K₁, K₂ at 1/Θe, each times e^{1/Θe}; K₂ = K₀ + 2Θe·K₁, as Bessels.besselkx(2, ⋅) does not compile for Metal
@inline _besselk012x(Θe) = let invΘ = inv(Θe), K₀x = Bessels.besselk0x(invΘ), K₁x = Bessels.besselk1x(invΘ)
	(K₀x, K₁x, K₀x + 2Θe * K₁x)
end

# Dexter (2016) I_I, I_Q, I_V as polynomials in u = x^{-1/3} = (ν_c/ν)^{1/3}, without their common factor exp(−1.8899/u);
# fit constants in the precision of u, here and below
@inline _shape_I(u) = oftype(u, 2.5651) * evalpoly(u, oftype.(u, (1, 1.92, 0.9977)))
@inline _shape_Q(u) = oftype(u, 2.5651) * evalpoly(u, oftype.(u, (1, 0.932, 0.4998)))
@inline _shape_V(u) = u * (oftype(u, 2.0377) + oftype(u, 0.02955) * sqrt(u) + u * (oftype(u, 3.423) + oftype(u, 1.8138) * u))

# Stokes I: j_ν = n_e·e²ν/(√3c·K₂(1/Θe))·I_I, with u; `emits` false below the emission bound (see the docstring)
@inline function _thermal_emission(model::ThermalElectrons, n_e, f::OrderedFieldView, K₂x)
	(; ν, Bperp) = f
	(; Θe) = model
	(; νc_per_G, Cj, h_over_mec², c, two_h) = _THERMAL_CONSTS
	u = cbrt(oftype(ν, νc_per_G) * Bperp * Θe^2 / ν)
	invΘ = inv(Θe)
	hν_mc² = oftype(ν, h_over_mec²) * ν
	νj₀ = oftype(ν, Cj) * ν * ν * n_e * _shape_I(u) / K₂x   # Cj·ν² first: Cj·n_e can underflow Float32
	# one exponent for e^{1/Θe} (from 1/K₂) and e^{−1.8899/u}: ε = −(γ_emit − 1)/Θe, γ_emit = 1.8899Θe/u
	ε = invΘ - oftype(u, 1.8899) / u
	νj = νj₀ * exp(ε)
	# Kirchhoff: α = j/B_ν, B_ν = (2hν³/c²)/expm1(hν/kTe)
	να = _mul_expm1_exp(νj₀ * (oftype(ν, c) / ν)^2 / (oftype(ν, two_h) * ν), hν_mc² * invΘ, ε)
	# γ_emit > 1 + hν/mₑc² ⇔ ε < −hν/kTe: no exponential exceeds 1. B⊥ = 0: exact zeros, also under AD.
	(; u, emits = isnan(u) | (0 < u < oftype(u, 1.8899) * Θe / (1 + hν_mc²)), coeffs = UnpolarizedCoefficients(νj, να))
end

@inline electron_coefficients(::Unpolarized, model::ThermalElectrons{<:Real}, n_e, f::OrderedFieldView) =
	let (; emits, coeffs) = _thermal_emission(model, n_e, f, last(_besselk012x(model.Θe)))
		emits ? coeffs : zero(coeffs)
	end

# j_Q/j_I < 1 at every frequency: no bound needed
@inline electron_coefficients(::LinearlyPolarized, model::ThermalElectrons{<:Real}, n_e, f::OrderedFieldView) =
	let (; u, emits, coeffs) = _thermal_emission(model, n_e, f, last(_besselk012x(model.Θe))), pQ = _shape_Q(u) / _shape_I(u)
		(; j, α) = coeffs
		emits ? LinearCoefficients(j, pQ * j, α, pQ * α) : LinearCoefficients(zero(coeffs))
	end

@inline function electron_coefficients(::Polarized, model::ThermalElectrons{<:Real}, n_e, f::OrderedFieldView)
	(; ν, Bperp, Bpar) = f
	(; Θe) = model
	(K₀x, K₁x, K₂x) = _besselk012x(Θe)
	(; u, emits, coeffs) = _thermal_emission(model, n_e, f, K₂x)
	(; j, α) = coeffs
	# Dexter's j_V: the j_I prefactor times 4cotθ/(3Θe), cotθ = B∥/B⊥
	(pQ, pV) = (_shape_Q(u), 4Bpar / (3Θe * Bperp) * _shape_V(u)) ./ _shape_I(u)
	# the fits exceed 100% polarization at small field–photon angles, where the exact emission is nearly fully polarized
	P = hypot(pQ, pV)
	(pQ, pV) = P > 1 ? (pQ, pV) ./ P : (pQ, pV)
	cold = electron_coefficients(Polarized(), ColdElectrons(), n_e, f)
	X = Θe * sqrt₀(oftype(ν, _THERMAL_CONSTS.X²_per_G) * Bperp / ν)
	ρQ = cold.ρQ * (K₁x / K₂x + 6Θe) * _faraday_conversion_factor(X)
	ρV = cold.ρV * K₀x / K₂x * _faraday_rotation_factor(X)
	z = zero(j)
	emits ? PolarizedCoefficients(j, pQ * j, pV * j, α, pQ * α, pV * α, ρQ, ρV) : PolarizedCoefficients(z, z, z, z, z, z, ρQ, ρV)
end

# Shcherbakov (2008) f(X), its exponent 1.2 (Dexter 2016 prints 1/2), with Dexter's low-frequency term f_m(X)
@inline function _faraday_conversion_factor(X)
	tail = oftype(X, 0.011) * exp(-X / oftype(X, 47.2))
	f = oftype(X, 2.011) * exp(-X^(207//200) / oftype(X, 4.7)) - cos(X / 2) * exp(-X^(6//5) / oftype(X, 2.73)) - tail
	# Dexter's switch (1 + tanh(10 ln(X/120)))/2 (he prints lowercase x) = 1/(1 + (120/X)^20), below 1e-20 for X < 12
	X < 12 ? f : f + (tail - oftype(X, 2^(-1/3) / 3^(23/6) * 1e4π) * X^(-8//3)) / (1 + (120 / X)^20)
end

# Shcherbakov (2008) g(X)
@inline _faraday_rotation_factor(X) = 1 - oftype(X, 0.11) * log1p(oftype(X, 0.035) * X)

# a·expm1(x)·exp(ε) for ε < −x, without overflow of expm1 at large x
@inline _mul_expm1_exp(a, x, ε) = x < 1 ? a * expm1(x) * exp(ε) : a * exp(ε + x + log1p(-exp(-x)))


"""
	ColdElectrons()

Non-relativistic (cold, kTₑ ≪ mₑc²) electrons: Faraday rotation and conversion only, no emission or absorption. Their
coefficients in the transfer equation of [`Stokes`](@ref), from the magnetoionic modes for ν ≫ ν_B, ν_p (the Θₑ → 0 limit
of Shcherbakov 2008 eqs. 25, 26, as in Huang & Shcherbakov 2011, MNRAS 416, 2574, eq. 47 and Dexter 2016 eqs. B4, B5):

	ρ_V = e³·n_e·B·cosθ/(π·mₑ²·c²·ν²),   ρ_Q = e⁴·n_e·B⊥²/(4π²·mₑ³·c³·ν³)

θ the angle between the comoving field and photon directions. ρ_V > 0 for a field component toward the observer: the
polarization angle grows by χ = RM·λ², RM = e³/(2πmₑ²c⁴)·∫ n_e·B∥ dl. ρ_Q > 0: the mode with E ⊥ B is the faster one.
Unpolarized and linearly polarized requests get zeros, as does the tangled-field average. cgs inputs, as for the
power-law models.
"""
struct ColdElectrons end

@inline is_time_independent(::ColdElectrons) = true

# ν·ρ_V = CρV·n_e·B∥/ν, ν·ρ_Q = CρQ·n_e·(B⊥/ν)²
const _COLD_FARADAY = let (; e, me, c) = _CGS
	(; CρV = e^3 / (π * me^2 * c^2), CρQ = e^4 / (4π^2 * me^3 * c^3))
end

@inline electron_coefficients(::Unpolarized, ::ColdElectrons, n_e, f::Union{OrderedFieldView, TangledFieldView}) = let z = zero(n_e * f.ν)
	UnpolarizedCoefficients(z, z)
end
@inline electron_coefficients(::LinearlyPolarized, model::ColdElectrons, n_e, f::OrderedFieldView) =
	LinearCoefficients(electron_coefficients(Unpolarized(), model, n_e, f))
@inline electron_coefficients(::Polarized, ::ColdElectrons, n_e, f::OrderedFieldView) = let x = f.Bperp / f.ν, (; CρV, CρQ) = _COLD_FARADAY, z = zero(n_e * x)
	PolarizedCoefficients(z, z, z, z, z, z, oftype(f.ν, CρQ) * n_e * x * x, oftype(f.ν, CρV) * n_e * (f.Bpar / f.ν))
end
