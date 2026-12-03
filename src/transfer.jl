struct AccValue{WHAT, T}
	value::T
end
AccValue{WHAT}(value) where {WHAT} = AccValue{WHAT, typeof(value)}(value)

_init_acc(::Type{T}, ν0) where {T<:Tuple} = ntuple(i -> _init_acc(fieldtype(T, i), ν0), Val(fieldcount(T)))  # fieldtypes(T) does not compile on GPU
# Float (not Int) init: Int seed makes `acc` type-unstable → Metal-throwing union-split
_init_acc(::Type{Intensity}, ν0) = AccValue{Intensity}(zero(float(ν0)))
_init_acc(::Type{W}, ν0) where {W<:AbstractStokesTarget} = AccValue{W}(zero(_stokes_type(W()){typeof(float(ν0))}))
_init_acc(::Type{OpticalDepth}, ν0) = AccValue{OpticalDepth}(zero(float(ν0)))
struct AccSpectralIndex{TI, TS, DT}
	Iinv::TI
	s::TS
	DT::Type{DT}  # for type stability; this is the reason for a custom struct instead of a NamedTuple
end
_init_acc(::Type{Tuple{Intensity,SpectralIndex}}, ν0) = _init_acc(SpectralIndex, ν0)
_init_acc(::Type{SpectralIndex}, ν0) = begin
	ν0f = float(ν0)
	DT = typeof(ForwardDiff.Tag(_integrate_ray_step, typeof(ν0f)))
	# ForwardDiff trick for ∂/∂ν (then convert to ∂/∂lnν downstream):
	# represent a dimensionless scale s = 1 + ε/ν₀ so that d(ν·s)/dε|₀ = 1.
	s = ForwardDiff.Dual{DT}(one(ν0f), inv(ν0f))
	Iinv = ForwardDiff.Dual{DT}(zero(ν0f), zero(ν0f))
	AccSpectralIndex(Iinv, s, DT)
end


_postprocess_acc(acc::Tuple, ν, what::Tuple) = map((a, w) -> _postprocess_acc(a, ν, w), acc, what)
# The accumulator carries 𝓘̂ = I_ν·(ν_ref/ν)³, which equals the physical I_ν at the observer.
_postprocess_acc(Iinv::AccValue{Intensity}, ν, what::Intensity) = Iinv.value
_postprocess_acc(Iinv::AccValue{W}, ν, what::W) where {W<:AbstractStokesTarget} = Iinv.value
# Optical depth is dimensionless and (with 𝓐 ≡ α_ν·ν and τ = ∫𝓐 dλ) is already
# the quantity used in transfer; unlike intensity, it does not require a ν³ conversion.
_postprocess_acc(τ::AccValue{OpticalDepth}, ν, what::OpticalDepth) = τ.value
_postprocess_acc(acc::AccSpectralIndex, ν, what::SpectralIndex) = begin
	(;Iinv, DT) = acc
	Iinv0 = ForwardDiff.value(DT, Iinv)
	dIinv = ForwardDiff.extract_derivative(DT, Iinv)

	# Radio-convention spectral index α(ν) ≡ d ln I_ν / d ln ν = (ν/I_ν)·(dI_ν/dν).
	# I0 and dI are I_ν and dI_ν/dν up to a common constant factor, which cancels in the ratio.
	I0 = Iinv0 * ν^3
	dI = dIinv * ν^3 + Iinv0 * (3 * ν^2)
	return (ν / I0) * dI
end
_postprocess_acc(acc::AccSpectralIndex, ν, what::Tuple{Intensity,SpectralIndex}) = begin
	(;Iinv, DT) = acc
	Iinv0 = ForwardDiff.value(DT, Iinv)
	dIinv = ForwardDiff.extract_derivative(DT, Iinv)

	# Spectral index as above, plus the intensity itself: Iinv0 already equals physical I_ν.
	I0 = Iinv0 * ν^3
	dI = dIinv * ν^3 + Iinv0 * (3 * ν^2)
	return Iinv0, (ν / I0) * dI
end

# One transfer step with constant coefficients: 𝓘_out = 𝓘_in + (𝓙 − 𝓐𝓘_in)·Δλ·φ(Δτ), Δτ = 𝓐Δλ, φ(x) = (1 − e^(−x))/x.
# Thin steps take φ ≈ 1 − x/2 (relative error x²/6, no transcendental call).
const Δτ_THRESHOLD_SERIES = 0.01f0
@inline _phi_thin(Δτ) = 1 - Δτ / 2
# φ to rounding, for any sign of x: by its series near 0
@inline _phi(x) = abs(x) < 1f-3 ? 1 - x * (1 - x * (1 - x * (1 - x / 5) / 4) / 3) / 2 : -expm1(-x) / x


# One transfer step of a single medium at x4 over Δλ. `@propagate_inbounds`: a caller's `@inbounds`
# must reach the `@boundscheck`s of the steps.
Base.@propagate_inbounds _integrate_ray_step(acc, obj, x4, st::RayState, Δλ) = _integrate_ray_step_single(acc, obj, x4, st, Δλ)


# Intensity and Stokes targets: one step of the coefficients their kind requests.
Base.@propagate_inbounds _integrate_ray_step_single(acc::AccValue{W}, obj, x4, st, Δλ) where {W<:Union{Intensity, AbstractStokesTarget}} = begin
	p = medium_at(obj, x4)
	u = four_velocity(p)
	k′ = lorentz_unboost(u, st.k)
	return AccValue{W}(_transfer_step(acc.value, invariant_coefficients(coefficient_kind(W()), p, k′, st.ν_ref), u, st, Δλ))
end

# Invariant transfer: 𝓘 ≡ I_ν/ν³, 𝓙 ≡ j_ν/ν², 𝓐 ≡ α_ν·ν
# d𝓘/dλ = 𝓙 − 𝓐 𝓘, so over a step Δλ with constant coeffs:
# Δτ = 𝓐Δλ and 𝓘_out = 𝓘_in e^(−Δτ) + (𝓙/𝓐)(1−e^(−Δτ)).
@inline _transfer_step(I::Number, (; j, α)::UnpolarizedCoefficients, u, st, Δλ) = begin
	@boundscheck @assert α * Δλ ≥ 0
	_rt_step_scalar(I, j, α, Δλ)
end

@inline _transfer_step(S, (c, axis)::Tuple, u, st, Δλ) = begin
	@boundscheck @assert _absorbs(c, Δλ)
	_stokes_step(@inline((y, J, A) -> _rt_step_scalar(y, J, A, Δλ)), S, c, field_basis_rotation(u, st, axis))
end

# Non-negative absorption over Δλ of every component that the coefficients decouple
@inline _absorbs(c::UnpolarizedCoefficients, Δλ) = c.α * Δλ ≥ 0
@inline _absorbs(c::LinearCoefficients, Δλ) = ((c.αI + c.αQ) * Δλ ≥ 0) & ((c.αI - c.αQ) * Δλ ≥ 0)

# `y`, `Jinv`: one intensity and its emission, or vectors of intensities sharing the absorption `Ainv`.
@inline _rt_step_scalar(y, Jinv, Ainv, Δλ) = begin
	Δτ = Ainv * Δλ
	if Δτ < Δτ_THRESHOLD_SERIES
		return y + (Jinv - Ainv * y) * Δλ * _phi_thin(Δτ)
	end
	E = exp(-Δτ)
	return y * E + (Jinv / Ainv) * (1 - E)
end

# One constant-coefficient step of the camera-frame Stokes vector `S` with coefficients `c`, `R` the field-basis rotation:
# the components they decouple are updated by `step(y, J, A)`, from their emission `J` and absorption `A`, those
# with the same absorption together (`y`, `J` vectors).

# No preferred direction: emission in I only and equal absorption of every component commute with basis
# rotations, so no basis is needed.
@inline _stokes_step(step, S::StokesIQU, c::UnpolarizedCoefficients, ::Nothing) = let z = zero(c.j)
	step(S, StokesIQU(c.j, z, z), c.α)
end

# Field basis: the normal modes I_⊥,∥ = (I ± Q)/2 decouple, with emission (jI ± jQ)/2 and absorption αI ± αQ;
# U is absorbed with αI and not emitted.
@inline _stokes_step(step, S_cam::StokesIQU, c::LinearCoefficients, R) = begin
	S = rotate_QU(R, S_cam)
	Iperp = step((S.I + S.Q) / 2, (c.jI + c.jQ) / 2, c.αI + c.αQ)
	Ipar = step((S.I - S.Q) / 2, (c.jI - c.jQ) / 2, c.αI - c.αQ)
	U = step(S.U, zero(c.jI), c.αI)
	return rotate_QU(R', StokesIQU(Iperp + Ipar, Iperp - Ipar, U))
end

# No preferred direction, full Stokes vector: as for StokesIQU.
@inline _stokes_step(step, S::StokesParams, c::UnpolarizedCoefficients, ::Nothing) = let z = zero(c.j)
	step(S, StokesParams(c.j, z, z, z), c.α)
end

@inline _transfer_step(S::StokesParams, (c, axis)::Tuple{PolarizedCoefficients, Any}, u, st, Δλ) = begin
	@boundscheck @assert c.αI * Δλ ≥ 0
	_polarized_step(S, c, field_basis_rotation(u, st, axis), Δλ)
end

# One constant-coefficient step of the camera-frame Stokes vector `S`, in the field basis of the rotation R.
@inline _polarized_step(S, c, R, Δλ) = rotate_QU(R', _rt_step_polarized(rotate_QU(R, S), c, Δλ))


# ── Full-Stokes step ─────────────────────────────────────────────────────────────────────────────
# For coefficients constant over the step Δλ, the exact solution of dS/dλ = J − K·S (see `Stokes`) is
#   S_out = O·S + W·J,   O = e^(−KΔλ),   W = ∫₀^Δλ e^(−Kλ) dλ = Δλ·φ(KΔλ),   φ(z) = (1 − e^(−z))/z.
# In units of the step, KΔλ = A + Z: A = αI·Δλ, and Z, a Lorentz-group generator (boost (αQ, 0, αV)·Δλ, rotation
# (ρQ, 0, ρV)·Δλ), with Z⁴ = σ₁Z² + τ: its eigenvalues are ±x, ±iy, x² − y² = σ₁, x²y² = τ, and Θ = x² + y².
# A function f(A + Z) is the cubic k₀ + k₁Z + k₂Z² + k₃Z³ that matches f at the four eigenvalues, applied to a
# vector by three products with the sparse Z; f = e^(−z) gives O, f = φ gives W/Δλ.
# Branches:
# - thin, ‖KΔλ‖ below the scalar step's threshold: φ(KΔλ) ≈ 1 − KΔλ/2, as `_phi_thin` (relative error ‖KΔλ‖²/6, no
#   transcendental call);
# - Θ < 0.01, eigenvalues near zero (also a nilpotent Z ≠ 0, x = y = 0): the cubic as a power series in σ₁, τ;
# - otherwise the cubic in closed form, from f at ±x, ±iy.
# For A ≥ 1 and 2x ≤ A, φ varies on the scale A, so its closed cubic cancels when x, y ≪ A, and its Taylor
# coefficients at A (`_phi_moments`) need A < 1: there S_out = S_src + O·(S − S_src), with the source function
# S_src = K⁻¹J, instead. Physical coefficients have x ≤ A.
const Θ_THRESHOLD_SERIES = 0.01f0

# Field-basis S after one step of c over Δλ.
@inline _rt_step_polarized(S, c::PolarizedCoefficients, Δλ) = begin
	A = c.αI * Δλ
	z = (c.αQ * Δλ, c.αV * Δλ, c.ρQ * Δλ, c.ρV * Δλ)
	JΔλ = StokesParams(c.jI, c.jQ, zero(c.jI), c.jV) * Δλ
	if A + sum(abs, z) < Δτ_THRESHOLD_SERIES
		R = JΔλ - (A * S + _generator_mul(z, S))
		return S + (R - (A * R + _generator_mul(z, R)) / 2)
	end
	_rt_step_polarized_exact(S, JΔλ, A, z)
end

# Z·v for z = (αQ, αV, ρQ, ρV)·Δλ
@inline _generator_mul((zQ, zV, rQ, rV), v) =
	StokesParams(zQ * v.Q + zV * v.V, zQ * v.I + rV * v.U, rQ * v.V - rV * v.Q, zV * v.I - rQ * v.U)

# Σₘ Zᵐ·(kₘ·S + dₘ·J), by Horner's rule
@inline _generator_poly(z, k, S) = let u = k[4] * S
	u = k[3] * S + _generator_mul(z, u)
	u = k[2] * S + _generator_mul(z, u)
	k[1] * S + _generator_mul(z, u)
end
@inline _generator_poly(z, k, S, d, J) = let u = k[4] * S + d[4] * J
	u = k[3] * S + d[3] * J + _generator_mul(z, u)
	u = k[2] * S + d[2] * J + _generator_mul(z, u)
	k[1] * S + d[1] * J + _generator_mul(z, u)
end

_rt_step_polarized_exact(S, JΔλ, A, z) = begin
	(zQ, zV, rQ, rV) = z
	σ₁ = (abs2(zQ) + abs2(zV)) - (abs2(rQ) + abs2(rV))
	sτ = abs(zQ * rQ + zV * rV)  # √τ = xy
	Θ = hypot(σ₁, 2sτ)
	eA = exp(-A)
	if Θ < Θ_THRESHOLD_SERIES
		τ = abs2(sτ)
		k = _cubic_series(_exp_taylor(eA), σ₁, τ)
		A ≥ 1 && return _rt_step_formal(S, JΔλ, A, z, k, σ₁, sτ)
		return _generator_poly(z, k, S, _cubic_series(_phi_taylor(_phi_moments(A, eA)), σ₁, τ), JΔλ)
	end
	# x², y² as roots of μ² − σ₁μ − τ, without cancellation; sqrt₀: AD-safe at x = 0 or y = 0, where τ = 0 to second order
	(x², y²) = σ₁ ≥ 0 ? let x² = (σ₁ + Θ) / 2
		(x², sτ * (sτ / x²))
	end : let y² = (Θ - σ₁) / 2
		(sτ * (sτ / y²), y²)
	end
	x, y = sqrt₀(x²), sqrt₀(y²)
	(sh, ch) = sincos(y / 2)
	(siny, cosy) = (2sh * ch, 1 - 2sh^2)
	sincy = iszero(y) ? one(y) : siny / y
	# O: e^(−A)·(cosh x, sinh x / x, cos y, sin y / y). The x pair by series below 1/5: its closed form is 0/0 at x = 0, and
	# W's cancels; e^(x−A), e^(−2x) − 1 are then unused (NaN)
	small_x = x < 0.2f0
	(ex, em2x) = small_x ? (oftype(x, NaN), oftype(x, NaN)) : (exp(x - A), expm1(-2x))
	Ox = small_x ? _even_odd_series(_exp_taylor(eA), x²) : (ex * (2 + em2x) / 2, -ex * em2x / (2x))
	k = _cubic_closed((Ox..., eA * cosy, eA * sincy), x², y², Θ)
	A ≥ 1 && 2x ≤ A && return _rt_step_formal(S, JΔλ, A, z, k, σ₁, sτ)
	# W/Δλ: the same functions integrated against e^(−At) over t ∈ [0, 1]: ∫e^(−At)cos(yt) dt = Re φ(A + iy), …
	Wx, Wy = if A < 1
		q = _phi_moments(A, eA)
		Wx = small_x ? _even_odd_series(_phi_taylor(q), x²) : _phi_pair(A, x, ex, em2x)
		# Re(1 − e^(−A−iy)) = Aq₀ + 2e^(−A)sin²(y/2), and the sin y/y integral from q₁, without cancellation at small A, y
		Wy = (A * q[1] + 2eA * sh^2) * A + eA * siny * y, A^2 * q[2] + eA * (2sh^2 + A * (1 - sincy))
		Wx, Wy .* inv(A^2 + y²)
	else  # 2x > A ≥ 1: not small_x
		Nre = 1 - eA * cosy
		_phi_pair(A, x, ex, em2x), (Nre * A + eA * siny * y, Nre - A * eA * sincy) .* inv(A^2 + y²)
	end
	_generator_poly(z, k, S, _cubic_closed((Wx..., Wy...), x², y², Θ), JΔλ)
end

# The cubic of f from (f̄(x), f̃(x), f̄(iy), f̃(iy)), the even part f̄(λ) = (f(A+λ) + f(A−λ))/2 and the odd part
# f̃(λ) = (f(A−λ) − f(A+λ))/(2λ): convex weights x²/Θ, y²/Θ for k₀, k₁, divided differences over Θ for k₂, k₃.
@inline _cubic_closed((cx, sx, cy, sy), x², y², Θ) = let iΘ = inv(Θ), wx = x² * iΘ, wy = y² * iΘ
	(wy * cx + wx * cy, -(wy * sx + wx * sy), (cx - cy) * iΘ, (sy - sx) * iΘ)
end

# The cubic of f from its Taylor coefficients cₘ = f⁽ᵐ⁾(A)/m!, m = 0…11, for Θ < 0.01: with the complete homogeneous
# polynomials hₙ of x², −y² (h₀ = 1, h₁ = σ₁, hₙ = σ₁hₙ₋₁ + τhₙ₋₂), k₂ = Σₙ c₂ₙ₊₂hₙ, k₀ = c₀ + τΣₙ c₂ₙ₊₄hₙ, and the odd
# coefficients likewise; terms beyond the last are below Θ⁵/12!.
@inline _cubic_series(c, σ₁, τ) = begin
	h = (one(σ₁), σ₁, σ₁^2 + τ, σ₁ * (σ₁^2 + τ) + τ * σ₁, σ₁ * (σ₁ * (σ₁^2 + τ) + τ * σ₁) + τ * (σ₁^2 + τ))
	k₀ = c[1] + τ * (c[5] * h[1] + c[7] * h[2] + c[9] * h[3] + c[11] * h[4])
	k₁ = c[2] + τ * (c[6] * h[1] + c[8] * h[2] + c[10] * h[3] + c[12] * h[4])
	k₂ = c[3] * h[1] + c[5] * h[2] + c[7] * h[3] + c[9] * h[4] + c[11] * h[5]
	k₃ = c[4] * h[1] + c[6] * h[2] + c[8] * h[3] + c[10] * h[4] + c[12] * h[5]
	(k₀, k₁, k₂, k₃)
end

const _INV_FACTORIALS = ntuple(i -> 1 / factorial(i - 1), 18)  # 1/m!, m = 0…17
@inline _invfact(x, m) = oftype(x, _INV_FACTORIALS[m + 1])

# Taylor coefficients at A of e^(−z), and of φ from its moments q
@inline _exp_taylor(eA) = ntuple(i -> (isodd(i) ? eA : -eA) * _invfact(eA, i - 1), Val(12))
@inline _phi_taylor(q) = ntuple(i -> isodd(i) ? q[i] : -q[i], Val(12))

# qₘ = ∫₀¹ tᵐ/m!·e^(−At) dt = (−1)ᵐφ⁽ᵐ⁾(A)/m!, m = 0…11, for 0 ≤ A < 1: downward recurrence qₘ₋₁ = A·qₘ + e^(−A)/m!,
# stable for A < 1, from q₁₅ to first order in A.
@inline _phi_moments(A, eA) = begin
	q15 = eA * (_invfact(A, 16) + A * _invfact(A, 17))
	qs = unrolled_accumulate((q, f) -> A * q + eA * f, ntuple(i -> _invfact(A, 16 - i), Val(15)); init=q15)  # q₁₄ … q₀
	ntuple(i -> qs[16 - i], Val(12))
end

# (f̄(x), f̃(x)) of `_cubic_closed` from the Taylor coefficients of f, for x < 1/5: terms beyond the last are below x¹²/12!
@inline _even_odd_series(c, x²) = (evalpoly(x², (c[1], c[3], c[5], c[7], c[9], c[11])), -evalpoly(x², (c[2], c[4], c[6], c[8], c[10], c[12])))

# (φ̄(x), φ̃(x)) in closed form from φ(A ∓ x), with e^(x−A) and e^(−2x) − 1 given
@inline _phi_pair(A, x, ex, em2x) = let φm = _phi(A - x), φp = (1 - ex * (1 + em2x)) / (A + x)
	((φm + φp) / 2, (φm - φp) / (2x))
end

# S_src + O·(S − S_src), with the source function S_src = K⁻¹J = Δλ·(A + Z)⁻¹J and
# (A + Z)⁻¹ = (A − Z)(A² − σ₁ + Z²)/((A² − x²)(A² + y²)), in units of A; 2x ≤ A keeps it well conditioned.
@inline _rt_step_formal(S, JΔλ, A, z, k, σ₁, sτ) = begin
	s₁ = σ₁ / A^2
	u = (1 - s₁) * JΔλ + _generator_mul(z, _generator_mul(z, JΔλ) / A) / A
	Ssrc = (u - _generator_mul(z, u) / A) / (A * (1 - s₁ - abs2(sτ / A^2)))
	Ssrc + _generator_poly(z, k, S - Ssrc)
end


@inline _integrate_ray_step_single(acc::AccValue{OpticalDepth}, obj, x4, st, Δλ) = begin
	k = st.k
	p = medium_at(obj, x4)
	u = four_velocity(p)
	k′ = lorentz_unboost(u, k)
	Ainv = absorption_invariant(p, k′)

	# Optical depth accumulation uses the invariant absorption 𝓐 = α_ν·ν:
	# τ = ∫ 𝓐 dλ, discretized as Σ (𝓐 Δλ).
	Δτ = Ainv * Δλ
	return AccValue{OpticalDepth}(acc.value + Δτ)
end

@inline _integrate_ray_step_single(acc::AccSpectralIndex, obj, x4, st, Δλ) = begin
	k = st.k
	p = medium_at(obj, x4)
	u = four_velocity(p)
	# Spectral index via AD: ν → ν·s. k ∝ ν, so per unscaled λ the coefficients are (𝓙, 𝓐)/s; Δλ is kept as is
	# (a strong zero stays exact).
	k′ = lorentz_unboost(u, k * acc.s)
	# st.ν_ref is the unperturbed reference frequency, not the AD-scaled k*acc.s.
	(; j, α) = invariant_coefficients(coefficient_kind(SpectralIndex()), p, k′, st.ν_ref)
	(j, α) = (j, α) ./ acc.s

	@boundscheck @assert ForwardDiff.value(α * Δλ) ≥ 0
	return AccSpectralIndex(_rt_step_scalar(acc.Iinv, j, α, Δλ), acc.s, acc.DT)
end

_integrate_ray_step_single(acc::Tuple{AccValue{Intensity}, AccValue{OpticalDepth}}, obj, x4, st, Δλ) = begin
	k = st.k
	p = medium_at(obj, x4)
	u = four_velocity(p)
	k′ = lorentz_unboost(u, k)
	(; j, α) = invariant_coefficients(coefficient_kind(Intensity()), p, k′, st.ν_ref)

	Δτ = α * Δλ
	@boundscheck @assert Δτ ≥ 0
	return (AccValue{Intensity}(_rt_step_scalar(acc[1].value, j, α, Δλ)),
			AccValue{OpticalDepth}(acc[2].value + Δτ))
end


# One sample per cell, `cell_offset` cell widths from its centre; each represents its full cell, and the nz cell
# widths sum to the clipped segment length. Shared by rendering and contribution profiles.
@inline _segment_samples(seg, nz, cell_offset) = begin
	@boundscheck @assert nz ≥ 1 "nz must be ≥ 1"
	Δs = width(seg) / nz
	_steprangelen_unchecked(leftendpoint(seg) + Δs / 2 + Δs * cell_offset, Δs, isempty(seg) ? 0 : nz)
end

# `StepRangeLen(ref, step, len)` built with `new`, for `len ≥ 0`: the constructor's length check interpolates
# `len` into its error message, and Julia 1.13 GPUCompiler rejects Metal kernels holding that code even when
# the check is optimized away. Relies on StepRangeLen's fields (ref, step, len, offset); tested against the constructor.
@generated _steprangelen_unchecked(ref::R, step::S, len::L) where {R, S, L<:Integer} =
	Expr(:new, StepRangeLen{R, R, S, L}, :ref, :step, :len, :(one($L)))


integrate_ray(obj::AbstractMedium, ray::Ray, what=Intensity()) = begin
	seg = z_interval_clipped(obj, ray)

	ν = frequency(ray)
	k1 = direction4(ray)
	st = RayState(ray)

	acc = if isempty(seg)
		# Type-promoting zero step, at an arbitrary point outside the medium. Δλ = `false`, the strong zero
		# (`false * Inf == 0`): the identity whatever the coefficients there.
		s = leftendpoint(seg)
		_integrate_ray_step(_init_acc(typeof(what), frequency(ray)), obj, ray.x0 + s * k1, st, false)
	else
		ss = _segment_samples(seg, ray.nz, ray.cell_offset)
		Δs = step(ss)
		Δλ = Δs / ν
		acc = _integrate_ray_step(_init_acc(typeof(what), frequency(ray)), obj, ray.x0 + first(ss) * k1, st, Δλ)
		for s in Iterators.drop(ss, 1)  # cannot use ss[2:end] because StepRangeLen indexing can throw, failing in Metal
			x = ray.x0 + s * k1
			acc = _integrate_ray_step(acc, obj, x, st, Δλ)
		end
		acc
	end

	return _postprocess_acc(acc, ν, what)
end


# --- CombinedMedium integration ---
# XXX: @inline hurts CPU performance a bit with 3+ objects, but without it GPU is slow
@inline _integrate_segment(acc, obj, ray, seg) = begin
	isempty(seg) && return acc
	ν = frequency(ray)
	k1 = direction4(ray)
	st = RayState(ray)
	ss = _segment_samples(seg, ray.nz, ray.cell_offset)
	Δs = step(ss)
	Δλ = Δs / ν
	for s in ss
		x = ray.x0 + s * k1
		acc = _integrate_ray_step(acc, obj, x, st, Δλ)
	end
	return acc
end

# N=1: delegate directly, zero overhead
integrate_ray(cm::CombinedMedium{<:Tuple{Any}}, ray::Ray, what=Intensity()) = integrate_ray(cm.objects[1], ray, what)

integrate_ray(cm::CombinedMedium, ray::Ray, what=Intensity()) = begin
	ν = frequency(ray)
	k1 = direction4(ray)

	# Type-promoting zero step, as in the single-medium integrate_ray
	obj1 = first(cm.objects)
	seg1 = z_interval_clipped(obj1, ray)
	s_init = leftendpoint(seg1)
	acc = _integrate_ray_step(_init_acc(typeof(what), frequency(ray)), obj1, ray.x0 + s_init * k1, RayState(ray), false)

	acc = _foldl(@inline((acc, obj) -> _integrate_segment(acc, obj, ray, z_interval_clipped(obj, ray))), acc, cm.objects)

	return _postprocess_acc(acc, ν, what)
end


# One constant-coefficient step as an affine map of the intensity, y ↦ t·y + σ, as in `_rt_step_scalar`:
# transmission `t` and source `σ = ∫₀^Δλ 𝓙̂·e^(−𝓐·(Δλ−λ)) dλ` as seen at the step exit.
@inline _rt_step_affine(Jinv, Ainv, Δλ) = begin
	Δτ = Ainv * Δλ
	if Δτ < Δτ_THRESHOLD_SERIES
		φ = _phi_thin(Δτ)
		return (t = 1 - Δτ * φ, σ = Jinv * Δλ * φ)
	end
	E = exp(-Δτ)
	(t = E, σ = (Jinv / Ainv) * (1 - E))
end

"""
	step_contribution(obj, x4, st::RayState, Δλ) -> (; Δτ, dIinv_source)

Optical depth `Δτ` of one transfer step of `obj` at `x4` over `Δλ`, and the step's source
`dIinv_source` (physical intensity scale) before attenuation by the medium in front of it.
Uses the pointwise coefficients of `obj`.
"""
@inline step_contribution(obj, x4, st::RayState, Δλ) = begin
	p = medium_at(obj, x4)
	u = four_velocity(p)
	(; j, α) = invariant_coefficients(coefficient_kind(Intensity()), p, lorentz_unboost(u, st.k), st.ν_ref)
	Δτ = α * Δλ
	@boundscheck @assert Δτ ≥ 0
	(; Δτ, dIinv_source = _rt_step_affine(j, α, Δλ).σ)
end

"""
	attenuate_to_observer(profile) -> StructArray

Add the columns `τ_front` (optical depth in front of each step, toward the observer) and
`dIν_to_obs = dIinv_source·exp(−τ_front)` (the step's contribution to the observed intensity)
to a per-step profile with columns `Δτ` and `dIinv_source`, ordered from source to observer.
"""
attenuate_to_observer(profile) = begin
	profile₁ = @insert profile.τ_front = _front_optical_depth(profile.Δτ)
	@insert profile₁.dIν_to_obs = map(profile₁) do (; dIinv_source, τ_front)
		dIinv_source * exp(-τ_front)
	end
end

# τ_front[i] = Σ_{j>i} Δτ[j]
_front_optical_depth(Δτ) = reverse(cumsum(reverse(Δτ))) .- Δτ


# A StructArray over the cells `integrate_ray` steps through, source to observer: the cell's `s`, `x4`, `Δs`, then the
# fields of `f(medium, x4, Δλ)`, with `medium` the one whose coefficients the step uses.
_map_ray_cells(f, obj::AbstractMedium, ray::Ray) = _map_segment_cells(f, obj, ray, z_interval_clipped(obj, ray), (;))
# components back to front, each with its own cells, as `_integrate_segment`; `component`: the index in `cm.objects`
_map_ray_cells(f, cm::CombinedMedium, ray::Ray) =
	StructArray(Iterators.flatten(_map_indexed(cm.objects) do obj, component
		_map_segment_cells(f, obj, ray, z_interval_clipped(obj, ray), (; component))
	end))

_map_segment_cells(f, obj, ray, seg, cell_fields) = begin
	k1 = direction4(ray)
	ss = _segment_samples(seg, ray.nz, ray.cell_offset)
	Δs = step(ss)
	Δλ = Δs / frequency(ray)
	map(StructArray(; s=ss)) do (; s)
		x4 = ray.x0 + s * k1
		(; s, x4, Δs, cell_fields..., f(obj, x4, Δλ)...)
	end
end


"""
	ray_contribution_profile(obj, ray, what=Intensity()) -> StructArray

The contribution of each step of `ray` through `obj` to the observed result of the render target `what`. The steps are
those of `integrate_ray`; for a `CombinedMedium`, the cells of each intersected component, back to front, with the
column `component`: its index in `objects`. A StructArray with columns:
- `s`: ray parameters of the cell samples used for stepping
- `x4`: cell sample 4-positions
- `Δs`: cell widths
- `component` (`CombinedMedium` only): index of the step's component in `objects`
- `dIν_to_obs`: per-step contribution to the final pixel (physical specific intensity), with
  `sum(profile.dIν_to_obs) ≈ render(ray, obj, what)` up to rounding

`what = Intensity()`: step `i` contributes its source attenuated by the optical depth in front of it (toward the
observer), `dIν_to_obs[i] = dIinv_source[i]·exp(−τ_front[i])`; with the columns
- `Δτ`: per-cell optical-depth increments
- `dIinv_source`: per-step source contribution (physical intensity scale) before front attenuation
- `τ_front`: cumulative optical depth in front of each step (τ from next step to exit)

A Stokes target (`StokesLinear()`, `Stokes()`): step `i` maps the camera-frame Stokes vector as `S ↦ Mᵢ·S + ΔSᵢ`,
emission `ΔSᵢ` and attenuation, Faraday rotation and conversion `Mᵢ` in its own field-aligned basis, which mixes the
Stokes components; its emission is carried through all steps in front of it, `dIν_to_obs[i] = M_N⋯M_{i+1}·ΔSᵢ`, a Stokes
vector of the target's type (`StokesIQU`, `StokesParams`).
"""
ray_contribution_profile(obj::AbstractMedium, ray::Ray, what=Intensity()) = _contributions(what, obj, ray, RayState(ray))

_contributions(::Intensity, obj, ray, st) =
	attenuate_to_observer(_map_ray_cells((medium, x4, Δλ) -> step_contribution(medium, x4, st, Δλ), obj, ray))

_contributions(what::AbstractStokesTarget, obj, ray, st) = begin
	steps = _map_ray_cells(obj, ray) do medium, x4, Δλ
		p = medium_at(medium, x4)
		u = four_velocity(p)
		(c, axis) = invariant_coefficients(coefficient_kind(what), p, lorentz_unboost(u, st.k), st.ν_ref)
		(; affine = _stokes_step_affine(_stokes_type(what), c, field_basis_rotation(u, st, axis), Δλ))
	end
	# From the observer backward: M becomes the transfer through a step and all steps in front of it,
	# ΔS the step's emission carried through the steps in front.
	seen = Iterators.accumulate(Iterators.reverse(steps.affine)) do front, (; M, ΔS)
		(; M = front.M * M, ΔS = front.M * ΔS)
	end
	return @delete (@insert steps.dIν_to_obs = reverse!(map(x -> x.ΔS, seen))).affine
end

# A Stokes step as an affine map of the camera-frame Stokes vector of type `TS`, S ↦ M·S + ΔS: `_stokes_step` with each
# component's transmission `t` (the columns of M, from the unit Stokes vectors) and source `σ` (ΔS) from `_rt_step_affine`.
_stokes_step_affine(::Type{TS}, c, R, Δλ) where {TS} = begin
	S0 = zero(TS{typeof(one(Δλ))})
	units = ntuple(i -> Base.setindex(S0, one(Δλ), i), Val(length(S0)))
	M = hcat(map(e -> _stokes_step((y, J, A) -> _rt_step_affine(J, A, Δλ).t * y, e, c, R), units)...)
	(; M, ΔS = _stokes_step((y, J, A) -> _rt_step_affine(J, A, Δλ).σ, S0, c, R))
end
# Full coefficients: the step is affine in (S, J), so M from the step without emission, ΔS from the step of S = 0.
_stokes_step_affine(::Type{TS}, c::PolarizedCoefficients, R, Δλ) where {TS} = begin
	S0 = zero(TS{typeof(one(Δλ))})
	units = ntuple(i -> Base.setindex(S0, one(Δλ), i), Val(length(S0)))
	M = hcat(map(e -> _polarized_step(e, _scale(c, false, true), R, Δλ), units)...)
	(; M, ΔS = _polarized_step(S0, c, R, Δλ))
end
