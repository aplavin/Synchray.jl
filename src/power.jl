# AD-safe sqrt: forward identical to `sqrt`, but forces the ForwardDiff derivative to 0 at x==0 (its
# true value, since composites like Bperp^q, q>0 vanish there) instead of the spurious inv(2√0)·0 =
# Inf·0 = NaN that poisons the adjoint when B ∥ line of sight (Bperp=0).
@inline sqrt₀(x::Real) = sqrt(x)
@inline function sqrt₀(d::ForwardDiff.Dual{T}) where {T}
	v  = ForwardDiff.value(d)
	sv = sqrt(v)
	deriv = iszero(v) ? zero(sv) : inv(2sv)
	return ForwardDiff.Dual{T}(sv, deriv * ForwardDiff.partials(d))
end

struct FixedExponent{P} end
@unstable FixedExponent(p) = FixedExponent{p}()
FixedExponent(p::FixedExponent) = p  # idempotent: preparing an already-prepared object must not nest
@inline _half(x::Real) = x / 2
@inline _half(::FixedExponent{x}) where {x} = FixedExponent{x / 2}()

@inline @generated Base.:^(x::Number, ::FixedExponent{P}) where {P} = let
	isinteger(P) && return :(Base.literal_pow(^, x, $(Val(Int(P)))))
	# Quarter-integer: x^n times square roots (P=1.25 → x·⁴√x, P=1.5 → x·√x, P=1.75 → x·√x·⁴√x): exact, no `pow`.
	# Uses `sqrt₀` so the AD derivative is finite at x==0 (avoids the √-at-0 `Inf*0=NaN`).
	if isinteger(4P)
		n = floor(Int, P)
		q = Int(4 * (P - n))
		root = q == 1 ? :(sqrt₀(sqrt₀(x))) : q == 2 ? :(sqrt₀(x)) : :(sqrt₀(x) * sqrt₀(sqrt₀(x)))
		return :(Base.literal_pow(^, x, $(Val(n))) * $root)
	end
	# Other exponents: 2^(P·log2 x), accurate to ~|P·log2 x| ulp; exp2 and log2 are hardware instructions on GPUs.
	# Zero branch: x = 0 with a zero AD derivative stays (0, 0), where log2 would give a NaN derivative.
	:(iszero(x) ? zero(x) : exp2($P * log2(x)))
end

Base.:-(a::FixedExponent{P}) where {P} = FixedExponent{-P}()
Base.:-(::FixedExponent{P}, ::FixedExponent{Q}) where {P, Q} = FixedExponent{P - Q}()
Base.inv(::FixedExponent{P}) where {P} = FixedExponent{inv(P)}()

@inline _value(p::Real) = p
@inline _value(::FixedExponent{P}) where {P} = P

@unstable _to_float_type(::Type{TF}, ::FixedExponent{P}) where {TF, P} = FixedExponent(TF(P))


struct StaticNum{X} end

Base.:+(a::Number, ::StaticNum{X}) where {X} = a + X
Base.:+(a::FixedExponent{P}, ::StaticNum{X}) where {P, X} = FixedExponent{P + X}()

Base.:*(a::Number, ::StaticNum{X}) where {X} = a * X
Base.:*(a::FixedExponent{P}, ::StaticNum{X}) where {P, X} = FixedExponent{P * X}()
