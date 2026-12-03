@kwdef struct UnitsContext{TL,TB,Tn,TF,Tc,TI,TT}
	L0::TL = 1u"cm"        # physical length per 1 code length
	B0::TB = 1u"Gauss"         # physical B-field per 1 code B
	ne0::Tn = 1u"cm^-3"    # physical density per 1 code density
	ν0::TF = 1u"Hz"        # physical frequency per 1 code frequency
	Iν0::TI = 1u"erg/s/cm^2/Hz/sr"  # physical specific intensity per 1 code specific intensity
	c::Tc = 1u"c"
	T0::TT = 1u"cm" / c  # physical time per 1 code time; has to be consistent with L0 and c
end

const UCTX = UnitsContext()


@unstable begin

_u_to_code(x::Number, scale::Real) = let
	@assert scale == 1
	NoUnits(x)
end
_u_to_code(x::Number, scale::AbstractQuantity) = NoUnits(x / scale)
_u_to_code(x::AbstractArray, scale) = _u_to_code.(x, scale)
_u_to_code(x::AbstractInterval, scale) = @modify(x -> _u_to_code(x, scale), endpoints(x)[∗])

"""
    to_code_units(obj)

Convert a model with physical units (medium, camera, or any part of one) to plain numbers in the
code units of `UCTX`. Each type declares the code unit of each of its unitful fields in
`to_code_units_own_fields`; dimensionless quantities (e.g. angles in degrees) become plain numbers.
Throws if any quantity is left, i.e. sits in a field that no rule covers.
"""
function to_code_units(obj)
	res = modify_tree(to_code_units_own_fields, obj)
	return modify_tree(_assert_no_units, res)
end

_assert_no_units(x) = x
_assert_no_units(q::AbstractQuantity) =
	error("to_code_units: $q (dimension $(dimension(q))) is left in the result: the field holding it has no code-unit rule in `to_code_units_own_fields`")

"""
    to_code_units_own_fields(x)

`to_code_units` rule for a single object: converts only its own unitful fields, each with its code
unit (e.g. `UCTX.L0` for lengths), not the objects nested inside it — those are reached by the walk.
Default: no change.
"""
to_code_units_own_fields(x) = x
to_code_units_own_fields(q::AbstractQuantity) = dimension(q) == NoDims ? NoUnits(q) : q

end


@unstable withunits(::typeof(render), cam, obj, what; kwargs...) = _upost_render(render(cam, obj, what; kwargs...), what)

_upost_render(result, ::Intensity) = result * UCTX.Iν0
_upost_render(result, ::AbstractStokesTarget) = result * UCTX.Iν0
_upost_render(result, ::OpticalDepth) = result  # dimensionless
_upost_render(result, ::SpectralIndex) = result  # dimensionless
_upost_render(result, what::Tuple) = ntuple(length(what)) do i
	_upost_render(getindex.(result, i), what[i])
end
