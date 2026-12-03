module Synchray

using Reexport
@reexport using StaticArrays
@reexport using IntervalSets
@reexport using Swizzling
@reexport using LinearAlgebra
@reexport using Unitful
import Unitful: AbstractQuantity
@reexport using DataPipes
@reexport using Accessors
@reexport import AccessorsExtra: construct
using AccessorsExtra: RecursiveOfType
using ForwardDiff
using QuadGK
import SpecialFunctions
import Bessels
using Statistics: mean
using StructArrays
using RectiGrids
@reexport using Rotations: RotX, RotY, RotZ
using Rotations: Rotation, RotMatrix, RotMatrix3
import PolarizedTypes
using PolarizedTypes: StokesParams, CoherencyMatrix, evpa, linearpol, mpol, polarization, fracpolarization, polellipse
using Skipper
using UnrolledUtilities: StaticOneTo, unrolled_accumulate, unrolled_all, unrolled_map, unrolled_reduce, unrolled_sum
using DispatchDoctor: @stable, @unstable


@stable default_mode="disable" begin

@unstable begin

# ── Model-tree walk ──────────────────────────────────────────────────────────────────────────────
# A model (medium, camera, or any part of one) is a tree of nested objects. Operations on it are a
# per-node rule plus this one shared walk, so container types need no propagation methods.

"""
    modify_tree(rule, obj)

Apply `rule` to every part of the model `obj` (as `AccessorsExtra.Children` defines them: struct
fields, array elements, rotation parameters, …), children before their parent: the parent's rule sees
its already-processed children. Returns the rebuilt model.

Arrays whose element type the walk keeps are returned as-is, without copying. This assumes `rule`
changes a value only by changing its type (e.g. `Float64` to `Float32`, a number to a `FixedExponent`).
"""
modify_tree(rule, obj) = modify(rule, obj, RecursiveOfType(Any; recurse=T -> _descend(rule, T), order=:post))

_descend(rule, ::Type) = true
# Concreteness required: elements of an abstract eltype can have different types.
_descend(rule, ::Type{<:AbstractArray{E}}) where {E} =
	!(isconcretetype(E) && Base.promote_op(modify_tree, typeof(rule), E) === E)


"""
    prepare_for_computations(obj)

Convert a model to the form used for fast evaluation: power-law exponents become `FixedExponent`s
(compile-time constants), angles cache their trig values, rotations become matrices.
Applies `prepare_own_fields` to every part of `obj`. Idempotent.
"""
prepare_for_computations(obj) = modify_tree(prepare_own_fields, obj)

"""
    prepare_own_fields(x)

`prepare_for_computations` rule for a single object: converts only its own fields, not the
objects nested inside it — those are reached by the walk. Default: no change.
"""
prepare_own_fields(x) = x


"""
    to_float_type(TF, obj)

Convert every floating-point number in `obj` to `TF`, including `FixedExponent` exponents and the
values inside `Quantity`s. Arrays already of the target type are returned as-is, without copying.
"""
to_float_type(::Type{TF}, obj) where {TF<:AbstractFloat} = modify_tree(Base.Fix1(_to_float_type, TF), obj)

_to_float_type(::Type{TF}, x) where {TF} = x
_to_float_type(::Type{TF}, x::AbstractFloat) where {TF} = TF(x)

end

# Unrolled over a tuple (elements of different types, no dynamic dispatch: GPU-safe), a loop over a vector.
# `@propagate_inbounds`: a caller's `@inbounds` reaches `op` (Base `foldl` drops it).
# Tuple `_any` evaluates every `f`, no early stop: the compiler then merges a caller's later per-element `f` calls into
# these; an unrolled early-stop chain followed by them makes Metal compile time superlinear in the elements.
# A vector loop isn't unrolled, so it stops at the first `true`.
@inline _any(f, itr::Tuple) = any(unrolled_map(f, itr))
@inline _any(f, itr::AbstractVector) = any(f, itr)
@inline _all(f, itr::Tuple) = unrolled_all(f, itr)
@inline _all(f, itr::AbstractVector) = all(f, itr)
# f(element, index)
@inline _map_indexed(f, itr::Tuple) = unrolled_map(f, itr, StaticOneTo(length(itr)))
@inline _map_indexed(f, itr::AbstractVector) = map(f, itr, eachindex(itr))
Base.@propagate_inbounds _foldl(op, acc, itr::Tuple) = unrolled_reduce(op, itr; init=acc)
Base.@propagate_inbounds _foldl(op, acc, itr::AbstractVector) = begin
	for x in itr
		acc = op(acc, x)
	end
	acc
end

# cgs physical constants; e in statC: e[C]·c[cm/s]/10
const _CGS = let c = ustrip(u"cm/s", 1.0u"c")
	(; e = ustrip(u"C", 1.0u"q") * c / 10, me = ustrip(u"g", 1.0u"me"), c, h = ustrip(u"erg*s", 1.0u"h"))
end

include("power.jl")
include("minkowski.jl")
include("mediums.jl")
include("synchrotron/power_law_electrons.jl")
include("synchrotron/broken_powerlaw.jl")
include("synchrotron/thermal_electrons.jl")
include("camera.jl")
include("synchrotron/polarization.jl")
include("test_objects/slabs.jl")
include("test_objects/spheres.jl")
include("transfer.jl")
include("units.jl")

# Modular architecture
include("geometries.jl")
include("directions.jl")
include("profiles.jl")
include("field_specs.jl")
include("patterns.jl")
include("synchrotron/emission.jl")
include("emission_models.jl")
include("emission_region.jl")


end

# we only export a few things from this module;
# the user is recommended to do `import Synchray as S`
# and then access things as `S.SomeType` or `S.some_function`
export Geometries, Directions, Profiles, Patterns

using .Profiles: PowerLaw, DoublePowerLaw

end
