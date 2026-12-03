"""
Module for profile wrapper types.

Profiles define how physical quantities (density, field strength, velocity)
vary spatially, with different patterns of dependence on natural coordinates.
"""
module Profiles

# No type exports - always use Profiles.Axial(), etc.

struct PowerLaw{Texp,Tval,Ts0}
	exp::Texp
	val0::Tval
	s0::Ts0
end
PowerLaw(exp; val0, s0=one(val0)) = PowerLaw(exp, val0, s0)

"""
    DoublePowerLaw(exp1, exp2; val0, s0)

Smooth double power law `val0 * (s/s0)^exp1 / (1 + (s/s0)^(exp1+exp2))`:
rises as `s^exp1` for `s ≪ s0`, falls as `s^-exp2` for `s ≫ s0`,
peaks at `s0 * (exp1/exp2)^(1/(exp1+exp2))`.
"""
struct DoublePowerLaw{Texp1,Texp2,Tval,Ts0}
	exp1::Texp1
	exp2::Texp2
	val0::Tval
	s0::Ts0
end
DoublePowerLaw(exp1, exp2; val0, s0=one(val0)) = DoublePowerLaw(exp1, exp2, val0, s0)

using DispatchDoctor: @unstable
@unstable struct LinearInterp{Tpts}
	points::Tpts  # Tuple of (x, y) pairs, sorted by x
	
    function LinearInterp(points)
        @assert !isempty(points)
		sorted_pts = sort(collect(points); by=first) |> Tuple
		new{typeof(sorted_pts)}(sorted_pts)
	end
end

"""
    Axial{F}

Profile depending only on the axial coordinate `s`.

# Example
```julia
ne = Profiles.Axial(PowerLaw(-2; val0=1e4, s0=1pc))
```
"""
struct Axial{F}
    f::F
end

"""
    Transverse{F}

Profile depending only on the normalized transverse coordinate `η`.

# Example
```julia
ne = Profiles.Transverse(η -> exp(-η^2))
```
"""
struct Transverse{F}
    f::F
end

"""
    Radial{F}

Profile depending only on the distance from the origin `r = |x⃗|`.

# Example
```julia
ne = Profiles.Radial(r -> exp(-r^2))
```
"""
struct Radial{F}
    f::F
end

"""
    AxialTransverse{Fz, Fη}

Profile as a separable product of axial and transverse functions: `f(z) * g(η)`.

# Example
```julia
ne = Profiles.AxialTransverse(
    z -> (z/z0)^-2,           # axial decline
    η -> exp(-η^2 / 0.5^2)    # Gaussian transverse profile
)
```
"""
struct AxialTransverse{Fz, Fη}
    f_z::Fz      # function of z
    f_η::Fη      # function of η
end

"""
    Natural{F}

Profile depending on the full natural coordinate tuple.

# Example
```julia
ne = Profiles.Natural(c -> c.z^-2 * exp(-c.η^2))
```
"""
struct Natural{F}
    f::F
end

"""
    Raw{F}

Profile with raw access to geometry and position.

# Example
```julia
ne = Profiles.Raw((geom, x4) -> custom_density(geom, x4))
```
"""
struct Raw{F}
    f::F
end

"""
    Constant{T}

Constant value profile (independent of position).

# Example
```julia
ne = Profiles.Constant(1e4)
```
"""
struct Constant{T}
    val::T
end

"""
    Modified{Tbase, Tmod}

Profile modified by a multiplicative pattern/modifier.

# Fields
- `base`: Original profile
- `modifier`: Function `(geom, x4, base_val) -> modified_val`

# Example
```julia
ne = Profiles.Modified(
    Profiles.Axial(base_density),
    (geom, x4, val) -> val * pattern_factor(geom, x4)
)
```
"""
struct Modified{Tbase, Tmod}
    base::Tbase
    modifier::Tmod
end

"""
    RigidRotation{T1, T2}

Profile for rigid rotation: β = β_ref × (ρ / ρ_ref).

Returns a value proportional to the distance from the geometry axis,
implementing constant angular velocity ω = β_ref / ρ_ref.

# Fields
- `β_ref::T1`: Reference beta at distance ρ_ref from axis
- `ρ_ref::T2`: Reference distance from axis

# Example
```julia
# β_φ = 0.1 at ρ = 1 pc, scaling linearly with ρ
rotation_profile = Profiles.RigidRotation(β_ref=0.1, ρ_ref=1u"pc")
```
"""
@kwdef struct RigidRotation{T1, T2}
    β_ref::T1
    ρ_ref::T2
end

end # module Profiles


@inline (pl::Profiles.PowerLaw)(s) = s > 0 ? pl.val0 * (s / pl.s0)^pl.exp : zero(s / pl.s0)

# s^(exp1+exp2) computed as s^exp1 * s^exp2: the exponents may be FixedExponents, which don't add
@inline function (pl::Profiles.DoublePowerLaw)(s)
	s > 0 || return zero(s / pl.s0)
	rat = s / pl.s0
	v1 = rat^pl.exp1
	return pl.val0 * v1 / (1 + v1 * rat^pl.exp2)
end

@inline (li::Profiles.LinearInterp)(s) = _linterp(li, s)  # so that @stable handles it
function _linterp(li::Profiles.LinearInterp, s)
	pts = li.points
	length(pts) == 1 && return last(first(pts))
	
	x1, y1 = first(pts)
	s <= x1 && return y1  # Flat before first point
	
	xn, yn = last(pts)
	s >= xn && return yn  # Flat after last point
	
	# Linear interpolation between points
	for i in 1:length(pts)-1
		x_lo, y_lo = pts[i]
		x_hi, y_hi = pts[i+1]
		if x_lo <= s <= x_hi
			t = (s - x_lo) / (x_hi - x_lo)
			return y_lo + t * (y_hi - y_lo)
		end
	end
	return yn  # Fallback
end


@inline function (p::Profiles.Axial)(geom, x4)
    z = natural_coords(geom, x4, Val(:z))
    return p.f(z)
end

@inline function (p::Profiles.Transverse)(geom, x4)
    coords = natural_coords(geom, x4)
    return p.f(coords.η)
end

@inline function (p::Profiles.Radial)(geom, x4)
    r = norm(@swiz x4.xyz)
    return p.f(r)
end

@inline function (p::Profiles.AxialTransverse)(geom, x4)
    coords = natural_coords(geom, x4)
    return p.f_z(coords.z) * p.f_η(coords.η)
end

@inline function (p::Profiles.Natural)(geom, x4)
    coords = natural_coords(geom, x4)
    return p.f(coords)
end

@inline (p::Profiles.Raw)(geom, x4) = p.f(geom, x4)
@inline is_time_independent(p::Profiles.Raw) = is_time_independent(p.f)

@inline (p::Profiles.Constant)(geom, x4) = p.val

@inline function (p::Profiles.Modified)(geom, x4)
    base_val = p.base(geom, x4)
    return p.modifier(geom, x4, base_val)
end
@inline is_time_independent(p::Profiles.Modified) = is_time_independent(p.base) && is_time_independent(p.modifier)

@inline function (p::Profiles.RigidRotation)(geom, x4)
    (; ρ) = _cylindrical_coords(geometry_axis(geom), x4)
    return p.β_ref * (ρ / p.ρ_ref)
end

# their functions see only spatial coordinates
@inline is_time_independent(::Union{Profiles.Axial, Profiles.Transverse, Profiles.Radial, Profiles.AxialTransverse,
    Profiles.Natural, Profiles.Constant, Profiles.RigidRotation}) = true


@unstable begin

prepare_own_fields(pl::Profiles.PowerLaw) = @modify(FixedExponent, pl.exp)
prepare_own_fields(pl::Profiles.DoublePowerLaw) = modify(FixedExponent, pl, @o _.exp1 _.exp2)

to_code_units_own_fields(p::Profiles.RigidRotation) = @modify(x -> _u_to_code(x, UCTX.L0), p.ρ_ref)

# Code units of a profile depend on where it is used: its holder (e.g. `ElectronPopulation.ne`) knows
# the value unit `valu`, and the coordinate wrapper (`Axial`, `Transverse`, …) knows the argument unit `argu`.
# Profiles without units-dependent fields of their own (closures, `Natural`, `RigidRotation`, …) are
# unchanged here; any quantity left inside them makes `to_code_units` throw.
_profile_to_code_units(p; valu, argu=nothing) = p
_profile_to_code_units(p::Profiles.Constant; valu) = @modify(v -> _u_to_code(v, valu), p.val)
_profile_to_code_units(pl::Profiles.PowerLaw; argu, valu) = Profiles.PowerLaw(pl.exp; val0=_u_to_code(pl.val0, valu), s0=_u_to_code(pl.s0, argu))
_profile_to_code_units(pl::Profiles.DoublePowerLaw; argu, valu) = Profiles.DoublePowerLaw(pl.exp1, pl.exp2; val0=_u_to_code(pl.val0, valu), s0=_u_to_code(pl.s0, argu))
_profile_to_code_units(li::Profiles.LinearInterp; argu, valu) = Profiles.LinearInterp(map(((x, y),) -> (_u_to_code(x, argu), _u_to_code(y, valu)), li.points))
_profile_to_code_units(p::Profiles.Axial; valu) = @modify(f -> _profile_to_code_units(f; valu, argu=UCTX.L0), p.f)
_profile_to_code_units(p::Profiles.Transverse; valu) = @modify(f -> _profile_to_code_units(f; valu, argu=1), p.f)
_profile_to_code_units(p::Profiles.Radial; valu) = @modify(f -> _profile_to_code_units(f; valu, argu=UCTX.L0), p.f)
_profile_to_code_units(p::Profiles.AxialTransverse; valu) = @p let
    p
    @modify(_profile_to_code_units(_; valu, argu=UCTX.L0), __.f_z)
    @modify(_profile_to_code_units(_; valu, argu=1), __.f_η)
end
_profile_to_code_units(p::Profiles.Modified; valu) = @modify(b -> _profile_to_code_units(b; valu), p.base)

end
