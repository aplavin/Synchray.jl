"""General ray-sphere intersection: returns interval in ray parameter `s`."""
_sphere_z_interval(center_xyz, radius, ray::Ray) = begin
	n̂ = direction3(ray)
	r0 = @swiz ray.x0.xyz
	Δ = center_xyz - r0
	s_c = dot(Δ, n̂)
	b2 = dot(Δ, Δ) - s_c^2
	r2 = radius^2
	b2 > r2 && return _empty_interval(s_c)
	ds = √(r2 - b2)
	return (s_c - ds) .. (s_c + ds)
end

@kwdef struct UniformSphere{TC,TR,TU,FJ,FA} <: AbstractMedium
	center::TC
	radius::TR
	u0::TU
	jν::FJ   # comoving emissivity j_ν (constant)
	αν::FA   # comoving absorption α_ν (constant)
end

is_time_independent(::UniformSphere) = true
z_interval(obj::UniformSphere, ray::Ray) =
	_sphere_z_interval(@swiz(obj.center.xyz), obj.radius, ray)

four_velocity(obj::UniformSphere, x4) = obj.u0

coefficients(K, obj::UniformSphere, x4, k′) = with_axis(K, UnpolarizedCoefficients(frequency(k′) * obj.jν, frequency(k′) * obj.αν), nothing)



@kwdef struct MovingUniformEllipsoid{TC,TSZ,TU,FJ,FA} <: AbstractMedium
	center::TC
	sizes::TSZ
	u0::TU
	jν::FJ   # comoving emissivity j_ν (constant)
	αν::FA   # comoving absorption α_ν (constant)
end

_spatial_in_rest(u, v) = begin
	β = beta(u)
	β2 = dot(β, β)
	xyz = (@swiz v.xyz)
	if iszero(β2)
		return xyz
	end
	γ = u.t
	f = ((γ - 1) * dot(β, xyz) / β2 - γ * v.t)
	return xyz + f * β
end

# Rest-frame spatial offset of `x4` from the inertial worldline through `x0` with 4-velocity `u`.
_rest_offset(u, x0, x4) = let Δ = x4 - x0
	_spatial_in_rest(u, Δ + minkowski_dot(Δ, u) * u)
end

"""
Worldtube of a rigid axis-aligned ellipsoid with rest-frame semi-axes `sizes`, whose center
event `x_c0` moves with constant 4-velocity `u`. Returns the ray-parameter interval where the
ray `x(s) = ray.x0 + s·direction4(ray)` is inside (`(Δx/sx)² + (Δy/sy)² + (Δz/sz)² ≤ 1` in the
comoving frame). `sizes == SVector(R,R,R)` recovers the moving sphere.
"""
_ellipsoid_worldtube_interval(u::FourVelocity, x_c0::FourPosition, sizes::SVector{3}, ray::Ray) = begin
	kdir = direction4(ray)
	p0 = _rest_offset(u, x_c0, ray.x0)
	p1 = _spatial_in_rest(u, kdir + minkowski_dot(kdir, u) * u)

	s² = sizes .^ 2
	A = sum(p1 .^ 2 ./ s²)
	B = 2 * sum(p0 .* p1 ./ s²)
	C = sum(p0 .^ 2 ./ s²) - one(A)
	D = B^2 - 4 * A * C

	(!(D > 0) || iszero(A)) && return _empty_interval(A)

	sD = √(D)
	s1 = (-B - sD) / (2 * A)
	s2 = (-B + sD) / (2 * A)
	return min(s1, s2) .. max(s1, s2)
end

z_interval(obj::MovingUniformEllipsoid, ray::Ray) =
	_ellipsoid_worldtube_interval(obj.u0, obj.center, obj.sizes, ray)

four_velocity(obj::MovingUniformEllipsoid, x4) = obj.u0
coefficients(K, obj::MovingUniformEllipsoid, x4, k′) = with_axis(K, UnpolarizedCoefficients(frequency(k′) * obj.jν, frequency(k′) * obj.αν), nothing)


# `electrons`: populations as in `SynchrotronEmission`, `ne => model`, their profiles evaluated with `geom = nothing`
struct UniformSynchrotronSphere{TC,TR,TU,TB,Te} <: AbstractMedium
	center::TC
	radius::TR
	u0::TU
	B0::TB
	electrons::Te
	UniformSynchrotronSphere(center, radius, u0, B0, electrons) = let pops = _populations(electrons)
		new{typeof(center), typeof(radius), typeof(u0), typeof(B0), typeof(pops)}(center, radius, u0, B0, pops)
	end
end
UniformSynchrotronSphere(; center, radius, u0, B0, electrons) = UniformSynchrotronSphere(center, radius, u0, B0, electrons)

is_time_independent(obj::UniformSynchrotronSphere) = unrolled_all(is_time_independent, _as_tuple(obj.electrons))
z_interval(obj::UniformSynchrotronSphere, ray::Ray) =
	_sphere_z_interval(@swiz(obj.center.xyz), obj.radius, ray)

four_velocity(obj::UniformSynchrotronSphere, x4) = obj.u0

electron_density(obj::UniformSynchrotronSphere, x4) = _total_density(obj.electrons, nothing, x4)
magnetic_field(obj::UniformSynchrotronSphere{<:Any,<:Any,<:Any,<:Number}, x4) = FullyTangled(obj.B0)
magnetic_field(obj::UniformSynchrotronSphere{<:Any,<:Any,<:Any,<:SVector{3}}, x4) = obj.B0
coefficients(K, obj::UniformSynchrotronSphere, x4, k′) = synchrotron_coefficients(K, _populations_at(obj.electrons, nothing, x4), magnetic_field(obj, x4), k′)
