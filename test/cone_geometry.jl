@testitem "z_interval for conical geometry" begin
	import Synchray as S

	ray_at(x, y; ν=1.0) = S.RayZ(; x0=S.FourPosition(0.0, x, y, 0.0), k=ν, nz=16)

	@testset "axis = ẑ (easy hardcode)" begin
		rotation_local_to_lab = RotY(0.0)
		φ = 0.2
		z = 1.0..5.0
		geom = S.Geometries.Conical(; rotation_local_to_lab, φj=φ, z)
		
		# On-axis: interval is exactly the truncation.
		@test S.z_interval(geom, ray_at(0.0, 0.0)) == z

		# Off-axis but within projected cone.
		x = 0.5 * maximum(z) * tan(φ)
		expected = (x / tan(φ)) .. maximum(z)
		@test S.z_interval(geom, ray_at(x, 0.0)) ≈ expected

		# Outside projected cone: miss.
		xmiss = 1.1 * maximum(z) * tan(φ)
		@test S.z_interval(geom, ray_at(xmiss, 0.0)) |> isempty
	end

	@testset "tilted axis: z-axis included/excluded" begin
		z = 2.0..6.0

		# If θ < φ, the entire z-axis lies inside the cone (constant opening angle).
		θ_in = 0.05
		φ = 0.2
		geom_in = S.Geometries.Conical(; rotation_local_to_lab=RotY(θ_in), φj=φ, z)
		expected_in = (minimum(z) / cos(θ_in)) .. (maximum(z) / cos(θ_in))
		@test S.z_interval(geom_in, ray_at(0.0, 0.0)) ≈ expected_in

		# If θ > φ, the z-axis is outside the cone: miss.
		θ_out = 0.3
		φ = 0.1
		geom_out = S.Geometries.Conical(; rotation_local_to_lab=RotY(θ_out), φj=φ, z)
		@test S.z_interval(geom_out, ray_at(0.0, 0.0)) |> isempty
	end

	@testset "axis ⟂ ray direction (axis = x̂)" begin
		rotation_local_to_lab = RotY(π/2)
		φ = 0.3
		z = 1.0..3.0
		geom = S.Geometries.Conical(; rotation_local_to_lab, φj=φ, z)

		# For axis=x̂, z-coordinate is x (constant); require x∈z and y^2+z^2 ≤ tan^2(φ)*x^2.
		x = 2.0
		y = 0.0
		dz = abs(x) * tan(φ)
		expected = (-dz) .. dz
		@test S.z_interval(geom, ray_at(x, y)) ≈ expected

		# Same cone but outside truncation in z: miss.
		@test S.z_interval(geom, ray_at(4.0, 0.0)) |> isempty

		# Point outside the +axis half-cone.
		@test S.z_interval(geom, ray_at(-2.0, 0.0)) |> isempty
	end

	@testset "edge cases" begin
		# Ray goes exactly along the cone surface (a generatrix): z-axis on the boundary.
		# Choose axis tilted by θ==φ so that angle(axis, e_z)==φ.
		φ = 0.2
		rotation_local_to_lab = RotY(φ)
		z = 1.0..5.0
		geom = S.Geometries.Conical(; rotation_local_to_lab, φj=φ, z)
		expected = (minimum(z) / cos(φ)) .. (maximum(z) / cos(φ))
		@test S.z_interval(geom, ray_at(0.0, 0.0)) ≈ expected

		# Apex-only contact: z-axis outside the cone for θ>φ, but still intersects at z=0.
		# With z including 0, the intersection is a single point.
		θ = 0.3
		φ = 0.1
		rotation_local_to_lab = RotY(θ)
		z = 0.0..1.0
		geom = S.Geometries.Conical(; rotation_local_to_lab, φj=φ, z)
		@test S.z_interval(geom, ray_at(0.0, 0.0)) == 0.0 .. 0.0
	end
end


@testitem "Conical: envelope radius" begin
	import Synchray as S

	cone = S.Geometries.Conical(; rotation_local_to_lab=RotY(0.3), φj=0.1, z=1.0..10.0)
	@testset for g in (cone, S.prepare_for_computations(cone))
		@test (@inferred S._envelope_radius(g, 4.0)) ≈ 0.4013386883418022 rtol=1e-14  # 4 tan 0.1
		# the envelope is the η = 1 surface
		@test S.natural_coords(g, S.FourPosition(0.0, (RotY(0.3) * SVector(0.0, 0.4013386883418022, 4.0))...)).η ≈ 1 rtol=1e-14
	end
end

@testitem "z_interval for conical geometry: non-Z rays" begin
	import Synchray as S

	# Helper: create a Ray at position r0 with direction n̂
	function arb_ray(r0, n̂; ν=1.0, nz=16)
		n̂ = normalize(n̂)
		up = abs(dot(SVector(0.0, 1.0, 0.0), n̂)) < 0.9 ? SVector(0.0, 1.0, 0.0) : SVector(1.0, 0.0, 0.0)
		e1 = normalize(cross(up, n̂))
		e2 = cross(n̂, e1)
		S.Ray(S.FourPosition(0.0, r0...), S.photon_k(ν, n̂), e1, e2, nz)
	end

	@testset "Tilted ray through apex of Z-cone" begin
		φj = 0.2
		z = 1.0 .. 5.0
		geom = S.Geometries.Conical(; rotation_local_to_lab=RotY(0.0), φj, z)

		# Ray from origin at angle θ < φj: inside cone, interval = [z1/cos(θ), z2/cos(θ)]
		θ_in = 0.05
		n̂_in = SVector(sin(θ_in), 0.0, cos(θ_in))
		@test S.z_interval(geom, arb_ray(SA[0,0,0], n̂_in)) ≈ (1.0 / cos(θ_in)) .. (5.0 / cos(θ_in))

		# Ray from origin at angle θ > φj: misses
		θ_out = 0.3
		n̂_out = SVector(sin(θ_out), 0.0, cos(θ_out))
		@test S.z_interval(geom, arb_ray(SA[0,0,0], n̂_out)) |> isempty

		# Ray at exactly θ = φj: on the cone surface (boundary)
		n̂_edge = SVector(sin(φj), 0.0, cos(φj))
		@test S.z_interval(geom, arb_ray(SA[0,0,0], n̂_edge)) ≈ (1.0 / cos(φj)) .. (5.0 / cos(φj))
	end

	@testset "Horizontal ray through Z-cone" begin
		φj = 0.3
		z = 1.0 .. 5.0
		geom = S.Geometries.Conical(; rotation_local_to_lab=RotY(0.0), φj, z)

		# Horizontal ray (along X) at height z_mid: crosses cone where |x| ≤ z_mid * tan(φj)
		z_mid = 3.0
		r_cone = z_mid * tan(φj)
		@test S.z_interval(geom, arb_ray(SA[0,0,z_mid], SA[1,0,0])) ≈ (-r_cone) .. r_cone

		# Horizontal ray above truncation: misses
		@test S.z_interval(geom, arb_ray(SA[0,0,6.0], SA[1,0,0])) |> isempty

		# Horizontal ray below truncation: misses
		@test S.z_interval(geom, arb_ray(SA[0,0,0.5], SA[1,0,0])) |> isempty
	end

	@testset "45° ray through Z-cone" begin
		z = 1.0 .. 5.0
		n̂_45 = normalize(SVector(1.0, 0.0, 1.0))

		# For φj < π/4: the 45° ray is outside the cone (tan(45°) = 1 > tan(φj))
		geom_narrow = S.Geometries.Conical(; rotation_local_to_lab=RotY(0.0), φj=0.4, z)
		@test S.z_interval(geom_narrow, arb_ray(SA[0,0,0], n̂_45)) |> isempty

		# For φj > π/4: the 45° ray is inside the cone
		geom_wide = S.Geometries.Conical(; rotation_local_to_lab=RotY(0.0), φj=1.0, z)
		@test S.z_interval(geom_wide, arb_ray(SA[0,0,0], n̂_45)) ≈ (1.0 * √2) .. (5.0 * √2)
	end

	@testset "Tilted cone with tilted ray: consistency with Z-ray equivalent" begin
		# A tilted cone seen by a Z-ray should give the same result
		# as a Z-cone seen by a tilted ray (after coordinate rotation).
		φj = 0.2
		z = 1.0 .. 5.0
		θ = 0.05  # tilt angle

		# Case 1: tilted cone, Z-ray from origin
		geom_tilted = S.Geometries.Conical(; rotation_local_to_lab=RotY(θ), φj, z)
		z_ray = S.RayZ(; x0=S.FourPosition(0.0, 0.0, 0.0, 0.0), k=1.0, nz=16)
		seg1 = S.z_interval(geom_tilted, z_ray)

		# Case 2: Z-cone, tilted ray from origin (same tilt angle)
		geom_z = S.Geometries.Conical(; rotation_local_to_lab=RotY(0.0), φj, z)
		n̂_tilted = SVector(sin(θ), 0.0, cos(θ))
		seg2 = S.z_interval(geom_z, arb_ray(SA[0,0,0], n̂_tilted))

		# Both should give the same interval width (same geometry, just rotated)
		@test S.width(seg1) ≈ S.width(seg2)
	end

	@testset "event_on_camera_ray with arbitrary Camera" begin
		cam = S.CameraOrtho(;
			rotation_local_to_lab=RotY(π/2),
			xys=[SVector(0.0, 0.0)], nz=8, ν=1.0, t=2.0,
		)
		r = SVector(3.0, 0.5, -0.25)
		x4 = S.event_on_camera_ray(cam, r)
		# s = dot(r - origin, n) = dot(r, x̂) = r.x = 3
		@test x4.t ≈ cam.t + 3.0
		@test @swiz(x4.xyz) ≈ r

		# camera_ray_anchor roundtrip
		x4_test = S.FourPosition(7.5, 3.0, -0.2, 1.1)
		x0 = S.camera_ray_anchor(cam, x4_test)
		# s = dot(r - origin, n) = r.x = 3.0
		# r_screen = origin + (r - origin) - s * n = r - 3*x̂ = (0, -0.2, 1.1)
		@test x0.x ≈ 0 atol=1e-14  # screen-plane x (along n̂) should be zero
		@test x0.y ≈ x4_test.y
		@test x0.z ≈ x4_test.z
		@test x0.t ≈ x4_test.t - 3.0
	end
end


@testitem "event_on_camera_ray matches RayZ convention" begin
	import Synchray as S
	
	cam = S.CameraOrtho(; xys=[SVector(0.0, 0.0)], nz=8, ν=1.0, t=2.0)
	r = SVector(0.5, -0.25, 3.0)
	x4 = S.event_on_camera_ray(cam, r)
	@test x4 == S.FourPosition(cam.t + r.z, r.x, r.y, r.z)
end


@testitem "lab <-> camera-ray anchor roundtrip" begin
	import Synchray as S
	using RectiGrids

	cam = S.CameraOrtho(; xys=grid(SVector, x=[0.0], y=[0.0]), nz=4, ν=1.0, t=0.0)
	x4 = S.FourPosition(7.5, -0.2, 1.1, 3.0)
	x0 = S.camera_ray_anchor(cam, x4)
	@test x0.z ≈ 0 atol=1e-14
	@test x0.x == x4.x
	@test x0.y == x4.y
	@test x0.t == x4.t - x4.z
end


@testitem "Conical z_interval at pc in cm: Float32 = Float64" begin
	import Synchray as S
	using LinearAlgebra, Random

	pc = 3.0856775814913673e18
	mkray(r0, n̂, FT) = let e1 = normalize(cross(abs(n̂[2]) < 0.9 ? SVector(0.0, 1.0, 0.0) : SVector(1.0, 0.0, 0.0), n̂))
		S.to_float_type(FT, S.Ray(S.FourPosition(0.0, r0...), S.photon_k(3e10, n̂), e1, cross(n̂, e1), 64))
	end
	# φj = 0.05, z ∈ [0.01, 30] pc: R(20 pc) = 20 pc·tan φj = 1.000834167510776 pc
	cone = S.Geometries.Conical(; rotation_local_to_lab=RotY(0.0), φj=0.05, z=0.01pc .. 30pc)
	@testset for FT in (Float64, Float32)
		g = S.to_float_type(FT, S.prepare_for_computations(cone))
		iv(r0, n̂) = S.z_interval(g, mkray(r0, n̂, FT))
		rtol = FT == Float32 ? 1e-6 : 1e-12
		# parallel to the axis at ρ = 0.5 pc: enters at z = ρ / tan φj
		@test iv(SVector(0.5pc, 0, 0), SVector(0.0, 0, 1)) ≈ 9.991665277447007pc .. 30pc rtol=rtol
		@test iv(SVector(0.5pc, 0, -50pc), SVector(0.0, 0, 1)) ≈ 59.991665277447007pc .. 80pc rtol=rtol
		# ρ = 2 pc needs z = 39.97 pc: miss
		@test isempty(iv(SVector(2pc, 0, 0), SVector(0.0, 0, 1)))
		# perpendicular at z = 20 pc, through the axis 40 pc ahead
		@test iv(SVector(-40pc, 0, 20pc), SVector(1.0, 0, 0)) ≈ 38.999165832489226pc .. 41.000834167510774pc rtol=rtol
		# the same 1.1 R off the axis: miss
		@test isempty(iv(SVector(-40pc, 1.1 * 1.000834167510776pc, 20pc), SVector(1.0, 0, 0)))
		# near-tangent, (1 − 10⁻⁴) R off the axis: half chord R·√(2·10⁻⁴ − 10⁻⁸) = 0.014153578681064694 pc; ill-conditioned
		# (input rounding 6e-8 → chord 3e-4 in Float32)
		seg = iv(SVector(-40pc, (1 - 1e-4) * 1.000834167510776pc, 20pc), SVector(1.0, 0, 0))
		@test width(seg) ≈ 2 * 0.014153578681064694pc rtol=(FT == Float32 ? 1e-3 : 1e-10)
		@test sum(endpoints(seg)) / 2 ≈ 40pc rtol=rtol
		# through the apex at 0.03 rad to the axis, anchored at the apex and 10 pc before it
		n̂ = SVector(sin(0.03), 0, cos(0.03))
		@test iv(SVector(0.0, 0, 0), n̂) ≈ 0.01pc / cos(0.03) .. 30pc / cos(0.03) rtol=rtol
		@test iv(-10pc * n̂, n̂) ≈ (10pc + 0.01pc / cos(0.03)) .. (10pc + 30pc / cos(0.03)) rtol=rtol
		@test (@inferred iv(SVector(0.5pc, 0, 0), SVector(0.0, 0, 1))) isa S.ClosedInterval{FT}
		# empty z range: nothing inside
		@test isempty(S.z_interval(S.to_float_type(FT, S.Geometries.Conical(; rotation_local_to_lab=RotY(0.0), φj=0.05, z=30pc .. 0.01pc)), mkray(SVector(0.0, 0, 0), SVector(0.0, 0, 1), FT)))
	end

	# tilted jet and counter-jet, random rays (incl. near the axis direction), Float32 and Float64 on the same inputs.
	# The ends are on the boundary to rounding of the distance along the ray; Float32 and Float64 ends then differ by
	# that over the sine of the angle ψ between the ray and the boundary (rays along the surface are ill-conditioned).
	# distance to the nearest boundary of g, and its unit normal: the lateral surface or a truncation plane
	boundary(g, p) = let axis = S.geometry_axis(g), z = dot(axis, p), ρ = norm(p - z * axis), zb = argmin(e -> abs(e - z), endpoints(g.z))
		lateral = (abs(ρ * cos(g.φj) - z * sin(g.φj)), normalize(z * axis - cos(g.φj)^2 * p))
		lateral[1] < abs(z - zb) ? lateral : (abs(z - zb), axis)
	end
	rng = Xoshiro(1)
	@testset for θ in (deg2rad(5), deg2rad(60), deg2rad(240))
		g64 = S.prepare_for_computations(S.Geometries.Conical(; rotation_local_to_lab=RotY(θ), φj=deg2rad(3), z=0.01pc .. 30pc))
		g32 = S.to_float_type(Float32, g64)
		axis = S.geometry_axis(g64)
		res = map(1:2000) do k
			n̂ = k ≤ 1000 ? normalize(randn(rng, SVector{3})) : normalize(axis + 0.08randn(rng, SVector{3}))
			r32 = mkray(30pc * rand(rng) * axis + 2pc * randn(rng, SVector{3}) - 50pc * n̂, n̂, Float32)
			r64 = S.to_float_type(Float64, r32)
			(; r64, a = S.z_interval(g64, r64), b = S.z_interval(g32, r32))
		end
		@test all(((; a, b),) -> isempty(a) == isempty(b) || max(width(a), width(b)) < 1e-3pc, res)
		@test 300 < count(((; a),) -> !isempty(a), res) < 1700
		ends = [(; r64, s64, s32) for (; r64, a, b) in res if !isempty(a) && !isempty(b) && width(a) > 1e-3pc for (s64, s32) in zip(endpoints(a), endpoints(b))]
		point(ray, s) = SVector(@swiz ray.x0.xyz) + s * S.direction3(ray)
		@test maximum(((; r64, s64),) -> first(boundary(g64, point(r64, s64))) / abs(s64), ends) < 10eps(Float64)
		@test maximum(((; r64, s32),) -> first(boundary(g64, point(r64, Float64(s32)))) / abs(s32), ends) < 10eps(Float32)
		@test maximum(ends) do (; r64, s64, s32)
			sinψ = abs(dot(last(boundary(g64, point(r64, s64))), S.direction3(r64)))
			abs(s32 - s64) * sinψ / abs(s64)
		end < 20eps(Float32)
	end
end


@testitem "Conical z_interval: rays through the apex, z range from 0" begin
	import Synchray as S
	using LinearAlgebra, Random

	pc = 3.0856775814913673e18
	mkray(r0, n̂, FT) = let e1 = normalize(cross(abs(n̂[2]) < 0.9 ? SVector(0.0, 1.0, 0.0) : SVector(1.0, 0.0, 0.0), n̂))
		S.to_float_type(FT, S.Ray(S.FourPosition(0.0, r0...), S.photon_k(3e10, n̂), e1, cross(n̂, e1), 64))
	end
	# a ray through the apex at less than φj to the axis is inside from z = 0 (the apex) to z = 30 pc
	@testset for FT in (Float64, Float32), θ in (0.0, 0.3, π - 0.3)
		g = S.to_float_type(FT, S.prepare_for_computations(S.Geometries.Conical(; rotation_local_to_lab=RotY(θ), φj=0.05, z=0.0 .. 30pc)))
		axis = RotY(θ) * SVector(0.0, 0, 1)
		iv(r0, n̂) = S.z_interval(g, mkray(r0, n̂, FT))
		# the rounded ray misses the apex by ~eps·|r0|: the apex end moves by that over sin(φj − ψ), ψ the angle to the axis
		rtol = FT == Float32 ? 3e-5 : 1e-12
		n̂ = RotY(θ) * SVector(sin(0.03), 0, cos(0.03))
		@test iv(zero(n̂), n̂) ≈ 0 .. 30pc / cos(0.03) atol=rtol * 30pc
		@test iv(-10pc * n̂, n̂) ≈ 10pc .. 10pc + 30pc / cos(0.03) rtol=rtol
		@test iv(-5pc * axis, axis) ≈ 5pc .. 35pc rtol=rtol
		# towards the apex: a_n < 0
		@test iv(40pc * n̂, -n̂) ≈ 40pc - 30pc / cos(0.03) .. 40pc rtol=rtol
		# random directions up to ψ = 0.04, anchored 50 pc before the apex
		rng = Xoshiro(3)
		rays = map(1:300) do _
			ψ, ϕ = 0.04 * sqrt(rand(rng)), 2π * rand(rng)
			dir = RotY(θ) * SVector(sin(ψ) * cos(ϕ), sin(ψ) * sin(ϕ), cos(ψ))
			(; iv = iv(-50pc * dir, dir), expected = 50pc .. 50pc + 30pc / cos(ψ))
		end
		@test all(r -> isapprox(r.iv, r.expected; rtol), rays)
	end
end


@testitem "Conical: blazar view (θ < φj), z range from 0" begin
	import Synchray as S
	using RectiGrids

	# reference: the region on a long fixed chord, vacuum wherever the geometry does not contain the point
	struct Gated{M} <: S.AbstractMedium
		obj::M
		L::Float64
	end
	S.z_interval(g::Gated, ray::S.Ray) = -g.L .. g.L
	S.is_inside(::Gated, x4) = true
	S.four_velocity(g::Gated, x4) = S.four_velocity(g.obj, x4)
	S.coefficients(K, g::Gated, x4, k′) = let p = S.medium_at(g.obj, x4)
		S.is_inside(g.obj, x4) ? S.coefficients(K, p, k′) : S._vacuum(K, p, k′)
	end

	# at rest, S = 1, α = 0.1: I = 1 − exp(−0.1·chord)
	region(θ) = S.EmissionRegion(; geometry = S.Geometries.Conical(; rotation_local_to_lab = RotY(θ), φj = 0.05, z = 0.0 .. 10.0),
		velocity = S.VelocitySpec(S.Directions.Axial(), S.beta, S.Profiles.Constant(0.0)),
		emission = S.FixedEmission(; S = 1.0, α = 0.1)) |> S.prepare_for_computations
	jet = region(0.02)
	both = S.CombinedMedium(region(0.02 + π), jet)
	xys = grid(SVector, range(-0.3..0.3, 7), range(-0.3..0.3, 7))
	cam = S.CameraOrtho(; xys, nz = 64, ν = 1.0, t = 0.0)
	@testset for FT in (Float64, Float32)
		img = S.render(S.to_float_type(FT, cam), S.to_float_type(FT, jet))
		img_both = S.render(S.to_float_type(FT, cam), S.to_float_type(FT, both))
		rtol = FT == Float32 ? 1e-5 : 1e-12
		# the centre ray passes through the apex, inside the cone over 10/cos θ, and the counter-jet over as much behind
		@test img[4, 4] ≈ 1 - exp(-0.1 * 10 / cos(0.02)) rtol=rtol
		@test img_both[4, 4] ≈ 1 - exp(-2 * 0.1 * 10 / cos(0.02)) rtol=rtol
		# every pixel: the brute-force reference, to its own boundary cells (0.002 long)
		camref = S.CameraOrtho(; xys, nz = 12_000, ν = 1.0, t = 0.0)
		ref = map(uv -> S.render(S.camera_ray(camref, uv), Gated(jet, 12.0)), xys)
		@test maximum(abs, img .- ref) < 1e-3 * maximum(ref)
	end
end
