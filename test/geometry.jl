@testitem "Conical geometry" begin
    import Synchray as S

	φj = 0.05
	z = 1.0 .. 5.0

	geom = Geometries.Conical(RotY(0.0), φj, z)
	@test S.geometry_axis(geom) ≈ SVector(0, 0, 1)
	
	x4_on_axis = S.FourPosition(0, 0, 0, 2.0)
	coords = S.natural_coords(geom, x4_on_axis)
	@test coords.z ≈ 2.0
	@test coords.ρ ≈ 0.0
	@test coords.η ≈ 0.0
	
	# Test Val(:z) optimization
	@test S.natural_coords(geom, x4_on_axis, Val(:z)) ≈ 2.0
	
	# Off-axis point
	x4_off = S.FourPosition(0, 0.1, 0, 2.0)
	coords_off = S.natural_coords(geom, x4_off)
	@test coords_off.z ≈ 2.0
	@test coords_off.ρ ≈ 0.1
	@test coords_off.η ≈ 0.1 / (2.0 * tan(φj))
	
	@test S.is_inside(geom, x4_on_axis)
	# Point outside s_range
	x4_out = S.FourPosition(0, 0, 0, 10.0)
	@test !S.is_inside(geom, x4_out)
	# Point outside cone but in s_range
	x4_wide = S.FourPosition(0, 1.0, 0, 2.0)
	@test !S.is_inside(geom, x4_wide)
	
	ray = S.RayZ(; x0=S.FourPosition(0, 0, 0, 0), k=2, nz=1024)
	@test S.z_interval(geom, ray) == z
	
	# prepare_for_computations caches trig and stores the rotation as a matrix
	geom_prepared = S.prepare_for_computations(geom)
	@test tan(geom_prepared.φj) ≈ tan(φj)
	@test cos(geom_prepared.φj) ≈ cos(φj)
	@test geom_prepared.rotation_local_to_lab isa S.RotMatrix3{Float64}
	@test S.geometry_axis(geom_prepared) == S.geometry_axis(geom)
	@test S.prepare_for_computations(geom_prepared) == geom_prepared

	geom_new = @set geom.rotation_local_to_lab = RotY(π/4)
	@test S.geometry_axis(geom_new) ≈ SVector(1, 0, 1) / √2
end

@testitem "Coordinate transformations" begin
    import Synchray as S

	geom = S.Geometries.Conical(; rotation_local_to_lab=RotY(π/4), φj=0.1, z=1.0 .. 5.0)
	r_lab = SVector(1.0, 2.0, 3.0)
	@test S.rotate_lab_to_local(geom, r_lab) ≈ SVector(1 - 3, 2√2, 1 + 3) / √2
	@test S.rotate_local_to_lab(geom, S.rotate_lab_to_local(geom, r_lab)) ≈ r_lab

	# composed rotation: local z is the axial component, roundtrip is exact
	geom_arb = Geometries.Conical(RotZ(0.7) * RotY(1.1) * RotX(-0.3), 0.1, 1.0 .. 5.0)
	r_arb = SVector(1.1, -0.3, 2.7)
	r_local_arb = S.rotate_lab_to_local(geom_arb, r_arb)
	@test S.rotate_local_to_lab(geom_arb, r_local_arb) ≈ r_arb
	@test r_local_arb[3] ≈ dot(r_arb, S.geometry_axis(geom_arb))

	# rotation columns are the local axes in lab coordinates
	@testset for θ in [0, 0.1, π/2, deg2rad(175)]
		# tilted by θ around lab-y
		ex, ey, ez = eachcol(S.rotation_local_to_lab(Geometries.Conical(RotY(θ), 0.1, 1.0 .. 5.0)))
		@test ez ≈ SVector(sin(θ), 0, cos(θ))
		@test ey ≈ SVector(0, 1, 0)
		@test ex ≈ SVector(cos(θ), 0, -sin(θ))

		# tilted by θ around lab-x, toward +y
		ex, ey, ez = eachcol(S.rotation_local_to_lab(Geometries.Conical(RotX(-θ), 0.1, 1.0 .. 5.0)))
		@test ez ≈ SVector(0, sin(θ), cos(θ))
		@test ex ≈ SVector(1, 0, 0)
		@test ey ≈ SVector(0, cos(θ), -sin(θ))
	end
end

@testitem "Visualization helpers" begin
    import Synchray as S
    using RectiGrids
	
	φj = 0.1
	geom = Geometries.Conical(RotY(0.2), φj, 1.0 .. 10.0)
	s_range = 0.0 .. 20.0

	ray = S.RayZ(; x0=S.FourPosition(0.0, 1.0, 0.0, 0.0), k=1.0, nz=16)
	pts = S.ray_in_local_coords(ray, geom; s_range)

	@test length(pts) == 2
	@test all(p -> p isa SVector{3}, pts)
	# Line should have different s values at endpoints (s is z-component in local frame)
	@test pts[1][3] != pts[2][3]

	cam = S.CameraOrtho(; xys=grid(SVector, x=range(-1.0, 1.0, 8), y=range(-1.0, 1.0, 8)), nz=16, ν=1.0, t=0.0)
	corners = S.camera_fov_in_local_coords(cam, geom; s_range)
	
	@test length(corners) == 4
	@test all(c -> c isa SVector{3}, corners)
	# Corners should form a quadrilateral (not all same point)
	@test !allequal(corners)
end

@testitem "Arbitrary-angle Ray and Camera basics" begin
	import Synchray as S

	x0 = S.FourPosition(0.0, 0.0, 0.0, 0.0)
	k = S.photon_k(2.0, SVector(0.0, 0.0, 1.0))

	# GPU compatibility: Ray must be isbits
	ray = S.Ray(x0, k, SVector(1.0, 0.0, 0.0), SVector(0.0, 1.0, 0.0), 64)
	@test isbits(ray)

	rayz = S.RayZ(x0, k, 64)
	@test rayz isa S.Ray
	@test isbits(rayz)

	@test S.direction3(ray) ≈ SVector(0.0, 0.0, 1.0)

	# Arbitrary direction
	n̂ = normalize(SVector(1.0, 0.0, 1.0))
	k_arb = S.photon_k(2.0, n̂)
	e1 = normalize(cross(SVector(0.0, 1.0, 0.0), n̂))
	e2 = cross(n̂, e1)
	ray_arb = S.Ray(x0, k_arb, e1, e2, 64)
	@test isbits(ray_arb)
	@test S.direction3(ray_arb) ≈ n̂
	@test S.frequency(ray_arb) ≈ 2.0

	# Camera frame: columns of the rotation are (e1, e2, photon direction)
	uv = SVector(0.3, -0.2)
	origin = SVector(0.5, -0.25, 1.0)
	@testset for (R, n, e1, e2) in [
		(RotY(π/4), SVector(1, 0, 1) / √2, SVector(1, 0, -1) / √2, SVector(0, 1, 0)),
		(RotY(π/4) * RotZ(π/2), SVector(1, 0, 1) / √2, SVector(0, 1, 0), SVector(-1, 0, 1) / √2),
		(RotX(π/2), SVector(0, -1, 0), SVector(1, 0, 0), SVector(0, 0, 1)),
	]
		cam = S.CameraOrtho(; rotation_local_to_lab=R, origin, xys=[SVector(0.0, 0.0)], nz=64, ν=2.0, t=0.5)
		@test S.photon_direction(cam) ≈ n
		ray_cam = S.camera_ray(cam, uv)
		@test @swiz(ray_cam.x0.xyz) ≈ origin + uv[1] * e1 + uv[2] * e2
		@test ray_cam.x0.t == 0.5
		@test S.direction3(ray_cam) ≈ n
		@test ray_cam.e1 ≈ e1
		@test ray_cam.e2 ≈ e2
		@test S.frequency(ray_cam) == 2.0
	end

	cam = S.CameraOrtho(; rotation_local_to_lab=RotY(π/4), xys=[SVector(0.0, 0.0)], nz=64, ν=2.0, t=0.0)
	ray_cam = S.camera_ray(cam, uv)
	expected_anchor = SVector(0.3, -0.2 * √2, -0.3) / √2

	u_rest = S.FourVelocity(1.0, 0.0, 0.0, 0.0)
	sphere_ortho = S.UniformSphere(;
		center=S.FourPosition(0.0, (expected_anchor + 5 * S.direction3(ray_cam))...),
		radius=0.5,
		u0=u_rest,
		jν=1.0,
		αν=0.0,
	)
	cam_ortho_single = S.CameraOrtho(;
		rotation_local_to_lab=RotY(π/4),
		xys=[uv],
		nz=64, ν=2.0, t=0.0,
	)
	@test only(S.render(cam_ortho_single, sphere_ortho)) ≈ S.render(ray_cam, sphere_ortho)

	cam_p = S.CameraPerspective(;
		rotation_local_to_lab=RotY(π/4),
		origin=SVector(0.5, -0.25, 1.0),
		xys=[SVector(0.0, 0.0)],
		nz=64, ν=2.0, t=0.0,
	)
	uv_p = SVector(0.2, -0.1)
	ray_p = S.camera_ray(cam_p, uv_p)
	@test S.SVector(ray_p.x0.x, ray_p.x0.y, ray_p.x0.z) ≈ cam_p.origin
	@test ray_p.x0.t ≈ cam_p.t
	@test S.frequency(ray_p) ≈ cam_p.ν
	# pinhole inversion: pixel (u, v) receives the photon traveling along camera-frame (−u, −v, 1)
	@test S.direction3(ray_p) ≈ SVector(0.8 / √2, 0.1, 1.2 / √2) / √1.05

	sphere_p = S.UniformSphere(;
		center=S.FourPosition(0.0, (cam_p.origin + 5 * S.direction3(ray_p))...),
		radius=0.5,
		u0=u_rest,
		jν=1.0,
		αν=0.0,
	)
	cam_p_single = S.CameraPerspective(;
		rotation_local_to_lab=RotY(π/4),
		origin=SVector(0.5, -0.25, 1.0),
		xys=[uv_p],
		nz=64, ν=2.0, t=0.0,
	)
	@test only(S.render(cam_p_single, sphere_p)) ≈ S.render(ray_p, sphere_p)
end

@testitem "Ellipsoid geometry" begin
	import Synchray as S
	using Random

	u0 = S.FourVelocity(1.0, 0.0, 0.0, 0.0)  # stationary
	wl = S.Geometries.InertialWorldline(S.FourPosition(0.0, 0.0, 0.0, 0.0), u0)
	sizes = SVector(1.0, 1.0, 1.0)
	geom = S.Geometries.Ellipsoid(wl, sizes)

	@test S.four_velocity(geom, S.FourPosition(0,0,0,0)) === u0

	@test S.prepare_for_computations(geom) === geom

	# z_interval: ray through center of stationary unit sphere
	ray_center = S.RayZ(; x0=S.FourPosition(0.0, 0.0, 0.0, 0.0), k=1.0, nz=64)
	zi = S.z_interval(geom, ray_center)
	@test leftendpoint(zi) ≈ -1.0
	@test rightendpoint(zi) ≈ 1.0

	# z_interval: non-spherical sizes — z semi-axis = 2
	geom_elong = S.Geometries.Ellipsoid(wl, SVector(1.0, 1.0, 2.0))
	zi_elong = S.z_interval(geom_elong, ray_center)
	@test leftendpoint(zi_elong) ≈ -2.0
	@test rightendpoint(zi_elong) ≈ 2.0

	# z_interval: ray that misses
	ray_miss = S.RayZ(; x0=S.FourPosition(0.0, 5.0, 0.0, 0.0), k=1.0, nz=64)
	zi_miss = S.z_interval(geom, ray_miss)
	@test isempty(zi_miss)

	# z_interval: moving ellipsoid — shifted center
	wl_shifted = S.Geometries.InertialWorldline(S.FourPosition(0.0, 0.0, 0.0, 3.0), u0)
	geom_shifted = S.Geometries.Ellipsoid(wl_shifted, sizes)
	ray_at_shifted = S.RayZ(; x0=S.FourPosition(0.0, 0.0, 0.0, 0.0), k=1.0, nz=64)
	zi_shifted = S.z_interval(geom_shifted, ray_at_shifted)
	@test leftendpoint(zi_shifted) ≈ 2.0
	@test rightendpoint(zi_shifted) ≈ 4.0

	# z_interval: moving ellipsoid with nonzero velocity
	β = SVector(0.0, 0.0, 0.5)
	u_moving = S.FourVelocity(β)
	wl_moving = S.Geometries.InertialWorldline(S.FourPosition(0.0, 0.0, 0.0, 0.0), u_moving)
	geom_moving = S.Geometries.Ellipsoid(wl_moving, sizes)
	# photon z = t = s meets the sphere contracted to 1/γ: |s − βs| ≤ √0.75
	@test S.z_interval(geom_moving, ray_center) ≈ -√3 .. √3
	@test S.four_velocity(geom_moving, S.FourPosition(0,0,0,0)) === u_moving

	# is_inside at rest, semi-axes (1, 2, 3): just inside and just outside each axis, at any time
	geom_123 = S.Geometries.Ellipsoid(wl, SVector(1.0, 2.0, 3.0))
	@testset for t in (0.0, 5.0), (x, y, z, inside) in [
			(0.99, 0, 0, true), (1.01, 0, 0, false),
			(0, -1.98, 0, true), (0, -2.02, 0, false),
			(0, 0, 2.97, true), (0, 0, 3.03, false),
			(0.5, 1.0, 1.5, true), (0.6, 1.2, 1.8, false)]
		@test S.is_inside(geom_123, S.FourPosition(t, x, y, z)) == inside
	end

	# is_inside moving along z with γ = 2: z semi-axis 3 contracted to 1.5 about z = βt, transverse axes unchanged
	geom_123_moving = S.Geometries.Ellipsoid(S.Geometries.InertialWorldline(S.FourPosition(0.0, 0.0, 0.0, 0.0), S.FourVelocity(SVector(0.0, 0.0, √3/2))), SVector(1.0, 2.0, 3.0))
	@testset for t in (0.0, 4.0), (x, y, dz, inside) in [
			(0, 0, 1.49, true), (0, 0, 1.51, false),
			(0, 0, -1.49, true), (0, 0, -1.51, false),
			(0.99, 0, 0, true), (1.01, 0, 0, false),
			(0, 1.98, 0, true), (0, 2.02, 0, false)]
		@test S.is_inside(geom_123_moving, S.FourPosition(t, x, y, √3/2 * t + dz)) == inside
	end

	# equal semi-axes: the same set as Ball
	rng = Xoshiro(1)
	ball_moving = S.Geometries.Ball(S.Geometries.InertialWorldline(S.FourPosition(1.0, 0.5, -0.5, 0.0), S.FourVelocity(SVector(0.3, -0.4, 0.6))), 2.0)
	ell_moving = S.Geometries.Ellipsoid(ball_moving.center, SVector(2.0, 2.0, 2.0))
	events = map(_ -> S.FourPosition(4 * rand(rng), (6 .* rand(rng, SVector{3}) .- 3)...), 1:1000)
	@test map(x4 -> S.is_inside(ell_moving, x4), events) == map(x4 -> S.is_inside(ball_moving, x4), events)

	@test @inferred(S.is_inside(S.to_float_type(Float32, geom_123_moving), S.FourPosition(0f0, 0f0, 0f0, 1.4f0)))
end

@testitem "Ball geometry" begin
	import Synchray as S

	u0 = S.FourVelocity(1.0, 0.0, 0.0, 0.0)  # stationary
	wl = S.Geometries.InertialWorldline(S.FourPosition(0.0, 0.0, 0.0, 0.0), u0)
	geom = S.Geometries.Ball(wl, 1.0)

	@test S.four_velocity(geom, S.FourPosition(0,0,0,0)) === u0

	@test S.prepare_for_computations(geom) === geom

	# Point containment must use distance from the simultaneous center event.
	# A resting ball stays the same size at every time, regardless of which
	# reference event on its worldline is stored in x0.
	x_out = S.FourPosition(20.0, 2.0, 0.0, 0.0)
	@test !S.is_inside(geom, x_out)
	geom_later_origin = S.Geometries.Ball(
		S.Geometries.InertialWorldline(S.FourPosition(10.0, 0.0, 0.0, 0.0), u0), 1.0)
	x_out_earlier = S.FourPosition(0.0, 2.0, 0.0, 0.0)
	@test S.is_inside(geom_later_origin, x_out_earlier) == S.is_inside(geom, x_out_earlier)
	@test S.is_inside(geom, S.FourPosition(20.0, 0.5, 0.0, 0.0))

	# z_interval: ray through center of stationary unit ball
	ray_center = S.RayZ(; x0=S.FourPosition(0.0, 0.0, 0.0, 0.0), k=1.0, nz=64)
	zi = S.z_interval(geom, ray_center)
	@test leftendpoint(zi) ≈ -1.0
	@test rightendpoint(zi) ≈ 1.0

	# z_interval: ray that misses
	ray_miss = S.RayZ(; x0=S.FourPosition(0.0, 5.0, 0.0, 0.0), k=1.0, nz=64)
	zi_miss = S.z_interval(geom, ray_miss)
	@test isempty(zi_miss)

	# z_interval: shifted center
	wl_shifted = S.Geometries.InertialWorldline(S.FourPosition(0.0, 0.0, 0.0, 3.0), u0)
	geom_shifted = S.Geometries.Ball(wl_shifted, 1.0)
	ray_at_shifted = S.RayZ(; x0=S.FourPosition(0.0, 0.0, 0.0, 0.0), k=1.0, nz=64)
	zi_shifted = S.z_interval(geom_shifted, ray_at_shifted)
	@test leftendpoint(zi_shifted) ≈ 2.0
	@test rightendpoint(zi_shifted) ≈ 4.0

	# z_interval: moving ball with nonzero velocity
	β = SVector(0.0, 0.0, 0.5)
	u_moving = S.FourVelocity(β)
	wl_moving = S.Geometries.InertialWorldline(S.FourPosition(0.0, 0.0, 0.0, 0.0), u_moving)
	geom_moving = S.Geometries.Ball(wl_moving, 1.0)
	zi_moving = S.z_interval(geom_moving, ray_center)
	@test !isempty(zi_moving)
	@test S.four_velocity(geom_moving, S.FourPosition(0,0,0,0)) === u_moving

	# At proper-time offset 2, the center is at (2uᵗ, 0, 0, 2uᶻ).
	# Transverse x=2 is outside a unit ball; x=0.5 is inside.
	x_center_t2 = S.FourPosition(2u_moving.t, 0.0, 0.0, 2u_moving.z)
	@test !S.is_inside(geom_moving, x_center_t2 + S.FourPosition(0.0, 2.0, 0.0, 0.0))
	@test S.is_inside(geom_moving, x_center_t2 + S.FourPosition(0.0, 0.5, 0.0, 0.0))

	# A ray that never intersects the worldtube cannot contain an inside event.
	ray_outside = S.RayZ(; x0=S.FourPosition(0.0, 2.0, 0.0, 0.0), k=1.0, nz=64)
	@test isempty(S.z_interval(geom, ray_outside))
	@test !S.is_inside(geom, ray_outside.x0 + 2.0 * S.direction4(ray_outside))

	# Ball matches Ellipsoid with equal sizes
	sizes = SVector(1.0, 1.0, 1.0)
	geom_ellipsoid = S.Geometries.Ellipsoid(wl, sizes)
	@test S.z_interval(geom, ray_center) ≈ S.z_interval(geom_ellipsoid, ray_center)
	@test S.z_interval(geom, ray_miss) == S.z_interval(geom_ellipsoid, ray_miss)  # both empty

	geom_ellipsoid_moving = S.Geometries.Ellipsoid(wl_moving, sizes)
	zi_ball = S.z_interval(geom_moving, ray_center)
	zi_ell = S.z_interval(geom_ellipsoid_moving, ray_center)
	@test leftendpoint(zi_ball) ≈ leftendpoint(zi_ell)
	@test rightendpoint(zi_ball) ≈ rightendpoint(zi_ell)
end

@testitem "Ball{StationaryAtOrigin} geometry" begin
	import Synchray as S

	geom = S.Geometries.Ball(S.Geometries.StationaryAtOrigin(), 1.0)

	@test S.is_time_independent(geom) === true

	# +ẑ by convention (no `axis` field)
	@test S.geometry_axis(geom) ≈ SVector(0, 0, 1)
	# Float32 size → Float32 axis (kernel type-stability)
	geom_f32 = S.Geometries.Ball(S.Geometries.StationaryAtOrigin(), 1f0)
	@test eltype(S.geometry_axis(geom_f32)) === Float32

	# 4-velocity is rest-in-lab; eltype derives from x4
	x4_f64 = S.FourPosition(0.0, 0.0, 0.0, 0.0)
	x4_f32 = S.FourPosition(0f0, 0f0, 0f0, 0f0)
	@test S.four_velocity(geom, x4_f64) === S.FourVelocity(1.0, 0.0, 0.0, 0.0)
	@test S.four_velocity(geom, x4_f32) === S.FourVelocity(1f0, 0f0, 0f0, 0f0)

	# spatial-only containment (t component ignored); boundary is inclusive
	R = 2.5
	geom_R = S.Geometries.Ball(S.Geometries.StationaryAtOrigin(), R)
	@test  S.is_inside(geom_R, S.FourPosition(99.0, 1.0, 0.0, 0.0))   # |x|=1 inside
	@test !S.is_inside(geom_R, S.FourPosition(99.0, 3.0, 0.0, 0.0))   # |x|=3 outside
	@test  S.is_inside(geom_R, S.FourPosition( 0.0, 0.0, 0.0, R))     # boundary ≤

	# ray through centre of unit ball
	ray_center = S.RayZ(; x0=S.FourPosition(0.0, 0.0, 0.0, 0.0), k=1.0, nz=64)
	zi = S.z_interval(geom, ray_center)
	@test leftendpoint(zi)  ≈ -1.0
	@test rightendpoint(zi) ≈  1.0

	# ray that misses
	ray_miss = S.RayZ(; x0=S.FourPosition(0.0, 5.0, 0.0, 0.0), k=1.0, nz=64)
	@test isempty(S.z_interval(geom, ray_miss))

	# Euclidean fast path agrees with Minkowski general path on a stationary worldline
	u0 = S.FourVelocity(1.0, 0.0, 0.0, 0.0)
	wl_rest = S.Geometries.InertialWorldline(S.FourPosition(0.0, 0.0, 0.0, 0.0), u0)
	geom_via_wl = S.Geometries.Ball(wl_rest, 1.0)
	ray_offset = S.RayZ(; x0=S.FourPosition(0.0, 0.5, 0.0, 0.0), k=1.0, nz=64)
	for ray in (ray_center, ray_offset)
		zi_static = S.z_interval(geom,        ray)
		zi_wl     = S.z_interval(geom_via_wl, ray)
		@test leftendpoint(zi_static)  ≈ leftendpoint(zi_wl)
		@test rightendpoint(zi_static) ≈ rightendpoint(zi_wl)
	end

	# spherical (r, θ); nonzero t confirms spatial-only semantics
	nc_pole_n = S.natural_coords(geom, S.FourPosition(42.0, 0.0, 0.0, 1.0))   # +z pole
	@test nc_pole_n.r ≈ 1.0
	@test nc_pole_n.θ ≈ 0.0

	nc_pole_s = S.natural_coords(geom, S.FourPosition(42.0, 0.0, 0.0, -1.0))  # -z pole
	@test nc_pole_s.r ≈ 1.0
	@test nc_pole_s.θ ≈ π

	nc_equator = S.natural_coords(geom, S.FourPosition(42.0, 1.0, 0.0, 0.0))  # +x equator
	@test nc_equator.r ≈ 1.0
	@test nc_equator.θ ≈ π/2

	# at the origin, atan2 returns 0 (acos(z/r) would NaN here)
	nc_origin = S.natural_coords(geom, S.FourPosition(0.0, 0.0, 0.0, 0.0))
	@test nc_origin.r == 0.0
	@test nc_origin.θ == 0.0

	# HelicalAT(π/2) is purely toroidal: e_phi = ẑ × x̂ = ŷ at (1, 0, 1)
	h_tor = S.Directions.HelicalAT(π/2) |> S.prepare_for_computations
	fd = S.field_direction(h_tor, geom, S.FourPosition(0.0, 1.0, 0.0, 1.0))
	@test fd ≈ SVector(0, 1, 0)
end

@testitem "PowerLawDisk is_inside" begin
	import Synchray as S

	disk = S.Geometries.PowerLawDisk(r_range=3.0..20.0, h_ref=1.0, r_ref=10.0, a=0.5)
	# h(r) = 1.0 * (r/10)^0.5

	# At r=10: h=1.0
	@test S.is_inside(disk, S.FourPosition(0.0, 10.0, 0.0, 0.0))      # z=0 < h=1
	@test S.is_inside(disk, S.FourPosition(0.0, 10.0, 0.0, 0.9))      # z=0.9 < h=1
	@test !S.is_inside(disk, S.FourPosition(0.0, 10.0, 0.0, 1.1))     # z=1.1 > h=1

	# At r=4: h = 1.0 * (4/10)^0.5 ≈ 0.632
	@test S.is_inside(disk, S.FourPosition(0.0, 4.0, 0.0, 0.0))
	@test !S.is_inside(disk, S.FourPosition(0.0, 4.0, 0.0, 0.7))

	# Outside r_range
	@test !S.is_inside(disk, S.FourPosition(0.0, 2.0, 0.0, 0.0))
	@test !S.is_inside(disk, S.FourPosition(0.0, 25.0, 0.0, 0.0))

	# Constant thickness (a=0)
	slab = S.Geometries.PowerLawDisk(r_range=5.0..15.0, h_ref=2.0, r_ref=10.0, a=0)
	@test S.is_inside(slab, S.FourPosition(0.0, 10.0, 0.0, 1.9))
	@test !S.is_inside(slab, S.FourPosition(0.0, 10.0, 0.0, 2.1))
	# a=0: h(r) = 2.0 for all r in range
	@test S.is_inside(slab, S.FourPosition(0.0, 7.0, 0.0, 1.9))
end

@testitem "SlowLight/FastLight basics" begin
	import Synchray as S
	using Accessors
	using RectiGrids

	x0 = S.FourPosition(0.0, 0.0, 0.0, 0.0)

	# isbits (GPU-safe)
	@test isbits(S.SlowLight())
	@test isbits(S.FastLight())
	ray_slow = S.RayZ(; x0, k=2.0, nz=64)
	ray_fast = S.RayZ(; x0, k=2.0, nz=64, light=S.FastLight())
	@test isbits(ray_slow)
	@test isbits(ray_fast)

	# Constructors default to SlowLight
	@test ray_slow.light === S.SlowLight()
	@test S.CameraOrtho(; xys=grid(SVector, x=[0.0], y=[0.0]), nz=4, ν=1.0, t=0.0).light === S.SlowLight()
	@test S.CameraOrtho(; rotation_local_to_lab=RotY(π/4), xys=[SVector(0.0, 0.0)], nz=4, ν=1.0, t=0.0).light === S.SlowLight()
	k = S.photon_k(2.0, SVector(0.0, 0.0, 1.0))
	@test S.Ray(x0, k, SVector(1.0, 0.0, 0.0), SVector(0.0, 1.0, 0.0), 64).light === S.SlowLight()

	# direction4(ray): Z-ray
	d_slow = S.direction4(ray_slow)
	d_fast = S.direction4(ray_fast)
	@test d_slow.t == 1.0
	@test d_fast.t == 0.0
	@test SVector(d_slow.x, d_slow.y, d_slow.z) ≈ S.direction3(ray_slow)
	@test SVector(d_fast.x, d_fast.y, d_fast.z) ≈ S.direction3(ray_fast)

	# direction4(ray): arbitrary directions
	@testset for n̂ in [normalize(SVector(1.0, 0.0, 0.0)),
	                    normalize(SVector(1.0, 1.0, 1.0)),
	                    normalize(SVector(-0.3, 0.7, 0.5))]
		k_arb = S.photon_k(2.0, n̂)
		up = abs(dot(SVector(0.0, 1.0, 0.0), n̂)) < 0.9 ? SVector(0.0, 1.0, 0.0) : SVector(1.0, 0.0, 0.0)
		e1 = normalize(cross(up, n̂))
		e2 = cross(n̂, e1)
		r_slow = S.Ray(x0, k_arb, e1, e2, 64, S.SlowLight())
		r_fast = S.Ray(x0, k_arb, e1, e2, 64, S.FastLight())
		@test S.direction4(r_slow).t == 1.0
		@test S.direction4(r_fast).t == 0.0
		@test SVector(S.direction4(r_slow).x, S.direction4(r_slow).y, S.direction4(r_slow).z) ≈ n̂
		@test SVector(S.direction4(r_fast).x, S.direction4(r_fast).y, S.direction4(r_fast).z) ≈ n̂
	end

	# camera rotations and their photon directions
	cam_rotations = [
		(RotY(0.0), SVector(0.0, 0.0, 1.0)),
		(RotY(π/2), SVector(1.0, 0.0, 0.0)),
		(RotZ(π/4) * RotY(acos(1/√3)), SVector(1.0, 1.0, 1.0) / √3),
		(RotZ(2.0) * RotY(0.9) * RotZ(-0.4), SVector(sin(0.9) * cos(2.0), sin(0.9) * sin(2.0), cos(0.9))),
	]

	# event_on_camera_ray: exact formulas for both modes
	t_obs = 2.5
	r = SVector(3.0, 0.5, -0.25)
	@testset for (R, n̂) in cam_rotations
		cam_slow = S.CameraOrtho(; rotation_local_to_lab=R, xys=[SVector(0.0, 0.0)], nz=4, ν=1.0, t=t_obs)
		cam_fast = S.CameraOrtho(; rotation_local_to_lab=R, xys=[SVector(0.0, 0.0)], nz=4, ν=1.0, t=t_obs, light=S.FastLight())
		@test S.photon_direction(cam_slow) ≈ n̂

		s = dot(r, n̂)

		x4_slow = S.event_on_camera_ray(cam_slow, r)
		x4_fast = S.event_on_camera_ray(cam_fast, r)

		# SlowLight: t = t_obs + depth
		@test x4_slow.t ≈ t_obs + s
		# FastLight: t = t_obs
		@test x4_fast.t ≈ t_obs
		# Both: same spatial coordinates
		@test SVector(x4_slow.x, x4_slow.y, x4_slow.z) ≈ r
		@test SVector(x4_fast.x, x4_fast.y, x4_fast.z) ≈ r
	end

	# camera_ray_anchor: exact formulas for both modes
	x4 = S.FourPosition(7.5, -0.2, 1.1, 3.0)
	@testset for (R, n̂) in cam_rotations
		cam_slow = S.CameraOrtho(; rotation_local_to_lab=R, xys=[SVector(0.0, 0.0)], nz=4, ν=1.0, t=t_obs)
		cam_fast = S.CameraOrtho(; rotation_local_to_lab=R, xys=[SVector(0.0, 0.0)], nz=4, ν=1.0, t=t_obs, light=S.FastLight())

		r_lab = SVector(x4.x, x4.y, x4.z)
		s = dot(r_lab, n̂)
		r_screen = r_lab - s * n̂

		anchor_slow = S.camera_ray_anchor(cam_slow, x4)
		anchor_fast = S.camera_ray_anchor(cam_fast, x4)

		# SlowLight: t_cam = t - depth
		@test anchor_slow.t ≈ x4.t - s
		# FastLight: t_cam = t
		@test anchor_fast.t ≈ x4.t
		# Both: same screen projection
		@test SVector(anchor_slow.x, anchor_slow.y, anchor_slow.z) ≈ r_screen
		@test SVector(anchor_fast.x, anchor_fast.y, anchor_fast.z) ≈ r_screen

		# Roundtrip: camera_ray_anchor(event_on_camera_ray(r)).t ≈ t_obs
		@test S.camera_ray_anchor(cam_slow, S.event_on_camera_ray(cam_slow, r_lab)).t ≈ t_obs
		@test S.camera_ray_anchor(cam_fast, S.event_on_camera_ray(cam_fast, r_lab)).t ≈ t_obs
	end
end

@testitem "image_coordinates" begin
	import Synchray as S

	# --- CameraOrtho: roundtrip with camera_ray ---
	# For arbitrary-angle ortho camera, image_coordinates should invert camera_ray's anchor offset
	cam_rotations = [RotY(0.0), RotY(π/4), RotZ(2.0) * RotY(0.9) * RotZ(-0.4)]
	@testset for R in cam_rotations
		cam = S.CameraOrtho(; rotation_local_to_lab=R, origin=SVector(0.5, -0.25, 1.0), xys=[SVector(0.0, 0.0)], nz=4, ν=1.0, t=0.0)

		uv = SVector(0.7, -0.4)
		ray = S.camera_ray(cam, uv)
		r_anchor = SVector(ray.x0.x, ray.x0.y, ray.x0.z)
		@test S.image_coordinates(cam, r_anchor) ≈ uv

		# Point displaced along the ray from the anchor should project to the same uv (ortho: depth is ignored)
		r_deep = r_anchor + 5.3 * S.direction3(ray)
		@test S.image_coordinates(cam, r_deep) ≈ uv
	end

	# --- CameraOrtho: explicit decomposition for the identity rotation ---
	cam_z = S.CameraOrtho(; xys=[SVector(0.0, 0.0)], nz=4, ν=1.0, t=0.0)
	r = SVector(1.5, -2.3, 7.0)
	uv = S.image_coordinates(cam_z, r)
	# identity rotation: e1=x̂, e2=ŷ, photon direction ẑ, origin=0 — so image_coordinates is just (x, y)
	@test uv ≈ SVector(r[1], r[2])

	# --- CameraPerspective: roundtrip with camera_ray ---
	# A point along the ray from camera_ray(cam, uv) should project back to uv
	@testset for R in cam_rotations
		cam_p = S.CameraPerspective(; rotation_local_to_lab=R, origin=SVector(0.5, -0.25, 1.0), xys=[SVector(0.0, 0.0)], nz=4, ν=1.0, t=0.0)

		uv = SVector(0.3, -0.15)
		ray = S.camera_ray(cam_p, uv)
		dir = S.direction3(ray)
		# Take a point at distance 10 along the ray
		r_far = cam_p.origin + 10.0 * dir
		@test S.image_coordinates(cam_p, r_far) ≈ uv
		# Different distance, same projected uv
		r_near = cam_p.origin + 2.0 * dir
		@test S.image_coordinates(cam_p, r_near) ≈ uv
	end

	# --- CameraPerspective: known tangent values ---
	# On-axis point should give (0, 0)
	cam_p0 = S.CameraPerspective(; origin=SVector(0.0, 0.0, 0.0),
		xys=[SVector(0.0, 0.0)], nz=4, ν=1.0, t=0.0)
	@test S.image_coordinates(cam_p0, SVector(0.0, 0.0, 5.0)) ≈ SVector(0.0, 0.0) atol=1e-14
	# Point at 45° in e1 direction: pinhole inversion gives uv[1] ≈ -1
	@test S.image_coordinates(cam_p0, SVector(5.0, 0.0, 5.0)) ≈ SVector(-1.0, 0.0) atol=1e-12

	# --- FourPosition overload: ignores time ---
	cam = S.CameraOrtho(; rotation_local_to_lab=RotZ(2.0) * RotY(0.9), xys=[SVector(0.0, 0.0)], nz=4, ν=1.0, t=0.0)
	r3 = SVector(1.0, -0.5, 2.0)
	x4 = S.FourPosition(999.0, r3...)
	@test S.image_coordinates(cam, x4) ≈ S.image_coordinates(cam, r3)
end
