@testitem "Parabolic geometry: natural_coords and is_inside" begin
	import Synchray as S

	# Canonical test geometry: R(z) = sqrt(z)
	# R(1)=1, R(4)=2, R(9)=3, R(25)=5, R(100)=10
	rotation_local_to_lab = RotY(0.0)
	geom = S.Geometries.Parabolic(; rotation_local_to_lab, R_ref=1.0, z_ref=1.0, a=0.5, z=1.0..100.0)

	@test S.geometry_axis(geom) ≈ SVector(0, 0, 1)

	@testset "natural_coords hardcoded" begin
		# On axis at z=4
		c = S.natural_coords(geom, S.FourPosition(0, 0, 0, 4))
		@test c.z ≈ 4.0
		@test c.ρ ≈ 0.0
		@test c.η ≈ 0.0

		# Off-axis at z=4, ρ=1 → η = 1/R(4) = 1/2
		c = S.natural_coords(geom, S.FourPosition(0, 1, 0, 4))
		@test c.z ≈ 4.0
		@test c.ρ ≈ 1.0
		@test c.η ≈ 0.5

		# Boundary at z=4, ρ=2 → η = 2/R(4) = 1
		c = S.natural_coords(geom, S.FourPosition(0, 2, 0, 4))
		@test c.z ≈ 4.0
		@test c.ρ ≈ 2.0
		@test c.η ≈ 1.0

		# Outside at z=4, ρ=3 → η = 3/2
		c = S.natural_coords(geom, S.FourPosition(0, 3, 0, 4))
		@test c.z ≈ 4.0
		@test c.ρ ≈ 3.0
		@test c.η ≈ 1.5

		# At z=25, ρ=3 → η = 3/R(25) = 3/5
		c = S.natural_coords(geom, S.FourPosition(0, 3, 0, 25))
		@test c.z ≈ 25.0
		@test c.ρ ≈ 3.0
		@test c.η ≈ 0.6

		# Val(:z) fast path
		@test S.natural_coords(geom, S.FourPosition(0, 1, 0, 4), Val(:z)) ≈ 4.0
	end

	@testset "is_inside hardcoded" begin
		@test S.is_inside(geom, S.FourPosition(0, 0, 0, 4)) == true    # on axis, in range
		@test S.is_inside(geom, S.FourPosition(0, 1, 0, 4)) == true    # ρ=1 < R(4)=2
		@test S.is_inside(geom, S.FourPosition(0, 2, 0, 4)) == true    # boundary
		@test S.is_inside(geom, S.FourPosition(0, 3, 0, 4)) == false   # ρ=3 > R(4)=2
		@test S.is_inside(geom, S.FourPosition(0, 0, 0, 0.5)) == false # z outside range
		@test S.is_inside(geom, S.FourPosition(0, 0, 0, 101)) == false # z outside range
	end

	@testset "η changes with z (unlike cylinder)" begin
		# Same ρ, different z → different η (because R(z) changes)
		c1 = S.natural_coords(geom, S.FourPosition(0, 1, 0, 4))
		c2 = S.natural_coords(geom, S.FourPosition(0, 1, 0, 25))
		@test c1.η ≈ 0.5   # 1/R(4) = 1/2
		@test c2.η ≈ 0.2   # 1/R(25) = 1/5
		@test c1.η != c2.η
	end
end


@testitem "Parabolic geometry: z_interval" begin
	import Synchray as S

	ray_at(x, y; ν=1.0) = S.RayZ(; x0=S.FourPosition(0.0, x, y, 0.0), k=ν, nz=16)

	# Helper for arbitrary-direction rays
	function arb_ray(r0, n̂; ν=1.0, nz=16)
		n̂ = normalize(n̂)
		up = abs(dot(SVector(0.0, 1.0, 0.0), n̂)) < 0.9 ? SVector(0.0, 1.0, 0.0) : SVector(1.0, 0.0, 0.0)
		e1 = normalize(cross(up, n̂))
		e2 = cross(n̂, e1)
		S.Ray(S.FourPosition(0.0, r0...), S.photon_k(ν, n̂), e1, e2, nz)
	end

	# R(z) = sqrt(z): R(1)=1, R(4)=2, R(25)=5, R(100)=10
	geom = S.Geometries.Parabolic(; rotation_local_to_lab=RotY(0.0), R_ref=1.0, z_ref=1.0, a=0.5, z=1.0..100.0)

	@testset "axis = z, rays along z" begin
		# On axis: full truncation range
		@test S.z_interval(geom, ray_at(0.0, 0.0)) ≈ 1.0..100.0

		# ρ=1: inside for z ≥ 1 (R(1)=1=ρ), so entry at z=1
		seg = S.z_interval(geom, ray_at(1.0, 0.0))
		@test seg ≈ 1.0..100.0 rtol=1e-3

		# ρ=2: inside for z ≥ 4 (R(4)=2)
		seg = S.z_interval(geom, ray_at(2.0, 0.0))
		@test seg ≈ 4.0..100.0 rtol=1e-3

		# ρ=5: inside for z ≥ 25
		seg = S.z_interval(geom, ray_at(5.0, 0.0))
		@test seg ≈ 25.0..100.0 rtol=1e-3

		# ρ=11: would need z ≥ 121 > 100 → miss
		@test S.z_interval(geom, ray_at(11.0, 0.0)) |> isempty
	end

	@testset "perpendicular ray" begin
		# Ray along x at z=4: R(4)=2, inside when |s| ≤ 2
		seg = S.z_interval(geom, arb_ray(SA[0, 0, 4], SA[1, 0, 0]))
		@test seg ≈ -2.0..2.0

		# Ray along x at z=25: R(25)=5, inside when |s| ≤ 5
		seg = S.z_interval(geom, arb_ray(SA[0, 0, 25], SA[1, 0, 0]))
		@test seg ≈ -5.0..5.0

		# Ray along x at z=0.5 (outside truncation): miss
		@test S.z_interval(geom, arb_ray(SA[0, 0, 0.5], SA[1, 0, 0])) |> isempty
	end

	@testset "tangent ray (single contact point)" begin
		# 45° ray from origin: z(s) = s/√2, ρ(s) = s/√2
		# Inside when s/√2 ≤ √(s/√2), i.e. s ≤ √2
		# But z ≥ 1 requires s ≥ √2
		# Contact at exactly one point
		@test S.z_interval(geom, arb_ray(SA[0, 0, 0], SA[0, 1/√2, 1/√2])) ≈ √2 .. √2 atol=1e-12
	end

	@testset "different shape exponents" begin
		# a=1 (conical): R(z) = z * (R_ref/z_ref)
		geom_cone = S.Geometries.Parabolic(; rotation_local_to_lab=RotY(0.0), R_ref=0.5, z_ref=1.0, a=1.0, z=1.0..10.0)
		# On axis
		@test S.z_interval(geom_cone, ray_at(0.0, 0.0)) ≈ 1.0..10.0
		# ρ=2: inside when 2 ≤ 0.5z → z ≥ 4
		seg = S.z_interval(geom_cone, ray_at(2.0, 0.0))
		@test seg ≈ 4.0..10.0 rtol=1e-3

		# a=0.25: R(z) = z^0.25 (slow widening)
		geom_slow = S.Geometries.Parabolic(; rotation_local_to_lab=RotY(0.0), R_ref=1.0, z_ref=1.0, a=0.25, z=1.0..100.0)
		# ρ=2: inside when 2 ≤ z^0.25 → z ≥ 16
		seg = S.z_interval(geom_slow, ray_at(2.0, 0.0))
		@test seg ≈ 16.0..100.0 rtol=1e-3
	end

	@testset "tilted axis" begin
		θ = 0.2
		geom_tilted = S.Geometries.Parabolic(; rotation_local_to_lab=RotY(θ), R_ref=1.0, z_ref=1.0, a=0.5, z=1.0..100.0)

		# On-axis ray should still see the full truncation range
		seg = S.z_interval(geom_tilted, ray_at(0.0, 0.0))
		# The z-axis projects onto the tilted axis with cos(θ), so intersection covers
		# z_lab ∈ [1/cos(θ), 100/cos(θ)], but only if the z-axis is inside the envelope.
		# For a parabolic envelope, the z-axis is inside when ρ_to_axis < R(z_along_axis).
		# ρ = z_lab * sin(θ), z_along = z_lab * cos(θ)
		# Inside when z_lab * sin(θ) ≤ (z_lab * cos(θ))^0.5
		# → z_lab * sin(θ) ≤ z_lab^0.5 * cos(θ)^0.5
		# → z_lab^0.5 ≤ cos(θ)^0.5 / sin(θ)
		# → z_lab ≤ cos(θ) / sin(θ)^2
		z_exit = cos(θ) / sin(θ)^2
		@test seg ≈ 1.02034 .. z_exit / cos(θ) rtol=0.02
	end
end


@testitem "Parabolic geometry: consistency with Conical at a=1" begin
	import Synchray as S

	ray_at(x, y; ν=1.0) = S.RayZ(; x0=S.FourPosition(0.0, x, y, 0.0), k=ν, nz=16)

	φj = 0.05
	z = 1e-3 .. 5.0
	rotation_local_to_lab = RotY(0.0)
	z_ref = 1.0

	geom_cone = S.Geometries.Conical(; rotation_local_to_lab, φj, z)
	geom_para = S.Geometries.Parabolic(; rotation_local_to_lab, R_ref=z_ref * tan(φj), z_ref, a=1.0, z)

	@testset "natural_coords match" begin
		for x4 in [S.FourPosition(0, 0, 0, 1), S.FourPosition(0, 0.01, 0, 2), S.FourPosition(0, 0.03, 0.01, 3)]
			cc = S.natural_coords(geom_cone, x4)
			cp = S.natural_coords(geom_para, x4)
			@test cc.z ≈ cp.z
			@test cc.ρ ≈ cp.ρ
			@test cc.η ≈ cp.η rtol=1e-10
		end
	end

	@test S._envelope_radius(geom_cone, 3.0) ≈ 0.15012512512661638 rtol=1e-14  # 3 tan φj
	@test S._envelope_radius(geom_para, 3.0) ≈ 0.15012512512661638 rtol=1e-14

	@testset "is_inside match" begin
		for x4 in [
			S.FourPosition(0, 0, 0, 1),       # on axis
			S.FourPosition(0, 0.01, 0, 2),     # inside
			S.FourPosition(0, 0.3, 0, 2),      # outside (ρ > z*tan(φ))
			S.FourPosition(0, 0, 0, 6),        # z outside range
		]
			@test S.is_inside(geom_cone, x4) == S.is_inside(geom_para, x4)
		end
	end

	@testset "z_interval match" begin
		for (x, y) in [(0.0, 0.0), (0.05, 0.0), (0.1, 0.0), (0.5, 0.0)]
			seg_c = S.z_interval(geom_cone, ray_at(x, y))
			seg_p = S.z_interval(geom_para, ray_at(x, y))
			if isempty(seg_c)
				@test isempty(seg_p)
			else
				@test leftendpoint(seg_p) ≈ leftendpoint(seg_c) rtol=0.01
				@test rightendpoint(seg_p) ≈ rightendpoint(seg_c) rtol=0.01
			end
		end
	end

	@testset "z_interval match with tilted axis" begin
		θ = 0.2
		geom_cone_t = S.Geometries.Conical(; rotation_local_to_lab=RotY(θ), φj, z)
		geom_para_t = S.Geometries.Parabolic(; rotation_local_to_lab=RotY(θ), R_ref=z_ref * tan(φj), z_ref, a=1.0, z)

		for (x, y) in [(0.0, 0.0), (0.05, 0.0), (0.0, 0.05), (0.5, 0.0)]
			seg_c = S.z_interval(geom_cone_t, ray_at(x, y))
			seg_p = S.z_interval(geom_para_t, ray_at(x, y))
			if isempty(seg_c)
				@test isempty(seg_p)
			else
				@test leftendpoint(seg_p) ≈ leftendpoint(seg_c) rtol=0.01
				@test rightendpoint(seg_p) ≈ rightendpoint(seg_c) rtol=0.01
			end
		end
	end
end


@testitem "Parabolic geometry: constructor validation" begin
	import Synchray as S

	rotation_local_to_lab = RotY(0.0)

	# a > 1 should fail
	@test_throws AssertionError S.Geometries.Parabolic(; rotation_local_to_lab, R_ref=1.0, z_ref=1.0, a=1.5, z=1.0..10.0)

	# a = 0 should fail
	@test_throws AssertionError S.Geometries.Parabolic(; rotation_local_to_lab, R_ref=1.0, z_ref=1.0, a=0.0, z=1.0..10.0)

	# a = -1 should fail
	@test_throws AssertionError S.Geometries.Parabolic(; rotation_local_to_lab, R_ref=1.0, z_ref=1.0, a=-1.0, z=1.0..10.0)

	# a = 1 should work
	geom = S.Geometries.Parabolic(; rotation_local_to_lab, R_ref=1.0, z_ref=1.0, a=1.0, z=1.0..10.0)
	@test geom.a == 1.0

	# a = 0.5 should work
	geom = S.Geometries.Parabolic(; rotation_local_to_lab, R_ref=1.0, z_ref=1.0, a=0.5, z=1.0..10.0)
	@test geom.a == 0.5
end


@testitem "Parabolic geometry: z_interval = dense is_inside sampling" begin
	import Synchray as S
	using LinearAlgebra, Random
	G = S.Geometries

	mkray(r0, n̂; FT=Float64) = let e1 = normalize(cross(abs(n̂[2]) < 0.9 ? SVector(0.0, 1.0, 0.0) : SVector(1.0, 0.0, 0.0), n̂))
		S.to_float_type(FT, S.Ray(S.FourPosition(0.0, r0...), S.photon_k(1.0, n̂), e1, cross(n̂, e1), 64))
	end
	point(ray, s) = ray.x0 + s * S.direction4(ray)
	# runs of consecutive inside samples over s ∈ [−L, L]
	function runs_inside(geom, ray; L, N)
		ss = range(-L, L; length=N)
		ins = map(s -> S.is_inside(geom, point(ray, s)), ss)
		starts = findall(i -> ins[i] && (i == 1 || !ins[i-1]), eachindex(ins))
		ends = findall(i -> ins[i] && (i == N || !ins[i+1]), eachindex(ins))
		(; runs=collect(zip(ss[starts], ss[ends])), ds=step(ss))
	end
	# within s ∈ [−L, L] the interval is the one sampled run (its ends to two samples), or empty when no sample is inside
	function agrees(geom, ray; L=60.0, N=10_001)
		(; runs, ds) = runs_inside(geom, ray; L, N)
		iv = S.z_interval(geom, ray) ∩ (-L .. L)
		isempty(runs) && return isempty(iv) || width(iv) < 2ds
		length(runs) == 1 && !isempty(iv) && abs(leftendpoint(iv) - runs[1][1]) ≤ 2ds && abs(rightendpoint(iv) - runs[1][2]) ≤ 2ds
	end
	# (geometry, extent of the random points the rays pass through)
	geoms = [
		(G.Parabolic(; rotation_local_to_lab=RotY(0.0), R_ref=1.0, z_ref=1.0, a=0.5, z=0.1 .. 100.0), SVector(6, 6, 30)),
		(G.Parabolic(; rotation_local_to_lab=RotY(0.3), R_ref=1.0, z_ref=1.0, a=0.5, z=0.1 .. 14.0), SVector(4, 4, 14)),
		(G.Parabolic(; rotation_local_to_lab=RotY(0.0), R_ref=1.5, z_ref=1.0, a=0.3, z=0.1 .. 30.0), SVector(5, 5, 20)),
		(G.Parabolic(; rotation_local_to_lab=RotY(0.0), R_ref=0.5, z_ref=1.0, a=0.8, z=0.0 .. 30.0), SVector(5, 5, 20)),
		(G.Parabolic(; rotation_local_to_lab=RotY(0.0), R_ref=tan(0.3), z_ref=1.0, a=1.0, z=1.0 .. 12.0), SVector(4, 4, 12)),
	]
	# half random directions, half within ~10° of the axis (small viewing angles)
	rays(rng, geom, box; n=300) = map(1:n) do k
		n̂ = k ≤ n ÷ 2 ? normalize(randn(rng, SVector{3,Float64})) : normalize(S.geometry_axis(geom) + 0.2randn(rng, SVector{3,Float64}))
		p = box .* (2 .* rand(rng, SVector{3,Float64}) .- 1)
		(p - 30n̂, n̂)
	end
	rng = Xoshiro(7)
	for (geom0, box) in geoms
		geom = S.prepare_for_computations(geom0)
		rs = rays(rng, geom, box)
		@test count(((r0, n̂),) -> !agrees(geom, mkray(r0, n̂)), rs) == 0
		# Float32: same hit/miss except on grazing chords; ends of chords longer than 1 agree to 2e-5 of the chord
		geom32 = S.to_float_type(Float32, geom)
		ivs = map(((r0, n̂),) -> (S.z_interval(geom, mkray(r0, n̂)), S.z_interval(geom32, mkray(r0, n̂; FT=Float32))), rs)
		@test all(((a, b),) -> isempty(a) == isempty(b) || width(a) < 1e-3 || width(b) < 1e-3, ivs)
		long = filter(((a, b),) -> width(a) > 1, ivs)
		@test maximum(((a, b),) -> maximum(abs, endpoints(a) .- endpoints(b)) / width(a), long) < 2e-5
	end

	# R = √z, 10° to the axis, ray offset sideways from the axis at z = 1: chord s ∈ [3.40, 29.26]
	jet = S.prepare_for_computations(geoms[1][1])
	iv = S.z_interval(jet, mkray(SVector(0.0, 2.0, 1.0), SVector(sind(10), 0, cosd(10))))
	@test leftendpoint(iv) ≈ 3.4003 rtol=1e-4
	@test rightendpoint(iv) ≈ 29.2593 rtol=1e-4
	# the ends are the boundary to rounding: a few ulp further in is inside, a few ulp further out is outside
	ray = mkray(SVector(2.0, 0.0, 1.0), SVector(-sind(10), 0, cosd(10)))
	iv = S.z_interval(jet, ray)
	s_in, s_out = endpoints(iv)
	@test S.is_inside(jet, point(ray, nextfloat(s_in, 8))) && !S.is_inside(jet, point(ray, prevfloat(s_in, 8)))
	@test S.is_inside(jet, point(ray, prevfloat(s_out, 8))) && !S.is_inside(jet, point(ray, nextfloat(s_out, 8)))

	# rays through the apex (z range from 0), both precisions
	for FT in (Float64, Float32)
		# R = √z, ray descending to the apex: inside over the last nz/nx² = 0.3·√1.09 before it
		sqrtz = S.to_float_type(FT, S.prepare_for_computations(G.Parabolic(; rotation_local_to_lab=RotY(0.0), R_ref=1.0, z_ref=1.0, a=0.5, z=0.0 .. 100.0)))
		n̂ = normalize(SVector(1.0, 0, -0.3))
		@test S.z_interval(sqrtz, mkray(-10n̂, n̂; FT)) ≈ (10 - 0.3 * √1.09) .. 10 rtol=1e-5
		# cone R = z, ray at 89.4° to the axis touching the apex only: empty or the apex
		cone = S.to_float_type(FT, G.Parabolic(; rotation_local_to_lab=RotY(0.0), R_ref=1.0, z_ref=1.0, a=1.0, z=0.0 .. 100.0))
		n̂ = normalize(SVector(1.0, 0, 0.01))
		apex_touch = S.z_interval(cone, mkray(-10n̂, n̂; FT))
		@test isempty(apex_touch) || isapprox(apex_touch, 10 .. 10; atol=1e-5)
		# R = z^0.05, ray perpendicular to the axis through the apex: touches it only
		thin = S.to_float_type(FT, S.prepare_for_computations(G.Parabolic(; rotation_local_to_lab=RotY(0.0), R_ref=1.0, z_ref=1.0, a=0.05, z=0.0 .. 10.0)))
		@test S.z_interval(thin, mkray(SVector(-10.0, 0, 0), SVector(1.0, 0, 0); FT)) == 10 .. 10
		@test (@inferred S.z_interval(sqrtz, mkray(SVector(1.0, 0, -5), SVector(0.1, 0, 1); FT))) isa S.ClosedInterval{FT}
	end

	# a = 0.3, ray parallel to the axis at ρ = 2: enters at z = 2^(1/0.3), z range up to 30
	geom = S.prepare_for_computations(G.Parabolic(; rotation_local_to_lab=RotY(0.0), R_ref=1.0, z_ref=1.0, a=0.3, z=0.0 .. 30.0))
	@test S.z_interval(geom, mkray(SVector(2.0, 0, -1), SVector(0.0, 0, 1))) ≈ 11.079368399158987 .. 31 rtol=1e-14
end

@testitem "Parabolic geometry: flat render at a small viewing angle = brute-force pointwise integration" begin
	import Synchray as S
	using RectiGrids
	G = S.Geometries

	# reference: the region on a long fixed chord, vacuum wherever the geometry does not contain the point
	struct Gated{M} <: S.AbstractMedium
		obj::M
		L::Float64
	end
	S.z_interval(g::Gated, ray::S.Ray) = -g.L .. g.L
	S.is_inside(::Gated, x4) = true
	S.four_velocity(g::Gated, x4) = S.four_velocity(g.obj, x4)
	S.coefficients(K::S.Unpolarized, g::Gated, x4, k′) =
		S.is_inside(g.obj, x4) ? S.coefficients(K, S.medium_at(g.obj, x4), k′) : S.UnpolarizedCoefficients(zero(S.frequency(k′)), zero(S.frequency(k′)))

	jet = G.Parabolic(; rotation_local_to_lab=RotY(0.0), R_ref=1.0, z_ref=1.0, a=0.5, z=0.1 .. 100.0)
	reg = S.EmissionRegion(; geometry=jet, velocity=S.VelocitySpec(S.Directions.Axial(), S.beta, S.Profiles.Constant(0.0)),
		emission=S.FixedEmission(; S=1.0, α=1e-3)) |> S.prepare_for_computations
	xys = vec(collect(grid(SVector, x=range(-12, 12, length=17), y=range(-6, 6, length=9))))
	cam(nz) = S.CameraOrtho(; rotation_local_to_lab=RotY(deg2rad(5.0)), xys, nz, ν=1.0, t=0.0)
	a = map(uv -> S.render(S.camera_ray(cam(512), uv), reg), xys)
	b = map(uv -> S.render(S.camera_ray(cam(20_000), uv), Gated(reg, 300.0)), xys)
	@test abs(sum(a) / sum(b) - 1) < 1e-4
	@test maximum(abs, a .- b) < 1e-3 * maximum(b)   # the reference's own boundary cells (0.03 long)
end

@testitem "Parabolic z_interval at pc in cm: Float32 = Float64" begin
	import Synchray as S
	using LinearAlgebra, Random
	G = S.Geometries

	pc = 3.0856775814913673e18
	mkray(r0, n̂, FT) = let e1 = normalize(cross(abs(n̂[2]) < 0.9 ? SVector(0.0, 1.0, 0.0) : SVector(1.0, 0.0, 0.0), n̂))
		S.to_float_type(FT, S.Ray(S.FourPosition(0.0, r0...), S.photon_k(3e10, n̂), e1, cross(n̂, e1), 64))
	end
	# R = 0.05 pc·√(z / pc), z ∈ [0.01, 30] pc
	para = G.Parabolic(; rotation_local_to_lab=RotY(0.0), R_ref=0.05pc, z_ref=1pc, a=0.5, z=0.01pc .. 30pc)
	@testset for FT in (Float64, Float32)
		g = S.to_float_type(FT, S.prepare_for_computations(para))
		iv(r0, n̂) = S.z_interval(g, mkray(r0, n̂, FT))
		rtol = FT == Float32 ? 1e-6 : 1e-12
		# parallel to the axis at ρ = 0.2 pc: enters at z = (ρ / R_ref)²·z_ref = 16 pc
		@test iv(SVector(0.2pc, 0, 0), SVector(0.0, 0, 1)) ≈ 16pc .. 30pc rtol=rtol
		@test iv(SVector(0, 0.2pc, -50pc), SVector(0.0, 0, 1)) ≈ 66pc .. 80pc rtol=rtol
		# ρ = 0.3 pc needs z = 36 pc: miss
		@test isempty(iv(SVector(0.3pc, 0, 0), SVector(0.0, 0, 1)))
		# perpendicular at z = 4 pc (R = 0.1 pc), through the axis 40 pc ahead
		@test iv(SVector(-40pc, 0, 4pc), SVector(1.0, 0, 0)) ≈ 39.9pc .. 40.1pc rtol=rtol
		@test isempty(iv(SVector(-40pc, 0.11pc, 4pc), SVector(1.0, 0, 0)))
		# near-tangent, (1 − 10⁻⁴) R off the axis: half chord R·√(2·10⁻⁴ − 10⁻⁸), ill-conditioned as for the cone
		seg = iv(SVector(-40pc, (1 - 1e-4) * 0.1pc, 4pc), SVector(1.0, 0, 0))
		@test width(seg) ≈ 2 * 0.1pc * √(2e-4 - 1e-8) rtol=(FT == Float32 ? 1e-3 : 1e-10)
		@test sum(endpoints(seg)) / 2 ≈ 40pc rtol=rtol
		# 10° to the axis, sideways 0.1 pc from the axis at z = 1 pc
		@test (@inferred iv(SVector(0.0, 0.1pc, 1pc), SVector(sind(10), 0, cosd(10)))) isa S.ClosedInterval{FT}
		@test isempty(S.z_interval(S.to_float_type(FT, G.Parabolic(; rotation_local_to_lab=RotY(0.0), R_ref=0.05pc, z_ref=1pc, a=0.5, z=30pc .. 0.01pc)), mkray(SVector(0.0, 0, 0), SVector(0.0, 0, 1), FT)))
	end

	# tilted jets and a counter-jet, random rays (incl. near the axis direction), Float32 and Float64 on the same inputs:
	# the ends are on the boundary to rounding, and differ by that over the sine of the angle ψ to the boundary
	boundary(g, p) = let axis = S.geometry_axis(g), z = dot(axis, p), r⊥ = p - z * axis, ρ = norm(r⊥), zb = argmin(e -> abs(e - z), endpoints(g.z))
		R = g.R_ref * (max(z, 0) / g.z_ref)^g.a
		lateral = (abs(ρ - R), normalize(r⊥ / ρ - g.a * R / z * axis))
		lateral[1] < abs(z - zb) ? lateral : (abs(z - zb), axis)
	end
	rng = Xoshiro(2)
	@testset for (θ, a_env) in ((deg2rad(5), 0.5), (deg2rad(60), 0.5), (deg2rad(240), 0.5), (deg2rad(20), 0.3))
		g64 = G.Parabolic(; rotation_local_to_lab=RotY(θ), R_ref=pc * tan(deg2rad(3)), z_ref=1pc, a=a_env, z=0.01pc .. 30pc)
		g32 = S.to_float_type(Float32, S.prepare_for_computations(g64))
		axis = S.geometry_axis(g64)
		res = map(1:2000) do k
			n̂ = k ≤ 1000 ? normalize(randn(rng, SVector{3})) : normalize(axis + 0.08randn(rng, SVector{3}))
			r32 = mkray(30pc * rand(rng) * axis + 0.5pc * randn(rng, SVector{3}) - 50pc * n̂, n̂, Float32)
			r64 = S.to_float_type(Float64, r32)
			(; r64, a = S.z_interval(S.prepare_for_computations(g64), r64), b = S.z_interval(g32, r32))
		end
		@test all(((; a, b),) -> isempty(a) == isempty(b) || max(width(a), width(b)) < 1e-3pc, res)
		@test 150 < count(((; a),) -> !isempty(a), res) < 1700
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
