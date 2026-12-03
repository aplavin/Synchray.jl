@testitem "EmissionRegion geometry + scalings" begin
	import Synchray as S
	using Synchray: mean

	s0 = 1
	region = S.EmissionRegion(
		geometry = S.Geometries.Conical(; rotation_local_to_lab=RotY(0.0), φj=0.05, z=1e-3..5),
		velocity = S.VelocitySpec(S.Directions.Axial(), S.beta, S.Profiles.Constant(0)),
		emission = S.SynchrotronEmission(
			B = S.BFieldSpec(S.Profiles.Axial(S.PowerLaw(-1; val0=3, s0)), S.Directions.Scalar(), b -> S.FullyTangled(b)),
			electrons = S.Profiles.Axial(S.PowerLaw(-2; val0=2, s0)) => S.ScalingLawElectrons(; p=2.5, Cj=1, Ca=1),
		),
	)

	@testset "jet axis along ray" begin
		# Scalings along the axis at s=s0 and s=2s0.
		x4_1 = S.FourPosition(0, 0, 0, 1)
		x4_2 = S.FourPosition(0, 0, 0, 2)
		@test S.electron_density(region, x4_1) ≈ 2
		@test S.magnetic_field(region, x4_1) ≈ S.FullyTangled(3)
		@test S.electron_density(region, x4_2) ≈ 2 * (2^(-2))
		@test S.magnetic_field(region, x4_2) ≈ S.FullyTangled(3 * (2^(-1)))

		ray = S.RayZ(; x0=S.FourPosition(0, 0, 0, 0), k=2, nz=1024)
		# On-axis ray should see the full truncation segment for axis=ẑ.
		@test S.z_interval(region, ray) == region.geometry.z
		@test S.render(ray, region) ≈ 3.49 rtol=1e-2
		# Off-axis ray within cone should also see a non-empty segment.
		xoff = 0.5 * maximum(region.geometry.z) * tan(region.geometry.φj)
		hit_ray = @set ray.x0.x = xoff
		@test S.z_interval(region, hit_ray) ≈ 2.5..5
		@test S.render(hit_ray, region) ≈ 0.1386 rtol=1e-2

		# A ray outside the projected cone should miss entirely.
		xmiss = 1.1 * maximum(region.geometry.z) * tan(region.geometry.φj)
		miss_ray = @set ray.x0.x = xmiss
		@test S.z_interval(region, miss_ray) |> isempty
		@test S.render(miss_ray, region) == 0
	end
	@testset "off-axis viewing angles" begin
		s_probe = s0
		zmax = maximum(region.geometry.z)
		ymiss = 1.1 * zmax * tan(region.geometry.φj)

		cases = [
			(; label="small", θ=4 * region.geometry.φj, zpred = >(0)),
			(; label="large", θ=π / 4, zpred = >(0)),
			(; label="perpendicular", θ=π / 2, zpred = ∈(0 ± 1.1 * s_probe * tan(region.geometry.φj))),
			(; label="counterjet", θ=3π/4, zpred = <(0)),
		]

		@testset for (; label, θ, zpred) in cases
			regionθ = @set region.geometry.rotation_local_to_lab = RotY(θ)

			# Choose a ray that crosses the jet axis at s = s_probe.
			x0 = S.geometry_axis(regionθ).x * s_probe
			ray_zero = S.RayZ(; x0=S.FourPosition(0, 0, 0, 0), k=2, nz=2048)
			ray_onaxis = @set ray_zero.x0.x = x0
			z_cross = S.geometry_axis(regionθ).z * s_probe
			x4_cross = S.FourPosition(0, x0, 0, z_cross)

			@test S.electron_density(regionθ, x4_cross) > 0

			zint = S.z_interval(regionθ, ray_zero)
			@test isempty(zint)
			zint = S.z_interval(regionθ, ray_onaxis)
			@test !isempty(zint)
			@test all(zpred, endpoints(zint))
			@test z_cross ∈ zint
			@test S.render(ray_onaxis, regionθ) > 0

			ray_half = @set ray_onaxis.x0.y = 0.5 * s_probe * tan(region.geometry.φj)
			zint_half = S.z_interval(regionθ, ray_half)
			@test mean(zint_half) ≈ mean(zint)
			@test width(zint_half) ≈ √(1 - 0.5^2) * width(zint)  rtol=2e-2

			# A ray with |y| larger than the maximal jet radius must miss, regardless of tilt.
			ray_miss = @set ray_onaxis.x0.y = ymiss
			@test S.z_interval(regionθ, ray_miss) |> isempty
			@test S.render(ray_miss, regionθ) == 0
			@test S.render(ray_miss, regionθ, S.OpticalDepth()) == 0
			@test S.render(ray_miss, regionθ, S.SpectralIndex()) |> isnan

			ray_miss = @modify(-, ray_onaxis.x0.x)
			@test S.z_interval(regionθ, ray_miss) |> isempty
			@test S.render(ray_miss, regionθ) == 0
		end
	end
end


@testitem "Unitful boundary API (EmissionRegion)" begin
	import Synchray as S
	using Unitful, UnitfulAstro
	using RectiGrids

	region = S.EmissionRegion(;
		geometry=S.Geometries.Conical(
			rotation_local_to_lab=RotY(0.0),
			φj=2u"°",
			z=1e-3u"pc"..50u"pc",
		),
		velocity=S.VelocitySpec(S.Directions.Axial(), S.beta, S.Profiles.Constant(0.0)),
		emission=S.SynchrotronEmission(
			B=S.BFieldSpec(S.Profiles.Axial(S.PowerLaw(-1; val0=3u"Gauss", s0=1u"pc")), S.Directions.Scalar(), b -> S.FullyTangled(b)),
			electrons=S.Profiles.Axial(S.PowerLaw(-2; val0=2u"cm^-3", s0=1u"pc")) => S.PowerLawElectrons(; p=2.5, γmin=1),
		),
	) |> S.to_code_units
	knot = S.Patterns.EllipsoidalKnot(
		x_c0=S.FourPosition(0.0u"pc", 0.0u"pc", 0u"pc", 0u"pc"),
		# x_c0=S.FourPosition(0.0u"yr", 0.0u"pc", 0u"pc", 2u"pc"),
		u=construct(S.FourVelocity, S.gamma=>10, S.direction3=>S.geometry_axis(region)),
		sizing=S.Patterns.CrossSectionSizing(0.1, 0.5),
		profile=S.Patterns.GaussianBump(100),
	) |> S.to_code_units

	@test region.emission.electrons.model.Cj * region.emission.electrons.model.sinavg_j ≈ 1.565e-18 rtol=1e-3
	@test region.emission.electrons.model.Ca * region.emission.electrons.model.sinavg_a ≈ 6.78e12 rtol=1e-3

	cam = S.to_code_units(S.CameraOrtho(;
		xys=grid(SVector, range(0.01u"pc"..0.1u"pc", 2), range(-0.001u"pc"..0.001u"pc", 2)),
		nz=5120,  # resolve the steep emissivity near the cone entrance
		ν=230u"GHz",
		t=0u"yr",
	))

	Iν_nou = S.render(cam, region)
	@test all(>(0), Iν_nou)
	Iν = S.withunits(S.render, cam, region, S.Intensity())
	@test unit(eltype(Iν)) == u"erg/s/cm^2/Hz/sr"
	@test ustrip.(Iν) == Iν_nou
	# Independent formal solution: at rest with p=2.5, ne ∝ z^-2 and B ∝ z^-1
	# give j ∝ z^-3.75 and α ∝ z^-4.25. Integrate foreground opacity analytically
	# and the emitted contribution adaptively, without the rendering stepper.
	I_ref = map(cam.xys) do uv
		ray = S.camera_ray(cam, uv)
		seg = S.z_interval_clipped(region, ray)
		xlo = ray.x0 + leftendpoint(seg) * S.direction4(ray)
		zlo = xlo.z
		ratio = (zlo + width(seg)) / zlo
		(; j, α) = S.coefficients(S.Unpolarized(), S.medium_at(region, xlo), ray.k)
		(jlo, αlo) = (j, α) ./ S.frequency(ray.k)
		τ_front(ξ) = αlo * zlo * (ξ^(-3.25) - ratio^(-3.25)) / 3.25
		integrand(ξ) = jlo * zlo * ξ^(-3.75) * exp(-τ_front(ξ))
		first(S.quadgk(integrand, 1.0, ratio; rtol=1e-10))
	end
	@test ustrip.(u"Jy/mas^2", Iν) ≈ ustrip.(u"Jy/mas^2", I_ref * u"erg/s/cm^2/Hz/sr") rtol=1e-2

	res = S.withunits(S.render, cam, region, (S.Intensity(), S.SpectralIndex()))
	@test res[1] == Iν
	@test eltype(res[2]) == Float64
	@test size(res[2]) == size(Iν)
end

@testitem "to_code_units: nested parts, unit mismatches" begin
	import Synchray as S
	using Unitful

	cone = S.Geometries.Conical(; rotation_local_to_lab=RotY(0.0), φj=0.1, z=1.0u"m"..2.0u"m")
	@test S.to_code_units(union(cone, cone)).geometries === (S.to_code_units(cone), S.to_code_units(cone))

	# a plain number where the field needs units, or units of the wrong dimension
	@test_throws Unitful.DimensionError S.to_code_units(@set cone.z = 1.0..2.0)
	@test_throws Unitful.DimensionError S.to_code_units(@set cone.z = 1.0u"s"..2.0u"s")
end

@testitem "to_code_units: unit rules for every geometry, dimensionless quantities, leftover units" begin
	import Synchray as S
	using Unitful

	# lengths: L0 = 1 cm
	knot = S.Patterns.EllipsoidalKnot(
		x_c0=S.FourPosition(0.0, 0.0, 0.0, 2.0)u"m", u=S.FourVelocity(SVector(0.0, 0.0, 0.1)),
		sizing=S.Patterns.FixedSizing(0.2u"m", 0.5u"m"), profile=S.Patterns.GaussianBump(2.0))
	@test S.to_code_units(knot) === S.Patterns.EllipsoidalKnot(
		x_c0=S.FourPosition(0.0, 0.0, 0.0, 200.0), u=knot.u, sizing=S.Patterns.FixedSizing(20.0, 50.0), profile=knot.profile)
	center = S.Geometries.InertialWorldline(x0=S.FourPosition(0.0, 0.0, 0.0, 1.0)u"m", u=S.FourVelocity(SVector(0.0, 0.0, 0.1)))
	@test S.to_code_units(S.Geometries.Ball(; center, size=1u"m")) ===
		S.Geometries.Ball(; center=S.Geometries.InertialWorldline(x0=S.FourPosition(0.0, 0.0, 0.0, 100.0), u=center.u), size=100.0)
	@test S.to_code_units(S.Geometries.Ellipsoid(; center, sizes=SVector(1.0, 2.0, 3.0)u"m")).sizes === SVector(100.0, 200.0, 300.0)
	@test S.to_code_units(S.Geometries.PowerLawDisk(; r_range=1.0u"m"..2.0u"m", h_ref=1.0u"m", r_ref=1.0u"m", a=0.5)) ===
		S.Geometries.PowerLawDisk(; r_range=100.0..200.0, h_ref=100.0, r_ref=100.0, a=0.5)

	# dimensionless quantities become plain numbers
	@test S.to_code_units(S.Directions.HelicalAT(90.0u"°")).ψ ≈ π/2

	# a quantity in a field that no rule covers
	@test_throws ErrorException S.to_code_units(S.Profiles.Natural(let n = 1.0u"cm^-3"; c -> n * c.z end))
end


@testitem "EmissionRegion phenomenology" begin
	import Synchray as S
	using Accessors
	using RectiGrids
	using Optim, Roots

	φj = 0.05
	θ = 0.2  # viewing angle (> φj)
	s0 = 1.

	region = S.EmissionRegion(
		geometry = S.Geometries.Conical(; rotation_local_to_lab=RotY(θ), φj, z=1e-3..50),
		velocity = S.VelocitySpec(S.Directions.Axial(), S.beta, S.Profiles.Constant(0f0)),
		emission = S.SynchrotronEmission(
			B = S.BFieldSpec(S.Profiles.Axial(S.PowerLaw(-1; val0=3., s0)), S.Directions.Scalar(), b -> S.FullyTangled(b)),
			electrons = S.Profiles.Axial(S.PowerLaw(-2; val0=1., s0)) => S.ScalingLawElectrons(; p=2.5, Cj=1.0, Ca=2.0),
		),
	)

	@testset "core shift (intensity peak along axis) scales ~ ν^-1" begin
		core_byint(region, ν) = begin
			ray_base = S.RayZ(; x0=S.FourPosition(0, 0, 0, 0), k=ν, nz=2048)
			opt = Optim.optimize(x -> -S.render((@set ray_base.x0.x = x), region), 0.001, 5)
			return Optim.minimizer(opt)
		end
		core_byτ(region, ν) = begin
			ray_base = S.RayZ(; x0=S.FourPosition(0, 0, 0, 0), k=ν, nz=2048)
			Roots.find_zero(x -> S.render((@set ray_base.x0.x = x), region, S.OpticalDepth()) - 1, (0.001, 5))
		end

		@test core_byint(region, 1) ≈ 2*core_byint(region, 2) rtol=1e-2
		@test core_byint(region, 4) ≈ 0.5*core_byint(region, 2) rtol=1e-2
		@test core_byτ(region, 1) ≈ 2*core_byτ(region, 2) rtol=1e-2
		@test core_byτ(region, 4) ≈ 0.5*core_byτ(region, 2) rtol=1e-2
		@test 0.7core_byτ(region, 1) ≈ core_byint(region, 1) rtol=0.05
	end

	@testset "spectrum: integrated flux density is ~flat" begin
		# Integrate over a window that contains the full truncated jet projection.
		cam0 = S.CameraOrtho(; xys=grid(S.SVector, range(-0.1..20, 201), range(-5..5, 201)), nz=20, ν=NaN, t=0)
		flux(ν) = begin
			cam = @set cam0.ν = ν
			img = S.render(cam, region)
			@assert iszero(img[end,:])
			@assert iszero(img[:,end])
			sum(img)
		end

		# Midpoint renders at nz=20, 80, 320, 1280 agree with 7.51 within 0.04%.
		@test flux(1) ≈ 7.51 rtol=1e-2
		@test flux(1) / flux(2) ≈ 1  rtol=0.02
		@test flux(0.5) / flux(1) ≈ 1  rtol=0.07
	end

	ray_at_s(ν, s) = begin
		rxy = (@swiz S.geometry_axis(region).xy) * s
		S.RayZ(; x0=S.FourPosition(0, rxy..., 0), k=ν, nz=4096)
	end

	@testset "thin-regime scaling with (ne0, B0) matches the power law" begin
		νthin = 80.0
		ray = ray_at_s(νthin, s0)
		τthin = S.render(ray, region, S.OpticalDepth())
		@test τthin < 0.2

		I0 = S.render(ray, region)
		I_ne = S.render(ray, @set region.emission.electrons.ne.f.val0 *= 2)
		@test I_ne ≈ 2I0 rtol=0.05

		p = region.emission.electrons.model.p
		I_B = S.render(ray, @set region.emission.B.scale.f.val0 *= 2)
		@test I_B ≈ I0 * (2^((p + 1) / 2)) rtol=0.07
	end
end

@testitem "float64 vs float32" begin
	import Synchray as S
	using Accessors
	using RectiGrids

	φj = 0.05
	θ = 0.2  # viewing angle (> φj)

	region = S.EmissionRegion(
		geometry = S.Geometries.Conical(; rotation_local_to_lab=RotY(θ), φj, z=1e-3..50),
		velocity = S.VelocitySpec(S.Directions.Axial(), S.beta, S.Profiles.Constant(0f0)),
		emission = S.SynchrotronEmission(
			B = S.BFieldSpec(S.Profiles.Axial(S.PowerLaw(-1; val0=3., s0=1.)), S.Directions.Scalar(), b -> S.FullyTangled(b)),
			electrons = S.Profiles.Axial(S.PowerLaw(-2; val0=1., s0=1.)) => S.ScalingLawElectrons(; p=2.5, Cj=1.0, Ca=1.0),
		),
	)

	cam64 = S.CameraOrtho(; xys=grid(S.SVector, range(0.01..0.1, 2), range(-0.001..0.001, 2)), nz=20, ν=2., t=0.)
	cam32 = S.to_float_type(Float32, cam64)

	region64 = region
	region32 = S.to_float_type(Float32, S.prepare_for_computations(region64))

	f64 = S.render(cam64, region64)
	f32 = S.render(cam32, region32)
	@test eltype(f64) == Float64
	@test eltype(f32) == Float32
	@test all(>(0), f64)
	@test f32 ≈ f64  rtol=1e-5

	# Test that coordinate transformation functions preserve Float32
	rot_mat32 = S.rotation_local_to_lab(region32.geometry)
	rot_mat64 = S.rotation_local_to_lab(region64.geometry)
	@test eltype(rot_mat32) == Float32
	@test eltype(rot_mat64) == Float64
	@test rot_mat32 ≈ rot_mat64

	r32 = S.SVector(Float32(1.5), Float32(-0.3), Float32(2.0))
	r64 = S.SVector(1.5, -0.3, 2.0)

	rlocal32 = S.rotate_lab_to_local(region32.geometry, r32)
	rlocal64 = S.rotate_lab_to_local(region64.geometry, r64)
	@test eltype(rlocal32) == Float32
	@test eltype(rlocal64) == Float64
	@test rlocal32 ≈ rlocal64

	rlab32 = S.rotate_local_to_lab(region32.geometry, rlocal32)
	rlab64 = S.rotate_local_to_lab(region64.geometry, rlocal64)
	@test eltype(rlab32) == Float32
	@test eltype(rlab64) == Float64
	@test rlab32 ≈ r32
	@test rlab64 ≈ r64

	# arrays already in the target float type are returned as-is, no copy
	R32 = @NamedTuple{ρ::Float32, ũ::S.SVector{3,Float32}, B::S.SVector{3,Float32}}
	R64 = @NamedTuple{ρ::Float64, ũ::S.SVector{3,Float64}, B::S.SVector{3,Float64}}
	recs64 = [R64((i, S.SVector(1., 2., 3.) * i, S.SVector(4., 5., 6.) / i)) for i in 1:3]
	recs32 = map(R32, recs64)
	@test S.to_float_type(Float32, recs32) === recs32
	@test S.to_float_type(Float64, recs64) === recs64
	@test S.to_float_type(Float32, recs64) isa Vector{R32}
	@test S.to_float_type(Float32, recs64) == recs32
	xs = Float32[1, 2]
	@test S.to_float_type(Float32, xs) === xs
	vs = [S.SVector(1f0, 2f0, 3f0)]
	@test S.to_float_type(Float32, vs) === vs
	@test S.to_float_type(Float32, [1., 2.]) == Float32[1, 2]
	@test S.to_float_type(Float32, [1., 2.]) isa Vector{Float32}
	# non-concrete eltype: elements are still converted
	@test S.to_float_type(Float32, Any[1., 2f0]) == Float32[1, 2]
	@test S.to_float_type(Float32, Any[1., 2f0]) isa Vector{Float32}
	xsa = AbstractFloat[1f0, 2f0]
	@test S.to_float_type(Float32, xsa) !== xsa
	@test S.to_float_type(Float32, xsa) isa Vector{Float32}
end

@testitem "to_float_type: rotations, type-valued fields, numbers with parts" begin
	import Synchray as S
	using Unitful

	# rotations keep their parametrization
	geom = S.Geometries.Conical(; rotation_local_to_lab=RotY(0.2), φj=0.05, z=1e-3..50)
	@test S.to_float_type(Float32, geom).rotation_local_to_lab === RotY(0.2f0)
	# a type stored as a value is left alone
	B = S.BFieldSpec(S.Profiles.Constant(1.0), S.Directions.Scalar(), S.FullyTangled)
	@test S.to_float_type(Float32, B) === S.BFieldSpec(S.Profiles.Constant(1f0), S.Directions.Scalar(), S.FullyTangled)
	# floats inside quantities and complex numbers are converted, integers are not
	@test S.to_float_type(Float32, (1.0u"m", 2, 3.0 + 4.0im)) === (1f0u"m", 2, 3f0 + 4f0im)
end
