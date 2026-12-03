@testitem "Directions module" begin
    import Synchray as S

    geom = nothing  # not used for Scalar
    x4 = S.FourPosition(0, 0, 0, 1)
    @test S.field_direction(Directions.Scalar(), geom, x4) == 1
end

@testitem "HelicalRT direction" begin
    import Synchray as S

    geom = S.Geometries.Conical(RotY(0.0), 0.1, 1.0 .. 10.0)
    axis = SVector(0.0, 0.0, 1.0)

    x4 = S.FourPosition(0.0, 1.0, 0.0, 5.0)
    r = SVector(1.0, 0.0, 5.0)

    # Expected basis vectors at this position
    # Radial: from origin (NOT from axis!)
    e_r_expected = r / norm(r)  # ≈ (0.196, 0, 0.981)
    e_phi_expected = SVector(0.0, 1.0, 0.0)

    @testset "ψ=0 gives pure radial (from origin)" begin
        dir = Directions.HelicalRT(0.0)
        v = S.field_direction(dir, geom, x4)
        @test norm(v) ≈ 1.0
        @test v ≈ e_r_expected atol=1e-10
    end

    @testset "ψ=π/2 gives pure toroidal" begin
        dir = Directions.HelicalRT(π/2)
        v = S.field_direction(dir, geom, x4)
        @test norm(v) ≈ 1.0
        @test v ≈ e_phi_expected atol=1e-10
    end

    @testset "ψ=π/4 gives normalized mix" begin
        dir = Directions.HelicalRT(π/4)
        v = S.field_direction(dir, geom, x4)
        @test norm(v) ≈ 1.0
        # e_r and e_phi are NOT orthogonal, so must normalize
        raw = (e_r_expected + e_phi_expected) / √2
        expected = raw / norm(raw)
        @test v ≈ expected atol=1e-10
    end

    @testset "Result is always unit vector" begin
        for ψ in [0.0, π/6, π/4, π/3, π/2]
            dir = Directions.HelicalRT(ψ)
            v = S.field_direction(dir, geom, x4)
            @test norm(v) ≈ 1.0
        end
    end

    @testset "At origin returns zero" begin
        x4_origin = S.FourPosition(0.0, 0.0, 0.0, 0.0)
        dir = Directions.HelicalRT(π/4)
        v = S.field_direction(dir, geom, x4_origin)
        @test norm(v) ≈ 0.0
    end
end

@testitem "Streamline direction" begin
	import Synchray as S
	using RectiGrids

	parabola(rotation_local_to_lab; R_ref, z_ref, a) = S.Geometries.Parabolic(; rotation_local_to_lab, R_ref, z_ref, a, z=0.1..100.0)
	# tangent to ρ = η·R(z): (dρ, dz) ∝ (dR/dz·η, 1) = (a·ρ/z, 1)
	#   R = √z,           (1, 0, 4):  ρ = 1, z = 4: (1/8, 1)   → (1, 0, 8)/√65
	#   R = √z,           (0, 3, 9):  ρ = 3, z = 9: (1/6, 1)   → (0, 1, 6)/√37
	#   R = 2(z/16)^¼,    (3, 4, 1):  ρ = 5, z = 1: (5/4, 1), ρ̂ = (3, 4, 0)/5 → (3, 4, 4)/√41
	cases = [
		((; R_ref=1.0, z_ref=1.0, a=0.5), SVector(1.0, 0.0, 4.0), SVector(1.0, 0.0, 8.0) / √65),
		((; R_ref=1.0, z_ref=1.0, a=0.5), SVector(0.0, 3.0, 9.0), SVector(0.0, 1.0, 6.0) / √37),
		((; R_ref=2.0, z_ref=16.0, a=0.25), SVector(3.0, 4.0, 1.0), SVector(3.0, 4.0, 4.0) / √41),
	]
	@testset "a=$(shape.a), $r" for (shape, r, expected) in cases, R in (RotY(0.0), RotY(0.3) * RotZ(1.1))
		geom = parabola(R; shape...)
		x4 = S.FourPosition(0.0, (R * r)...)
		v = @inferred S.field_direction(S.Directions.Streamline(), geom, x4)
		@test v ≈ R * expected rtol=1e-14
		@test norm(v) ≈ 1 rtol=1e-14
		# tangent to the surface of constant η through x4
		∇η = S.ForwardDiff.gradient(r -> S.natural_coords(geom, S.FourPosition(0.0, r...)).η, R * r)
		@test dot(∇η, v) ≈ 0 atol=1e-15
		@test S.field_direction(S.Directions.Streamline(), S.prepare_for_computations(geom), x4) ≈ v rtol=1e-14
	end
	@test S.field_direction(S.Directions.Streamline(), parabola(RotY(0.3); R_ref=2.0, z_ref=16.0, a=0.25), S.FourPosition(0.0, (RotY(0.3) * SVector(0.0, 0.0, 5.0))...)) ≈
		RotY(0.3) * SVector(0.0, 0.0, 1.0) rtol=1e-14  # on the axis

	@testset "Float32, allocation-free" begin
		geom = parabola(RotY(0.3); R_ref=1.0, z_ref=1.0, a=0.5) |> S.prepare_for_computations |> g -> S.to_float_type(Float32, g)
		x4 = S.FourPosition(0f0, (RotY(0.3f0) * SVector(1f0, 0f0, 4f0))...)
		v = @inferred S.field_direction(S.Directions.Streamline(), geom, x4)
		@test v isa SVector{3, Float32}
		@test v ≈ RotY(0.3) * SVector(1.0, 0.0, 8.0) / √65 rtol=1e-6
		allocs(geom, x4) = (S.field_direction(S.Directions.Streamline(), geom, x4); @allocated S.field_direction(S.Directions.Streamline(), geom, x4))
		@test allocs(geom, x4) == 0
	end

	@testset "Radial on a cone, and on a Parabolic with a = 1" begin
		cone = S.Geometries.Conical(; rotation_local_to_lab=RotY(0.3), φj=0.1, z=1.0..10.0)
		@testset for r in (SVector(0.2, -0.1, 3.0), SVector(0.0, 0.0, 2.0), SVector(0.5, 0.3, 7.0)),
				geom in (cone, S.prepare_for_computations(cone), parabola(RotY(0.3); R_ref=0.3, z_ref=3.0, a=1.0))
			x4 = S.FourPosition(0.0, (RotY(0.3) * r)...)
			@test S.field_direction(S.Directions.Streamline(), geom, x4) ≈ S.field_direction(S.Directions.Radial(), geom, x4) rtol=1e-14
		end
	end

	@test S.is_time_independent(S.Directions.Streamline())

	@testset "render" begin
		jet(geometry, dir) = S.EmissionRegion(; geometry,
			velocity = S.VelocitySpec(dir, S.gamma, S.Profiles.Constant(5.0)),
			emission = S.SynchrotronEmission(;
				B = S.BFieldSpec(S.Profiles.Axial(S.PowerLaw(-1; val0 = 1.0, s0 = 1.0)), S.Directions.HelicalAT(0.5), identity),
				electrons = S.Profiles.Axial(S.PowerLaw(-2; val0 = 1.0, s0 = 1.0)) => S.ScalingLawElectrons(; p = 2.5, Cj = 1.0, Ca = 0.1)),
		) |> S.prepare_for_computations
		cam = S.CameraOrtho(; xys = grid(SVector, range(0.2..6, 16), range(-1..1, 8)), nz = 64, ν = 1.0, t = 0.0)
		par = parabola(RotY(0.1); R_ref=0.5, z_ref=1.0, a=0.5)
		img = S.render(cam, jet(par, S.Directions.Streamline()), S.StokesLinear())
		@test count(x -> x.I > 0, img) > 50
		@test all(x -> all(isfinite, x), img)
		# streamlines diverge from the axis, so the Doppler factor differs from the axial flow
		@test !isapprox(img, S.render(cam, jet(par, S.Directions.Axial()), S.StokesLinear()); rtol=1e-2)

		cone = S.Geometries.Conical(; rotation_local_to_lab=RotY(0.1), φj=atan(0.2), z=0.1..100.0)
		@test S.render(cam, jet(cone, S.Directions.Streamline()), S.StokesLinear()) ≈ S.render(cam, jet(cone, S.Directions.Radial()), S.StokesLinear()) rtol=1e-12
	end
end

@testitem "BFieldSum" begin
    import Synchray as S
    using RectiGrids
    using UnitfulAstro

    geom = S.Geometries.Conical(RotY(0.3), 0.2, 1.0 .. 3000.0) |> S.prepare_for_computations
    x4 = S.FourPosition(0.0, (RotY(0.3) * SVector(3.0, 4.0, 10.0))...)
    poloidal = S.Profiles.Axial(S.PowerLaw(-2; val0=2.0, s0=1.0)) => S.Directions.Axial()
    toroidal = S.Profiles.Axial(S.PowerLaw(-1; val0=0.5, s0=1.0)) => S.Directions.Toroidal()
    B = S.BFieldSum((poloidal, toroidal), identity) |> S.prepare_for_computations

    # at local (3, 4, 10): poloidal 2/10² along ẑ, toroidal 0.5/10 along φ̂ = (-4, 3, 0)/5
    expected = RotY(0.3) * SVector(-0.04, 0.03, 0.02)
    @test @inferred(S.magnetic_field(B, geom, x4)) ≈ expected rtol=1e-14
    b32 = @inferred S.magnetic_field(S.to_float_type(Float32, B), S.to_float_type(Float32, geom), S.to_float_type(Float32, x4))
    @test b32 isa SVector{3,Float32}
    @test b32 ≈ expected rtol=1e-6

    @test S.magnetic_field(S.BFieldSum((poloidal,), identity), geom, x4) ≈ RotY(0.3) * SVector(0, 0, 0.02) rtol=1e-14
    @test S.magnetic_field(S.BFieldSum((poloidal, toroidal), b -> S.TangledOrderedMixture(b; ordered_fraction=5/6)), geom, x4) ≈
        S.TangledOrderedMixture(expected; ordered_fraction=5/6) rtol=1e-14

    @test S.is_time_independent(B)
    @test !S.is_time_independent(S.BFieldSum((poloidal, S.Profiles.Raw((geom, x4) -> x4.t) => S.Directions.Toroidal()), identity))

    @test S.to_code_units(S.BFieldSum((
            S.Profiles.Axial(S.PowerLaw(-2; val0=3u"Gauss", s0=1u"pc")) => S.Directions.Axial(),
            S.Profiles.Constant(2u"Gauss") => S.Directions.Toroidal(),
        ), identity)) ===
        S.BFieldSum((
            S.Profiles.Axial(S.PowerLaw(-2; val0=3.0, s0=ustrip(u"cm", 1u"pc"))) => S.Directions.Axial(),
            S.Profiles.Constant(2.0) => S.Directions.Toroidal(),
        ), identity)

    # constant terms cosψ ẑ + sinψ φ̂ render as the constant-pitch helix
    jet(B) = S.EmissionRegion(;
        geometry = S.Geometries.Conical(; rotation_local_to_lab = RotY(0.1), φj = 0.05, z = 0.1..50.0),
        velocity = S.VelocitySpec(S.Directions.Axial(), S.gamma, S.Profiles.Constant(3.0)),
        emission = S.SynchrotronEmission(; B,
            electrons = S.Profiles.Axial(S.PowerLaw(-2; val0=1.0, s0=1.0)) => S.ScalingLawElectrons(; p = 2.5, Cj = 1.0, Ca = 1.0)),
    ) |> S.prepare_for_computations
    cam = S.CameraOrtho(; xys = grid(SVector, range(0.5..4, 12), range(-0.2..0.2, 5)), nz = 64, ν = 1.0, t = 0.0)
    helix = S.render(cam, jet(S.BFieldSpec(S.Profiles.Constant(1.0), S.Directions.HelicalAT(0.5), identity)), S.StokesLinear())
    summed = S.render(cam, jet(S.BFieldSum((S.Profiles.Constant(cos(0.5)) => S.Directions.Axial(), S.Profiles.Constant(sin(0.5)) => S.Directions.Toroidal()), identity)), S.StokesLinear())
    @test count(x -> x.I > 0, helix) > 10
    @test summed ≈ helix rtol=1e-12
end

@testitem "Profile evaluation with geometry" begin
    import Synchray as S
    using Synchray.Geometries

    geom = Geometries.Conical(RotY(0.0), 0.1, 1.0 .. 5.0)
    x4 = S.FourPosition(0, 0.05, 0, 2.0)
    
    p_const = Profiles.Constant(42.0)
    @test p_const(geom, x4) == 42.0
    
    p_axial = Profiles.Axial(s -> s^2)
    @test p_axial(geom, x4) ≈ 4.0
    
    coords = S.natural_coords(geom, x4)
    p_trans = Profiles.Transverse(η -> 2η)
    @test p_trans(geom, x4) ≈ 2 * coords.η
    
    r = norm(@swiz x4.xyz)
    p_radial = Profiles.Radial(r -> 3r)
    @test p_radial(geom, x4) ≈ 3 * r
    
    p_prod = Profiles.AxialTransverse(s -> s^2, η -> 3η)
    @test p_prod(geom, x4) ≈ 4.0 * (3 * coords.η)
    
    p_nat = Profiles.Natural(c -> c.z + c.η)
    @test p_nat(geom, x4) ≈ coords.z + coords.η
    
    p_raw = Profiles.Raw((g, x4) -> dot(S.geometry_axis(g), SVector(x4.x, x4.y, x4.z)))
    @test p_raw(geom, x4) ≈ 2.0
    
    p_base = Profiles.Constant(10.0)
    p_mod = Profiles.Modified(p_base, (g, x4, v) -> 2v)
    @test p_mod(geom, x4) == 20.0
end

@testitem "LinearInterp profile" begin
    import Synchray as S
    
    li = Profiles.LinearInterp(((1.0, 10.0), (3.0, 30.0), (5.0, 50.0)))

    # Auto-sorting: provide unsorted points
    li_unsorted = Profiles.LinearInterp(((5.0, 50.0), (1.0, 10.0), (3.0, 30.0)))
    @test li_unsorted == li  # Should be equal after sorting
    
    # Flat value before first point
    @test li(0.5) == 10.0
    @test li(-1.0) == 10.0
    
    # Exact values at points
    @test li(1.0) == 10.0
    @test li(3.0) == 30.0
    @test li(5.0) == 50.0
    
    # Linear interpolation between points
    @test li(2.0) == 20.0  # Midpoint between 1.0 and 3.0
    @test li(1.5) == 15.0  # Quarter way
    @test li(4.0) == 40.0  # Midpoint between 3.0 and 5.0
    
    # Flat value after last point
    @test li(6.0) == 50.0
    @test li(10.0) == 50.0
    
    # Single point case
    li_single = Profiles.LinearInterp(((2.0, 100.0),))
    @test li_single(0.0) == 100.0
    @test li_single(2.0) == 100.0
    @test li_single(5.0) == 100.0
    
    # Two points case
    li_two = Profiles.LinearInterp(((0.0, 0.0), (10.0, 100.0)))
    @test li_two(-1.0) == 0.0
    @test li_two(0.0) == 0.0
    @test li_two(5.0) == 50.0
    @test li_two(10.0) == 100.0
    @test li_two(15.0) == 100.0
end

@testitem "LinearInterp with Axial profile" begin
    import Synchray as S
    using Synchray.Geometries

    geom = Geometries.Conical(RotY(0.0), 0.1, 1.0 .. 5.0)

    li = Profiles.LinearInterp(((1.0, 100.0), (3.0, 200.0), (5.0, 150.0)))
    p_axial = Profiles.Axial(li)

    x4_at_2 = S.FourPosition(0, 0.05, 0, 2.0)
    @test p_axial(geom, x4_at_2) ≈ 150.0  # Interpolated between 100 and 200

    x4_at_4 = S.FourPosition(0, 0.05, 0, 4.0)
    @test p_axial(geom, x4_at_4) ≈ 175.0  # Interpolated between 200 and 150
end

@testitem "RigidRotation profile" begin
    import Synchray as S
    using Synchray.Geometries

    geom = Geometries.Conical(RotY(0.0), 0.1, 1.0 .. 10.0)

    # RigidRotation: β = β_ref × (ρ / ρ_ref)
    β_ref = 0.1
    ρ_ref = 2.0
    p = Profiles.RigidRotation(β_ref, ρ_ref)

    @testset "β scales linearly with ρ" begin
        # At ρ = ρ_ref: β = β_ref
        x4_at_ref = S.FourPosition(0.0, ρ_ref, 0.0, 5.0)  # ρ = 2.0
        @test p(geom, x4_at_ref) ≈ β_ref

        # At ρ = 2 × ρ_ref: β = 2 × β_ref
        x4_at_2ref = S.FourPosition(0.0, 2*ρ_ref, 0.0, 5.0)  # ρ = 4.0
        @test p(geom, x4_at_2ref) ≈ 2 * β_ref

        # At ρ = 0.5 × ρ_ref: β = 0.5 × β_ref
        x4_at_half = S.FourPosition(0.0, 0.5*ρ_ref, 0.0, 5.0)  # ρ = 1.0
        @test p(geom, x4_at_half) ≈ 0.5 * β_ref
    end

    @testset "At ρ = 0: β = 0" begin
        x4_on_axis = S.FourPosition(0.0, 0.0, 0.0, 5.0)
        @test p(geom, x4_on_axis) ≈ 0.0
    end

    @testset "Different z, same ρ gives same result" begin
        # ρ depends only on distance from axis, not on z
        x4_z5 = S.FourPosition(0.0, ρ_ref, 0.0, 5.0)
        x4_z8 = S.FourPosition(0.0, ρ_ref, 0.0, 8.0)
        x4_z2 = S.FourPosition(0.0, ρ_ref, 0.0, 2.0)

        @test p(geom, x4_z5) ≈ p(geom, x4_z8)
        @test p(geom, x4_z5) ≈ p(geom, x4_z2)
        @test p(geom, x4_z5) ≈ β_ref
    end
end

@testitem "RigidRotation profile with non-z-aligned axis" begin
    import Synchray as S
    using Synchray.Geometries

    geom_x = Geometries.Conical(RotY(π/2), 0.1, 1.0 .. 10.0)

    β_ref = 0.2
    ρ_ref = 1.0
    p = Profiles.RigidRotation(β_ref, ρ_ref)

    @testset "ρ measured from x-axis" begin
        # Point at (5, 0, 1): distance from x-axis is 1
        x4_rho1 = S.FourPosition(0.0, 5.0, 0.0, 1.0)
        @test p(geom_x, x4_rho1) ≈ β_ref

        # Point at (5, 0, 2): distance from x-axis is 2
        x4_rho2 = S.FourPosition(0.0, 5.0, 0.0, 2.0)
        @test p(geom_x, x4_rho2) ≈ 2 * β_ref

        # Point at (5, 1, 1): distance from x-axis is √2
        x4_rho_sqrt2 = S.FourPosition(0.0, 5.0, 1.0, 1.0)
        @test p(geom_x, x4_rho_sqrt2) ≈ √2 * β_ref
    end

    @testset "On-axis gives zero" begin
        # Point on x-axis: (5, 0, 0)
        x4_on_axis = S.FourPosition(0.0, 5.0, 0.0, 0.0)
        @test p(geom_x, x4_on_axis) ≈ 0.0 atol=4eps()
    end
end

@testitem "CombinedVelocity" begin
    import Synchray as S
    using Synchray.Geometries, Synchray.Directions, Synchray.Profiles

    geom = Geometries.Conical(RotY(0.0), 0.1, 1.0 .. 10.0)

    @testset "VelocitySpec addition creates CombinedVelocity" begin
        v1 = S.VelocitySpec(Directions.Radial(), S.beta, Profiles.Constant(0.5))
        v2 = S.VelocitySpec(Directions.Toroidal(), S.beta, Profiles.Constant(0.3))

        combined = v1 + v2
        @test combined isa S.CombinedVelocity
        @test combined.v1 === v1
        @test combined.v2 === v2
    end

    @testset "Lab-frame β vector addition with hardcoded values" begin
        # Position (1, 0, 5) with z-axis cone:
        # - r = (1, 0, 5), |r| = √26
        # - e_r (radial from origin) = (1/√26, 0, 5/√26)
        # - e_φ (toroidal around z-axis) = (0, 1, 0)
        #
        # With β_r = 0.3, β_φ = 0.4:
        # - βv_r = 0.3 × (1/√26, 0, 5/√26)
        # - βv_φ = 0.4 × (0, 1, 0)
        # - βv_total = (0.3/√26, 0.4, 1.5/√26)
        # - |β_total|² = 0.09/26 + 0.16 + 2.25/26 = 0.09 + 0.16 = 0.25
        # - |β_total| = 0.5
        # - γ = 1/√(1-0.25) = 2/√3

        β_r = 0.3
        β_φ = 0.4
        v_radial = S.VelocitySpec(Directions.Radial(), S.beta, Profiles.Constant(β_r))
        v_toroidal = S.VelocitySpec(Directions.Toroidal(), S.beta, Profiles.Constant(β_φ))
        combined = v_radial + v_toroidal

        x4 = S.FourPosition(0.0, 1.0, 0.0, 5.0)
        u_combined = S.four_velocity(combined, geom, x4)

        βv_combined = @swiz(u_combined.xyz) / u_combined.t

        @test βv_combined[1] ≈ 0.3 / √26  # x component
        @test βv_combined[2] ≈ 0.4             # y component
        @test βv_combined[3] ≈ 1.5 / √26  # z component

        @test norm(βv_combined) ≈ 0.5
        @test u_combined.t ≈ 2 / √3  # γ = 2/√3 ≈ 1.1547
    end

    @testset "CombinedVelocity with RigidRotation" begin
        β_r = 0.9
        β_φ_ref = 0.1
        ρ_ref = 1.0

        v_radial = S.VelocitySpec(Directions.Radial(), S.beta, Profiles.Constant(β_r))
        v_rotation = S.VelocitySpec(Directions.Toroidal(), S.beta, Profiles.RigidRotation(β_φ_ref, ρ_ref))

        combined = v_radial + v_rotation

        # At ρ = ρ_ref: β_φ = β_φ_ref
        x4_at_ref = S.FourPosition(0.0, ρ_ref, 0.0, 5.0)
        u_at_ref = S.four_velocity(combined, geom, x4_at_ref)
        βv_at_ref = @swiz(u_at_ref.xyz) / u_at_ref.t
        @test norm(βv_at_ref) ≈ √(β_r^2 + β_φ_ref^2) atol=1e-10

        # At ρ = 2 × ρ_ref: β_φ = 2 × β_φ_ref
        x4_at_2ref = S.FourPosition(0.0, 2*ρ_ref, 0.0, 5.0)
        u_at_2ref = S.four_velocity(combined, geom, x4_at_2ref)
        βv_at_2ref = @swiz(u_at_2ref.xyz) / u_at_2ref.t
        @test norm(βv_at_2ref) ≈ √(β_r^2 + (2*β_φ_ref)^2) atol=1e-10
    end

    @testset "Full computation with unitful CombinedVelocity" begin
        using UnitfulAstro: pc

        β_r = 0.3
        β_φ_ref = 0.4
        ρ_ref_unitful = 1.0pc

        v_radial = S.VelocitySpec(Directions.Radial(), S.beta, Profiles.Constant(β_r))
        v_rotation = S.VelocitySpec(Directions.Toroidal(), S.beta, Profiles.RigidRotation(β_φ_ref, ρ_ref_unitful))
        combined = v_radial + v_rotation

        # Strip units (as happens during actual computation)
        combined_stripped = S.to_code_units(combined)

        geom = S.Geometries.Conical(; rotation_local_to_lab=RotY(0.0), φj=0.1, z=1.0 .. 10.0)

        # Position with unitful coordinates, then convert to code units
        # At x = 1 pc from axis (ρ = ρ_ref), β_φ = β_φ_ref
        x4_unitful = S.FourPosition(0.0, 1.0, 0.0, 5.0) * pc
        x4_code = S._u_to_code(x4_unitful, S.UCTX.L0)

        u = S.four_velocity(combined_stripped, geom, x4_code)
        βv = @swiz(u.xyz) / u.t

        # Position (1, 0, 5) with z-axis cone:
        # - e_r (radial from origin) = (1/√26, 0, 5/√26)
        # - e_φ (toroidal around z-axis) = (0, 1, 0)
        # Expected: βv = 0.3 × e_r + 0.4 × e_φ = (0.3/√26, 0.4, 1.5/√26)
        @test βv[1] ≈ 0.3 / √26 atol=1e-10
        @test βv[2] ≈ 0.4 atol=1e-10
        @test βv[3] ≈ 1.5 / √26 atol=1e-10
        @test norm(βv) ≈ 0.5 atol=1e-10
    end
end

@testitem "DoublePowerLaw profile" begin
    import Synchray as S

    pl = S.DoublePowerLaw(1.0, 4.0; val0=1.0, s0=4.0)
    @test pl(0.0) == 0
    @test (@inferred pl(2.0)) ≈ 16/33
    @test pl(4.0) ≈ 1/2
    @test pl(8.0) ≈ 2/33
    # peak location s0 * (exp1/exp2)^(1/(exp1+exp2))
    @test pl(4.0 * (1/4)^(1/5)) ≈ maximum(pl, range(0, 50, length=10_000)) rtol=1e-5

    plp = S.prepare_for_computations(pl)
    @test (@inferred plp(2.0)) ≈ 16/33
    @test plp(8.0) ≈ 2/33

    pl32 = S.to_float_type(Float32, pl)
    @test (@inferred pl32(2f0)) isa Float32
    @test pl32(2f0) ≈ 16/33

    # zero for s ≤ 0, like PowerLaw, with non-integer exponents (no power of a negative base)
    @testset for (e1, e2) in ((1.5, 2.0), (1.3, 2.7))
        pln = S.DoublePowerLaw(e1, e2; val0=10.0, s0=2.0)
        @testset for p in (pln, S.prepare_for_computations(pln))
            @test p(-1.0) == 0
            @test p(0.0) == 0
            @test p(1.0) > 0
        end
        @test S.to_float_type(Float32, S.prepare_for_computations(pln))(-1f0) === 0f0
    end
end

@testitem "is_time_independent" begin
    import Synchray as S

    pl = S.PowerLaw(-2; val0=1.0, s0=1.0)
    axial = Profiles.Axial(pl)
    knot = Patterns.EllipsoidalKnot(; x_c0=S.FourPosition(0.0, 0.0, 0.0, 2.0), u=S.FourVelocity(SVector(0.0, 0.0, 0.5)),
        sizing=Patterns.FixedSizing(0.2, 0.5), profile=Patterns.GaussianBump(2.0))
    nozzle = Patterns.PrecessingNozzle(; θ_precession=0.02, θ_nozzle=0.005, period=50.0, β_flow=0.99, profile=Patterns.TophatBump(10.0))
    raw_static = Profiles.Raw(S.TimeIndependent((geom, x4) -> 1 + x4.x^2))
    raw = Profiles.Raw((geom, x4) -> 1 + x4.x^2)
    double(geom, x4, v) = 2v
    cone = Geometries.Conical(; rotation_local_to_lab=RotY(0.0), φj=0.05, z=1e-3..10)
    ball = Geometries.Ball(Geometries.InertialWorldline(S.FourPosition(0.0, 0.0, 0.0, 2.0), S.FourVelocity(SVector(0.0, 0.0, 0.5))), 1.0)
    region(; ne=axial, geometry=cone, electrons=S.PowerLawElectrons(; p=2.5, γmin=1)) = S.EmissionRegion(; geometry,
        velocity=S.VelocitySpec(Directions.Axial(), Profiles.Constant(2.0)),
        emission=S.SynchrotronEmission(; B=S.BFieldSpec(axial, Directions.Axial(), identity), electrons = ne => electrons))

    @test raw_static(nothing, S.FourPosition(0.0, 2.0, 0.0, 0.0)) == 5

    @test all(S.is_time_independent, (
        axial, Profiles.Constant(1.0), Profiles.Radial(pl), Profiles.Transverse(η -> exp(-η^2)), Profiles.AxialTransverse(pl, η -> exp(-η^2)),
        Profiles.Natural(c -> c.z), Profiles.RigidRotation(β_ref=0.1, ρ_ref=1.0), raw_static,
        Profiles.Modified(axial, S.TimeIndependent(double)),
        region(), region(; ne=raw_static), region(; electrons=S.ThermalElectrons(Profiles.Constant(10.0))),
        region(; electrons=S.BrokenPowerLaw(S.PowerLawElectrons; γmin=1, p_low=2.0, p_high=3.0, γ_break=Profiles.Constant(1e3))),
        S.CombinedMedium(region(), region()),
    ))
    @test !any(S.is_time_independent, (
        knot, nozzle, double, raw, ball,
        Profiles.Modified(axial, knot), Profiles.Modified(axial, nozzle), Profiles.Modified(axial, double),
        Profiles.Modified(raw, S.TimeIndependent(double)),
        Profiles.Modified(Profiles.Modified(axial, knot), S.TimeIndependent(double)),
        region(; ne=Profiles.Modified(axial, knot)), region(; ne=raw), region(; geometry=ball),
        region(; electrons=S.ThermalElectrons(raw)),
        region(; electrons=S.BrokenPowerLaw(S.PowerLawElectrons; γmin=1, p_low=2.0, p_high=3.0, γ_break=raw)),
        S.EmissionRegion(; geometry=cone, emission=S.PeakedEmission(; S=raw, α=Profiles.Constant(1.0), ν₀=1.0, σ=1.0)),
        S.CombinedMedium(region(), region(; ne=Profiles.Modified(axial, nozzle))),
    ))

    # compile-time constant: GR engines branch on it
    @test (@inferred S.is_time_independent(region(; ne=Profiles.Modified(axial, knot)))) === false
    @test (@inferred S.is_time_independent(region(; ne=raw_static))) === true
end
