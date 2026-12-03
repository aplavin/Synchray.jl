@testitem "CombinedMedium" begin
    import Synchray as S
    using RectiGrids

    # Three non-overlapping stationary ellipsoids at increasing z (back-to-front)
    ell_A = S.MovingUniformEllipsoid(
        center=S.FourPosition(0, 0, 0, 3.0),
        sizes=SVector(1.0, 1.0, 0.5),
        u0=S.FourVelocity(SVector(0.0, 0.0, 0.0)),
        jν=0.7, αν=1.3,
    )
    ell_B = S.MovingUniformEllipsoid(
        center=S.FourPosition(0, 0, 0, 6.0),
        sizes=SVector(0.8, 0.8, 0.6),
        u0=S.FourVelocity(SVector(0.0, 0.0, 0.0)),
        jν=1.2, αν=0.5,
    )
    ell_C = S.MovingUniformEllipsoid(
        center=S.FourPosition(0, 0, 0, 10.0),
        sizes=SVector(0.7, 0.7, 0.4),
        u0=S.FourVelocity(SVector(0.0, 0.0, 0.0)),
        jν=0.9, αν=0.8,
    )

    xs = range(-1.5..1.5, 32)
    cam = S.CameraOrtho(; xys=grid(SVector, xs, xs), nz=512, ν=2, t=0)

    @testset "single-object passthrough" begin
        cm1 = S.CombinedMedium(ell_A)
        @test S.render(cam, cm1) ≈ S.render(cam, ell_A)
        @test S.render(cam, cm1, S.OpticalDepth()) ≈ S.render(cam, ell_A, S.OpticalDepth())
    end

    @testset "two objects — all modes" begin
        cm = S.CombinedMedium(ell_A, ell_B)  # A is back (lower z), B is front

        # OpticalDepth: additive for non-overlapping objects
        img_τ_A = S.render(cam, ell_A, S.OpticalDepth())
        img_τ_B = S.render(cam, ell_B, S.OpticalDepth())
        img_τ_cm = S.render(cam, cm, S.OpticalDepth())
        @test img_τ_cm ≈ img_τ_A .+ img_τ_B rtol=2e-3

        # Intensity: back object A attenuated by front object B
        img_I_A = S.render(cam, ell_A)
        img_I_B = S.render(cam, ell_B)
        img_I_cm = S.render(cam, cm)
        @test img_I_cm ≈ img_I_A .* exp.(.-img_τ_B) .+ img_I_B rtol=2e-3

        # SpectralIndex: frequency-independent j, α → α_spec = 0
        img_α = S.render(cam, cm, S.SpectralIndex())
        @test all(x -> isnan(x) || abs(x) < 1e-5, img_α)

        # Tuple combos
        img_I_τ = S.render(cam, cm, (S.Intensity(), S.OpticalDepth()))
        @test getindex.(img_I_τ, 1) ≈ img_I_cm
        @test getindex.(img_I_τ, 2) ≈ img_τ_cm

        img_I_α = S.render(cam, cm, (S.Intensity(), S.SpectralIndex()))
        @test getindex.(img_I_α, 1) ≈ img_I_cm
    end

    @testset "three objects" begin
        cm = S.CombinedMedium(ell_A, ell_B, ell_C)  # back-to-front order

        # τ is additive
        img_τ_A = S.render(cam, ell_A, S.OpticalDepth())
        img_τ_B = S.render(cam, ell_B, S.OpticalDepth())
        img_τ_C = S.render(cam, ell_C, S.OpticalDepth())
        img_τ_cm = S.render(cam, cm, S.OpticalDepth())
        @test img_τ_cm ≈ img_τ_A .+ img_τ_B .+ img_τ_C rtol=2e-3

        # Intensity: layered attenuation A→B→C
        img_I_A = S.render(cam, ell_A)
        img_I_B = S.render(cam, ell_B)
        img_I_C = S.render(cam, ell_C)
        img_I_cm = S.render(cam, cm)
        @test img_I_cm ≈ img_I_A .* exp.(.-img_τ_B .- img_τ_C) .+ img_I_B .* exp.(.-img_τ_C) .+ img_I_C rtol=2e-3

        @test isbits(cm)
    end

    @testset "missed rays" begin
        xs_far = range(10.0..12.0, 8)
        cam_far = S.CameraOrtho(; xys=grid(SVector, xs_far, xs_far), nz=128, ν=2, t=0)
        cm = S.CombinedMedium(ell_A, ell_B)
        @test all(==(0), S.render(cam_far, cm))
        @test all(==(0), S.render(cam_far, cm, S.OpticalDepth()))
        @test all(isnan, S.render(cam_far, cm, S.SpectralIndex()))
    end

    @testset "ray hitting only one object" begin
        # ell_A has radius 1.0 in x,y; ell_B has 0.8 — camera at x≈0.9 hits A but misses B
        xs_partial = range(0.85..0.95, 4)
        ys_partial = range(-0.05..0.05, 4)
        cam_partial = S.CameraOrtho(; xys=grid(SVector, xs_partial, ys_partial), nz=512, ν=2, t=0)
        cm = S.CombinedMedium(ell_A, ell_B)
        @test S.render(cam_partial, cm) ≈ S.render(cam_partial, ell_A) rtol=1e-4
        @test S.render(cam_partial, cm, S.OpticalDepth()) ≈ S.render(cam_partial, ell_A, S.OpticalDepth()) rtol=1e-4
    end

    @testset "moving ellipsoids" begin
        ell_mov1 = S.MovingUniformEllipsoid(
            center=S.FourPosition(0, 0, 0, 2.0),
            sizes=SVector(0.5, 0.5, 0.5),
            u0=S.FourVelocity(SVector(0.0, 0.0, 0.3)),
            jν=1.0, αν=0.5,
        )
        ell_mov2 = S.MovingUniformEllipsoid(
            center=S.FourPosition(0, 0, 0, 5.0),
            sizes=SVector(0.5, 0.5, 0.5),
            u0=S.FourVelocity(SVector(0.0, 0.0, -0.2)),
            jν=0.8, αν=0.3,
        )
        cm = S.CombinedMedium(ell_mov1, ell_mov2)
        @test sum(S.render(cam, cm)) ≈ 117.6 rtol=1e-2
    end

    @testset "isbits" begin
        @test isbits(S.CombinedMedium(ell_A, ell_B))
        @test isbits(S.CombinedMedium(ell_A, ell_B, ell_C))
    end

    @testset "vector of objects matches tuple" begin
        cm_tuple = S.CombinedMedium(ell_A, ell_B, ell_C)
        cm_vec = S.CombinedMedium([ell_A, ell_B, ell_C])

        @test S.render(cam, cm_vec) ≈ S.render(cam, cm_tuple)
        @test S.render(cam, cm_vec, S.OpticalDepth()) ≈ S.render(cam, cm_tuple, S.OpticalDepth())
    end
end

@testitem "CombinedMedium: pointwise medium" begin
    import Synchray as S

    fixed(geometry, j, α) = S.EmissionRegion(; geometry, emission=S.FixedEmission(S=j / α, α=α))
    ball(R, j, α) = fixed(S.Geometries.Ball(S.Geometries.StationaryAtOrigin(), R), j, α)
    # different component types: stationary ball, and a ball on a moving worldline around z = 8
    back = ball(5.0, 0.7, 1.3)
    front = fixed(S.Geometries.Ball(; center=S.Geometries.InertialWorldline(x0=S.FourPosition(0.0, 0.0, 0.0, 8.0), u=S.FourVelocity(SVector(0.0, 0.0, 0.3))), size=1.0), 1.2, 0.5)
    inner = ball(3.0, 0.2, 0.4)
    cm = S.CombinedMedium(back, front)
    overlapping = (S.CombinedMedium(back, inner), S.CombinedMedium([back, inner]))

    x(z) = S.FourPosition(0.0, 0.0, 0.0, z)
    k′ = S.FourFrequency(2.0, 0.0, 0.0, 2.0)
    coeffs(obj, z) = S.coefficients(S.Unpolarized(), S.medium_at(obj, x(z)), k′)
    @testset "pointwise: first containing component" begin
        @test coeffs(cm, 2.0) == S.UnpolarizedCoefficients(2 * 0.7, 2 * 1.3)
        @test coeffs(cm, 8.0) == S.UnpolarizedCoefficients(2 * 1.2, 2 * 0.5)
        @test S.four_velocity(cm, x(8.0)) == S.four_velocity(front, x(8.0))
        # outside all components: vacuum, in the first component's frame
        @test coeffs(cm, 6.5) == S.UnpolarizedCoefficients(0.0, 0.0)
        @test S.four_velocity(cm, x(6.5)) == S.four_velocity(back, x(6.5))
        @testset for cmo in overlapping
            @test coeffs(cmo, 2.0) == S.UnpolarizedCoefficients(2 * 0.7, 2 * 1.3)
        end
    end

    # component overriding medium_at with its own point type (velocity computed once)
    struct SharedAt{M} <: S.AbstractMedium
        m::M
    end
    struct SharedAtPoint{U,P}
        u::U
        p::P
    end
    S.is_inside(c::SharedAt, x4) = S.is_inside(c.m, x4)
    S.medium_at(c::SharedAt, x4) = SharedAtPoint(S.four_velocity(c.m, x4), S.medium_at(c.m, x4))
    S.four_velocity(q::SharedAtPoint) = q.u
    S.coefficients(K, q::SharedAtPoint, k′) = S.coefficients(K, q.p, k′)
    @testset "state-sharing component" begin
        @testset for cms in (S.CombinedMedium(SharedAt(back), front), S.CombinedMedium(back, SharedAt(front))), z in (2.0, 6.5, 8.0)
            @test (@inferred S.four_velocity(cms, x(z))) === S.four_velocity(cm, x(z))
            @test (@inferred S.coefficients(S.Unpolarized(), S.medium_at(cms, x(z)), k′)) === coeffs(cm, z)
        end
    end

    struct BDir{K} end   # a distinct component type per K
    (::BDir)(b) = SVector(zero(b), b / 2, b)
    @testset "many component types: type-stable, allocation-free" begin
        comp(k) = S.EmissionRegion(;
            geometry=S.Geometries.Ball(; center=S.Geometries.InertialWorldline(x0=x(3.0k), u=S.FourVelocity(SVector(0.0, 0.0, 0.0))), size=1.0),
            emission=S.SynchrotronEmission(B=S.BFieldSpec(S.Profiles.Constant(1.0), S.Directions.Scalar(), BDir{k}()),
                electrons=S.Profiles.Constant(1.0) => S.ScalingLawElectrons(; p=2.5, Cj=1.0, Ca=1e-2))) |> S.prepare_for_computations
        allocs_inside(obj, x4) = (S.is_inside(obj, x4); @allocated S.is_inside(obj, x4))
        coeffs_at(obj, x4, k′) = S.coefficients(S.Unpolarized(), S.medium_at(obj, x4), k′)
        allocs_coeffs(obj, x4, k′) = (coeffs_at(obj, x4, k′); @allocated coeffs_at(obj, x4, k′))
        ray = S.RayZ(; x0=x(0.0), k=2.0, nz=16)
        # past Base's tuple limits: `any` stops inferring at ~6 element types, recursion and `foldl` at 33 elements
        @testset for n in (6, 40)
            comps = ntuple(comp, n)
            cmn = S.CombinedMedium(comps)
            @test (@inferred S.is_inside(cmn, x(3.0n))) && !S.is_inside(cmn, x(1.5))
            @test allocs_inside(cmn, x(3.0n)) == 0
            @test (@inferred S.four_velocity(cmn, x(6.0))) === S.four_velocity(comps[2], x(6.0))
            @test (@inferred coeffs_at(cmn, x(6.0), k′)) === coeffs_at(comps[2], x(6.0), k′)
            @test allocs_coeffs(cmn, x(6.0), k′) == 0
            @test (@inferred S.integrate_ray(cmn, ray, S.OpticalDepth())) ≈ sum(c -> S.integrate_ray(c, ray, S.OpticalDepth()), comps)
        end
    end
end

@testitem "CombinedMedium: rays missing the first object" begin
    import Synchray as S
    using RectiGrids

    # Counterjet (back) + jet (front); the camera only sees the jet, so every ray misses the first object.
    jet(θ, electrons, field_dir, wrap) = S.EmissionRegion(;
        geometry = S.Geometries.Conical(; rotation_local_to_lab = RotY(θ), φj = 0.05, z = 0.1..50.0),
        velocity = S.VelocitySpec(S.Directions.Radial(), S.gamma, S.Profiles.Constant(3.0)),
        emission = S.SynchrotronEmission(;
            B = S.BFieldSpec(S.Profiles.Axial(S.PowerLaw(-1.0; val0 = 1.0, s0 = 1.0)), field_dir, wrap),
            electrons = S.Profiles.Axial(S.PowerLaw(-2.0; val0 = 1.0, s0 = 1.0)) => electrons),
    ) |> S.prepare_for_computations
    cam = S.CameraOrtho(; xys = grid(SVector, range(0.5..4, 12), range(-0.2..0.2, 5)), nz = 64, ν = 1.0, t = 0.0)

    iso = S.ScalingLawElectrons(; p = 2.5, Cj = 1.0, Ca = 1.0)
    aniso = S.ScalingLawElectrons(; p = 2.5, pitch=S.AnisotropicPitch(2.0), Cj = 1.0, Ca = 1.0)
    helical = S.Directions.HelicalAT(0.5)
    configs = [
        (iso,   S.Directions.Scalar(), b -> S.FullyTangled(b)),
        (iso,   helical, b -> S.TangledOrderedMixture(b; ordered_fraction = 0.5)),
        (iso,   helical, identity),
        (aniso, helical, b -> S.TangledOrderedMixture(b; ordered_fraction = 0.5)),
        (aniso, helical, identity),
    ]
    @testset for (electrons, field_dir, wrap) in configs, what in (S.StokesLinear(), S.SpectralIndex(), S.OpticalDepth())
        front = jet(0.1, electrons, field_dir, wrap)
        alone = S.render(cam, front, what)
        @test count(x -> all(isfinite, x), alone) > 10
        @test S.render(cam, S.CombinedMedium(jet(π + 0.1, electrons, field_dir, wrap), front), what) ≈ alone rtol=1e-14
    end

    # Root cause: at zero field (e.g. outside a region) coefficients must be exactly 0 with zero ν-derivative.
    k′ = S.photon_k(S.ForwardDiff.Dual(1.0, 1.0), SVector(0.0, 0.0, 1.0))
    b0 = SVector(0.0, 0.0, 0.0)
    fields = [(iso, S.FullyTangled(0.0)), (iso, b0), (iso, S.TangledOrderedMixture(b0; ordered_fraction = 0.5)),
              (aniso, b0), (aniso, S.TangledOrderedMixture(b0; ordered_fraction = 0.5))]
    @testset for (electrons, field) in fields
        (; j, α) = S.field_coefficients(S.Unpolarized(), ((; ne=1.0, model=S.prepare_for_computations(electrons)),), field, k′)
        @test (S.ForwardDiff.value(j), S.ForwardDiff.value(α)) == (0, 0)
        @test (S.ForwardDiff.partials(j)[1], S.ForwardDiff.partials(α)[1]) == (0, 0)
    end
end

@testitem "CombinedMedium: a component with an empty z range" begin
	import Synchray as S
	using RectiGrids

	@testset "empty z: no intersection" begin
		rays = [S.RayZ(; x0=S.FourPosition(0.0, 0.0, 0.0, 0.0), k=1.0, nz=8),
			S.Ray(S.FourPosition(0.0, 0.0, 0.0, 3.0), S.photon_k(1.0, SVector(1.0, 0.0, 0.0)), SVector(0.0, 1.0, 0.0), SVector(0.0, 0.0, 1.0), 8)]  # ⟂ axis
		@testset for g in (S.Geometries.Conical(; rotation_local_to_lab=RotY(0.0), φj=0.1, z=5.0..1.0),
				S.Geometries.Parabolic(; rotation_local_to_lab=RotY(0.0), R_ref=1.0, z_ref=1.0, a=0.5, z=5.0..1.0)), ray in rays
			@test isempty(g.z)
			@test isempty(@inferred S.z_interval(g, ray))
			@test !isempty(S.z_interval((@set g.z = 1.0..5.0), ray))
			@test !S.is_inside(g, S.FourPosition(0.0, 0.0, 0.0, 3.0))
		end
	end

	# an app switches the counter-jet off by its z range, keeping the medium's type
	cone(rotation_local_to_lab, z) = S.Geometries.Conical(; rotation_local_to_lab, φj = 0.1, z)
	parabola(rotation_local_to_lab, z) = S.Geometries.Parabolic(; rotation_local_to_lab, R_ref = 0.3, z_ref = 1.0, a = 0.5, z)
	jet(geometry) = S.EmissionRegion(; geometry,
		velocity = S.VelocitySpec(S.Directions.Radial(), S.gamma, S.Profiles.Constant(1.2)),
		emission = S.SynchrotronEmission(;
			B = S.BFieldSpec(S.Profiles.Axial(S.PowerLaw(-1; val0 = 1.0, s0 = 1.0)), S.Directions.HelicalAT(0.5), identity),
			electrons = S.Profiles.Axial(S.PowerLaw(-2; val0 = 1.0, s0 = 1.0)) => S.ScalingLawElectrons(; p = 2.5, Cj = 1.0, Ca = 0.2)),
	) |> S.prepare_for_computations
	cam = S.CameraOrtho(; xys = grid(SVector, range(-1..3, 9), range(-0.3..0.3, 3)), nz = 32, ν = 1.0, t = 0.0)
	@testset for shape in (cone, parabola)
		approaching = jet(shape(RotY(0.05), 0.1..20.0))
		cm_on = S.CombinedMedium(jet(shape(RotY(π + 0.05), 0.1..20.0)), approaching)
		cm_off = S.CombinedMedium(jet(shape(RotY(π + 0.05), 20.0..0.1)), approaching)
		@test typeof(cm_off) == typeof(cm_on)
		@testset for what in (S.Intensity(), (S.Intensity(), S.SpectralIndex()), (S.Intensity(), S.OpticalDepth()))
			@test isequal(S.render(cam, cm_off, what), S.render(cam, approaching, what))
		end
		# the Stokes basis rotations round differently in the two code paths
		@test S.render(cam, cm_off, S.StokesLinear()) ≈ S.render(cam, approaching, S.StokesLinear()) rtol=1e-14
		# through both cones, and through the approaching one only
		@testset for (uv, n_on) in ((SVector(0.02, 0.03), 64), (SVector(2.0, 0.0), 32))
			ray = S.camera_ray(cam, uv)
			@test length(S.ray_contribution_profile(cm_on, ray)) == n_on
			@test (@inferred S.render(ray, cm_off, S.StokesLinear())) ≈ S.render(ray, approaching, S.StokesLinear()) rtol=1e-14
			@testset for what in (S.Intensity(), S.StokesLinear())
				p = @inferred S.ray_contribution_profile(cm_off, ray, what)
				@test all(==(2), p.component)
				@test @delete(p.component) == S.ray_contribution_profile(approaching, ray, what)
			end
		end
	end
end


@testitem "CombinedMedium: jet and counter-jet at pc in cm, Float32 = Float64" begin
	import Synchray as S
	using RectiGrids

	pc = 3.0856775814913673e18
	knot(axis, factor) = S.Patterns.EllipsoidalKnot(;
		x_c0 = S.FourPosition(3pc * axis.z, 3pc * axis),
		u = S.construct(S.FourVelocity, S.gamma => 10.0, S.direction3 => axis),
		sizing = S.Patterns.FixedSizing(0.3pc, 0.3pc),
		profile = S.Patterns.GaussianBump(factor))
	modified(profile, ::Nothing) = profile
	modified(profile, pattern) = S.Profiles.Modified(profile, pattern)
	# f captured by the field closure, so that `to_float_type` converts it
	region(geometry, dir, kn; f = 0.5) = S.EmissionRegion(; geometry,
		velocity = S.VelocitySpec(dir, S.gamma, S.Profiles.Constant(10.0)),
		emission = S.SynchrotronEmission(;
			B = S.BFieldSpec(modified(S.Profiles.Axial(S.PowerLaw(-1.0; val0 = 0.1, s0 = 1pc)), kn.B), S.Directions.HelicalAT(deg2rad(45)),
				b -> S.TangledOrderedMixture(b; ordered_fraction = f)),
			electrons = modified(S.Profiles.Axial(S.PowerLaw(-2.0; val0 = 1e3, s0 = 1pc)), kn.n) => S.PowerLawElectrons(; p = 2.3, γmin = 1)))
	cone(rot, z) = (S.Geometries.Conical(; rotation_local_to_lab = rot, φj = deg2rad(3), z), S.Directions.Radial())
	parabola(rot, z) = (S.Geometries.Parabolic(; rotation_local_to_lab = rot, R_ref = pc * tan(deg2rad(3)), z_ref = 1pc, a = 0.5, z),
		S.Directions.Streamline())
	θ = deg2rad(60)
	z = 0.01pc .. 30pc
	nopattern = (; n = nothing, B = nothing)
	# viewed along ẑ: the jet extends along x to 30 pc·sin θ = 26 pc; no pixel on the apex
	cam64 = S.CameraOrtho(; xys = grid(SVector, range(-0.6pc, 26.1pc, 16), range(-1.05pc, 1.05pc, 8)), nz = 64, ν = 3e10, t = 0.0)
	cam32 = S.to_float_type(Float32, cam64)
	# a column 1e3 cm from the apex on the counter-jet's side: its rays miss both components, and the zero step
	# evaluates the counter-jet at their origins, where its coefficients overflow Float32
	apex32 = S.to_float_type(Float32, S.CameraOrtho(; xys = grid(SVector, [-1e3], range(-1.05pc, 1.05pc, 8)), nz = 64, ν = 3e10, t = 0.0))
	@testset for shape in (cone, parabola), counterjet in (true, false)
		axis = RotY(θ) * SVector(0.0, 0, 1)
		cm64 = S.CombinedMedium(
			region(shape(RotY(θ + π), counterjet ? z : rightendpoint(z) .. leftendpoint(z))..., nopattern),
			region(shape(RotY(θ), z)..., (; n = knot(axis, 3.0), B = knot(axis, 2.0)))) |> S.prepare_for_computations
		cm32 = S.to_float_type(Float32, cm64)
		img64 = S.render(cam64, cm64)
		img32 = S.render(cam32, cm32)
		@test eltype(img32) == Float32
		# the lit pixels: those whose ray has a point inside a component (sampled every 0.005 pc, the ends excluded)
		hit(ray) = any(obj -> any(s -> S.is_inside(obj, ray.x0 + s * S.direction4(ray)), range(-100pc, 100pc, 40_001)), cm64.objects)
		@test findall(>(0), img64) == findall(uv -> hit(S.camera_ray(cam64, uv)), cam64.xys)
		@test all(isfinite, img32)
		@test img32 ≈ img64 rtol=1e-5
		@test maximum(abs, img32 .- img64) < 1e-5 * maximum(img64)
		@testset for (what, expected) in ((S.Intensity(), 0f0), (S.StokesLinear(), S.StokesIQU(0f0, 0f0, 0f0)),
				(S.OpticalDepth(), 0f0), ((S.Intensity(), S.OpticalDepth()), (0f0, 0f0)))
			img = S.render(apex32, cm32, what)
			@test eltype(img) == typeof(expected)
			@test all(==(expected), img)
		end
		# the spectral index of no intensity: 0/0
		@test all(isequal((0f0, NaN32)), S.render(apex32, cm32, (S.Intensity(), S.SpectralIndex())))
	end
end


@testitem "rays through the apex of a jet with Radial and Streamline flow" begin
	import Synchray as S
	using RectiGrids

	# the flow direction is zero at the apex: the rest frame there
	region(geometry, dir) = S.EmissionRegion(; geometry,
		velocity = S.VelocitySpec(dir, S.gamma, S.Profiles.Constant(5.0)),
		emission = S.SynchrotronEmission(;
			B = S.BFieldSpec(S.Profiles.Axial(S.PowerLaw(-1.0; val0 = 1.0, s0 = 1.0)), S.Directions.HelicalAT(0.5),
				b -> S.TangledOrderedMixture(b; ordered_fraction = 1 / 3)),
			electrons = S.Profiles.Axial(S.PowerLaw(-2.0; val0 = 1.0, s0 = 1.0)) => S.ScalingLawElectrons(; p = 2.5, Cj = 1.0, Ca = 0.2))) |> S.prepare_for_computations
	cone(rot, z) = region(S.Geometries.Conical(; rotation_local_to_lab = rot, φj = 0.05, z), S.Directions.Radial())
	parabola(rot, z) = region(S.Geometries.Parabolic(; rotation_local_to_lab = rot, R_ref = 0.05, z_ref = 1.0, a = 0.5, z), S.Directions.Streamline())
	@test S.four_velocity(cone(RotY(1.0), 0.1 .. 10.0), S.FourPosition(0.0, 0, 0, 0)) == S.FourVelocity(1.0, 0, 0, 0)
	@test S.four_velocity(parabola(RotY(1.0), 0.1 .. 10.0), S.FourPosition(0.0, 0, 0, 0)) == S.FourVelocity(1.0, 0, 0, 0)
	# the centre pixel's ray passes through the apex, and misses the jet seen at 1 rad
	cam = S.CameraOrtho(; xys = grid(SVector, range(-1..9, 11), range(-0.2..0.2, 3)), nz = 16, ν = 1.0, t = 0.0)
	objects(m::S.CombinedMedium) = m.objects
	objects(m) = (m,)
	@testset for shape in (cone, parabola)
		jet = shape(RotY(1.0), 0.1 .. 10.0)
		@testset for medium in (jet, S.CombinedMedium(shape(RotY(1.0 + π), 0.1 .. 10.0), jet), S.CombinedMedium(shape(RotY(1.0 + π), 10.0 .. 0.1), jet))
			img = S.render(cam, medium)
			@test all(isfinite, img)
			@test img[2, 2] == 0
			# the lit pixels: those whose ray has a point inside a component
			hit(ray) = any(obj -> any(s -> S.is_inside(obj, ray.x0 + s * S.direction4(ray)), range(-30, 30, 60_001)), objects(medium))
			@test findall(>(0), img) == findall(uv -> hit(S.camera_ray(cam, uv)), cam.xys)
			@test S.render(cam, medium, S.StokesLinear()) |> img -> all(x -> all(isfinite, x), img)
		end
	end
end
