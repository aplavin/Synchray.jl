@testitem "I contribution profiles" begin
	import Synchray as S

	# Simple, constant-coefficient medium: UniformSlab.
	L = 3.0
	j0 = 0.7
	a0 = 1.3
	slab = S.UniformSlab(0.0..L, S.FourVelocity(SVector(0.0, 0.0, 0.0)), j0, a0)

	ray = S.RayZ(; x0=S.FourPosition(0.0, 0.0, 0.0, 0.0), k=2.0, nz=2048)

	prof = S.ray_contribution_profile(slab, ray)
	Iν = @inferred S.render(ray, slab, S.Intensity())
	τ = S.render(ray, slab, S.OpticalDepth())

	# stationary slab, δ=1: τ = a0·L = 3.9; Iν = (j0/a0)(1-e^{-a0 L})
	@test Iν ≈ 0.528 rtol=1e-2
	@test τ ≈ 3.9 rtol=1e-2
	@test sum(prof.Δτ) ≈ τ rtol=2e-3
	@test sum(prof.dIν_to_obs) ≈ Iν rtol=2e-3

	@testset "Midpoint cells, nz=$nz" for nz in (1, 2, 8)
		ray_cells = @set ray.nz = nz
		profile = S.ray_contribution_profile(slab, ray_cells)
		@test length(profile) == nz
		@test all(s -> 0 < s < L, profile.s)
		@test sum(profile.Δs) ≈ L
		@test sum(profile.Δτ) ≈ a0 * L
		@test first(profile.s) ≈ L / (2nz)
		@test last(profile.s) ≈ L - L / (2nz)
		@test sum(profile.dIν_to_obs) ≈ S.render(ray_cells, slab)
	end

	@testset "Cells sampled at cell_offset=$o, nz=$nz" for o in (-0.5, 0.25), nz in (1, 8)
		ray_cells = @set ray.nz = nz
		ray_cells = @set ray_cells.cell_offset = o
		profile = S.ray_contribution_profile(slab, ray_cells)
		@test profile.s ≈ ((1:nz) .- 0.5 .+ o) .* (L / nz)
		@test all(≈(L / nz), profile.Δs)
		@test sum(profile.dIν_to_obs) ≈ S.render(ray_cells, slab)
	end

	@testset "missed rays return empty/zero" begin
		R = 1.3
		sphere = S.UniformSphere(; center=S.FourPosition(0.0, 0.0, 0.0, 0.0), radius=R, u0=S.FourVelocity(SVector(0.0, 0.0, 0.0)), jν=1.0, αν=2.0)
		miss_ray = S.RayZ(; x0=S.FourPosition(0.0, 2R, 0.0, 0.0), k=2.0, nz=256)

		prof_miss = S.ray_contribution_profile(sphere, miss_ray)
		@test isempty(prof_miss.s)
		@test isempty(prof_miss.Δτ)
		@test isempty(prof_miss.dIν_to_obs)

		@test S.render(miss_ray, sphere, S.Intensity()) == 0
		@test S.render(miss_ray, sphere, S.OpticalDepth()) == 0
	end
end

@testitem "contribution profiles through a CombinedMedium" begin
	import Synchray as S

	@testset "two stationary balls, I" begin
		fixed(geometry, j, α) = S.EmissionRegion(; geometry, emission=S.FixedEmission(S=j / α, α=α))
		back = fixed(S.Geometries.Ball(S.Geometries.StationaryAtOrigin(), 2.0), 0.7, 1.3)
		front = fixed(S.Geometries.Ball(; center=S.Geometries.InertialWorldline(x0=S.FourPosition(0.0, 0.0, 0.0, 5.0), u=S.FourVelocity(SVector(0.0, 0.0, 0.0))), size=1.0), 1.2, 0.5)
		cm = S.CombinedMedium(back, front)
		ray = S.RayZ(; x0=S.FourPosition(0.0, 0.3, 0.0, 0.0), k=2.0, nz=64)

		profile = @inferred S.ray_contribution_profile(cm, ray)
		@test length(profile) == 128
		@test issorted(profile.s)
		@test profile.component == [fill(1, 64); fill(2, 64)]
		@test all(r -> S.is_inside(cm.objects[r.component], r.x4), profile)
		(pb, pf) = (profile[1:64], profile[65:128])
		# chords L = 2√(R² − 0.3²), τ = αL; I = (j/α)(1 − e^(−τ)), the back one seen through τ_f
		@test sum(pb.Δs) ≈ 2√3.91 rtol=1e-12
		@test sum(pf.Δs) ≈ 2√0.91 rtol=1e-12
		@test sum(pb.Δτ) ≈ 5.14116718265415 rtol=1e-12
		@test last(pb).τ_front ≈ 0.9539392014169457 rtol=1e-12
		@test sum(pb.dIν_to_obs) ≈ 0.2062128379061228 rtol=1e-12
		@test sum(pf.dIν_to_obs) ≈ 1.4754706336306318 rtol=1e-12
		@test sum(profile.dIν_to_obs) ≈ 1.6816834715367546 rtol=1e-12
		@test sum(profile.dIν_to_obs) ≈ S.render(ray, cm) rtol=1e-12

		# crossing only the back ball: its own profile
		ray_back = @set ray.x0 = S.FourPosition(0.0, 1.5, 0.0, 0.0)
		profile_back = S.ray_contribution_profile(cm, ray_back)
		@test all(==(1), profile_back.component)
		@test @delete(profile_back.component) == S.ray_contribution_profile(back, ray_back)
		@test isempty(S.ray_contribution_profile(cm, @set ray.x0 = S.FourPosition(0.0, 3.0, 0.0, 0.0)))
	end

	@testset "two synchrotron balls, differently ordered fields" begin
		sphere(z, u0, B0; Cj=0.7) = S.UniformSynchrotronSphere(; center=S.FourPosition(0.0, 0.0, 0.0, z), radius=1.0, u0, B0,
			electrons=S.Profiles.Constant(1.0) => S.ScalingLawElectrons(; p=2.5, Cj, Ca=1.5))
		back = sphere(0.0, S.FourVelocity(SVector(0.0, 0.0, 0.0)), SVector(1.0, 0.0, 0.0))
		front = sphere(3.0, S.FourVelocity(SVector(0.2, 0.0, 0.3)), SVector(0.6, 0.6, 0.1))
		cm = S.CombinedMedium(back, front)
		ray = S.RayZ(; x0=S.FourPosition(0.0, 0.2, 0.1, 0.0), k=2.0, nz=50)
		@test S.render(ray, front, S.OpticalDepth()) ≈ 0.41005 rtol=1e-4

		profile = @inferred S.ray_contribution_profile(cm, ray, S.StokesLinear())
		@test length(profile) == 100
		@test profile.component == [fill(1, 50); fill(2, 50)]
		@test sum(profile.dIν_to_obs) ≈ S.render(ray, cm, S.StokesLinear()) rtol=1e-12
		# I: exp(−τ_front), vs the second-order transmission of thin (Δτ < 0.01) rendering steps
		@test sum(S.ray_contribution_profile(cm, ray).dIν_to_obs) ≈ S.render(ray, cm) rtol=1e-5
		# the back ball's contributions = its image through the front ball's absorption alone
		dark_front = sphere(3.0, front.u0, front.B0; Cj=0.0)
		@test sum(profile[1:50].dIν_to_obs) ≈ S.render(ray, S.CombinedMedium(back, dark_front), S.StokesLinear()) rtol=1e-12
		@test sum(profile[51:100].dIν_to_obs) ≈ S.render(ray, front, S.StokesLinear()) rtol=1e-12
	end

	@testset "jet and counter-jet" begin
		jet(θ) = S.EmissionRegion(;
			geometry = S.Geometries.Conical(; rotation_local_to_lab = RotY(θ), φj = 0.1, z = 0.1..20.0),
			velocity = S.VelocitySpec(S.Directions.Radial(), S.gamma, S.Profiles.Constant(1.2)),
			emission = S.SynchrotronEmission(;
				B = S.BFieldSpec(S.Profiles.Axial(S.PowerLaw(-1; val0 = 1.0, s0 = 1.0)), S.Directions.HelicalAT(0.5), identity),
				electrons = S.Profiles.Axial(S.PowerLaw(-2; val0 = 1.0, s0 = 1.0)) => S.ScalingLawElectrons(; p = 2.5, Cj = 1.0, Ca = 0.2)),
		) |> S.prepare_for_computations
		(counterjet, approaching) = (jet(π + 0.05), jet(0.05))
		cm = S.CombinedMedium(counterjet, approaching)
		# x0: through both cones; x0_jet: through the approaching one only
		(x0, x0_jet) = (S.FourPosition(0.0, 0.02, 0.03, 0.0), S.FourPosition(0.0, 2.0, 0.0, 0.0))
		@test S.render(S.RayZ(; x0, k=1.0, nz=64), approaching, S.OpticalDepth()) ≈ 1.0257 rtol=1e-4
		@testset for nz in (1, 64)
			ray = S.RayZ(; x0, k=1.0, nz)
			profile = S.ray_contribution_profile(cm, ray)
			@test length(profile) == 2nz
			@test profile.component == [fill(1, nz); fill(2, nz)]
			@test all(r -> S.is_inside(cm.objects[r.component], r.x4), profile)
			@test sum(profile.dIν_to_obs) ≈ S.render(ray, cm) rtol=1e-5  # thin steps, as above
			@test sum(profile.Δτ) ≈ S.render(ray, cm, S.OpticalDepth()) rtol=1e-12
			@test sum(S.ray_contribution_profile(cm, ray, S.StokesLinear()).dIν_to_obs) ≈ S.render(ray, cm, S.StokesLinear()) rtol=1e-12

			ray_jet = S.RayZ(; x0=x0_jet, k=1.0, nz)
			@test isempty(S.ray_contribution_profile(counterjet, ray_jet))
			@testset for what in (S.Intensity(), S.StokesLinear())
				p = S.ray_contribution_profile(cm, ray_jet, what)
				@test all(==(2), p.component)
				@test @delete(p.component) == S.ray_contribution_profile(approaching, ray_jet, what)
			end
		end
		ray = S.RayZ(; x0, k=1.0, nz=64)
		cm_vec = S.CombinedMedium([counterjet, approaching])
		@test S.ray_contribution_profile(cm_vec, ray) == S.ray_contribution_profile(cm, ray)
		@test S.ray_contribution_profile(cm_vec, ray, S.StokesLinear()) == S.ray_contribution_profile(cm, ray, S.StokesLinear())
	end

	@testset "many component types" begin
		ball(z, source) = S.EmissionRegion(; geometry=S.Geometries.Ball(; center=S.Geometries.InertialWorldline(x0=S.FourPosition(0.0, 0.0, 0.0, z), u=S.FourVelocity(SVector(0.0, 0.0, 0.0))), size=1.0),
			emission=S.FixedEmission(; S=source, α=0.5))
		comps = ntuple(k -> ball(3.0k, isodd(k) ? k : float(k)), 12)  # FixedEmission{Int} and {Float64}
		cm = S.CombinedMedium(comps)
		ray = S.RayZ(; x0=S.FourPosition(0.0, 0.2, 0.0, 0.0), k=2.0, nz=8)
		profile = @inferred S.ray_contribution_profile(cm, ray)
		@test profile.component == repeat(1:12; inner=8)
		@test sum(profile.dIν_to_obs) ≈ S.render(ray, cm) rtol=1e-12
	end
end

@testitem "Stokes contribution profile: uniform slab" begin
	import Synchray as S

	# Baseline configuration: uniform slab with ordered magnetic field
	L = 2.0
	B_ordered = SVector(0.0, 0.5, 0.0)  # Ordered field in y direction
	p = 2.5
	electrons = S.ScalingLawElectrons(; p=p, Cj=1e-3, Ca=1e-5)

	make_medium(; z=0..L, u0=S.FourVelocity(SVector(0,0,0)), B0=B_ordered, electrons=electrons) =
		S.UniformSynchrotronSlab(; z, u0, B0, electrons=S.Profiles.Constant(1.0) => electrons)

	medium = make_medium()
	ray = S.RayZ(; x0=S.FourPosition(0,0,0,0), k=2.0, nz=1_000)

	@testset "Conservation: sum equals full integration" begin
		S_direct = @inferred S.render(ray, medium, S.StokesLinear())
		profile = S.ray_contribution_profile(medium, ray, S.StokesLinear())
		S_sum = sum(profile.dIν_to_obs)

		@test S_sum ≈ S_direct rtol=1e-12
	end

	@testset "Scalar consistency: I matches ray_contribution_profile" begin
		profile_scalar = S.ray_contribution_profile(medium, ray)
		profile_stokes = S.ray_contribution_profile(medium, ray, S.StokesLinear())
		@test [step.dIν_to_obs.I for step in profile_stokes] ≈ profile_scalar.dIν_to_obs rtol=1e-5
	end

	@testset "Physical validity" begin
		profile = S.ray_contribution_profile(medium, ray, S.StokesLinear())
		for step in profile
			@test step.dIν_to_obs.I ≥ 0
			pol_frac_sq = (step.dIν_to_obs.Q^2 + step.dIν_to_obs.U^2) / (step.dIν_to_obs.I^2 + 1e-20)
			@test pol_frac_sq ≤ 1.0 + 1e-6
		end
	end

	@testset "Midpoint cells, nz=$nz" for nz in (1, 2, 8)
		ray_min = S.RayZ(; x0=S.FourPosition(0,0,0,0), k=2.0, nz)
		profile = S.ray_contribution_profile(medium, ray_min, S.StokesLinear())
		profile_scalar = S.ray_contribution_profile(medium, ray_min)
		@test length(profile) == nz
		@test profile.s == profile_scalar.s
		@test profile.Δs == profile_scalar.Δs
		@test sum(profile.Δs) ≈ L

		S_direct = S.render(ray_min, medium, S.StokesLinear())
		S_sum = sum(profile.dIν_to_obs)
		@test S_sum ≈ S_direct rtol=1e-12
	end

	@testset "FullyTangled: zero polarization" begin
		medium_tangled = make_medium(; B0=S.FullyTangled(0.5))
		ray_tangled = S.RayZ(; x0=S.FourPosition(0,0,0,0), k=2.0, nz=500)

		S_direct = S.render(ray_tangled, medium_tangled, S.StokesLinear())
		profile = S.ray_contribution_profile(medium_tangled, ray_tangled, S.StokesLinear())
		S_sum = sum(profile.dIν_to_obs)

		@test S_direct.I ≈ 2.444e-4 rtol=1e-2   # thin: Cj·⟨sin^(7/4)θ⟩·B^(7/4)·ν^(-3/4)·L
		@test abs(S_direct.Q) < 1e-12
		@test abs(S_direct.U) < 1e-12
		@test S_sum ≈ S_direct rtol=1e-12
	end
end


@testitem "Stokes contribution profile: complex geometry" begin
	import Synchray as S

	# EmissionRegion + Conical geometry + Helical field
	# Field orientation varies along the ray path
	θ = 0.1
	region = S.EmissionRegion(
		geometry = S.Geometries.Conical(; rotation_local_to_lab=RotY(θ), φj=0.1, z=0.5..20.0),
		velocity = S.VelocitySpec(S.Directions.Axial(), S.gamma, S.Profiles.Constant(10)),
		emission = S.SynchrotronEmission(
			B = S.BFieldSpec(
				S.Profiles.Constant(0.5),
				S.Directions.HelicalAT(π/6),
				identity
			),
			electrons = S.Profiles.Constant(1.0) => S.ScalingLawElectrons(; p=2.5, Cj=2e-3, Ca=5e-5),
		),
	)

	ray = S.RayZ(; x0=S.FourPosition(0, 1, 0, 0), k=2.0, nz=500)

	@testset "Conservation with spatially varying field" begin
		profile = S.ray_contribution_profile(region, ray, S.StokesLinear())
		S_sum = sum(profile.dIν_to_obs)
		S_direct = S.render(ray, region, S.StokesLinear())

		@test all(!=(0), S_direct)
		@test S_sum ≈ S_direct rtol=1e-12
	end

	@testset "Conservation, optically thick, nz=$nz" for nz in (1, 7, 500)
		# τ ≈ 3: front steps attenuate in their own field basis, mixing (I,Q,U) of the steps behind
		region_thick = @set region.emission.electrons.model = S.ScalingLawElectrons(; p=2.5, Cj=2e-3, Ca=5e-2)
		ray_n = @set ray.nz = nz
		@test S.render(ray_n, region_thick, S.OpticalDepth()) ≈ 2.971 rtol=1e-3
		S_direct = S.render(ray_n, region_thick, S.StokesLinear())
		@test sum(S.ray_contribution_profile(region_thick, ray_n, S.StokesLinear()).dIν_to_obs) ≈ S_direct rtol=1e-12
	end

	# the density falls along the jet, so the offset changes the pixel
	@testset "Conservation at cell_offset=$o, Ca=$Ca" for o in (-0.3, 0.25), Ca in (0.0, 5e-2)
		obj = @set region.emission = S.SynchrotronEmission(
			B = region.emission.B,
			electrons = S.Profiles.Axial(S.PowerLaw(-2; val0=1.0, s0=1.0)) => S.ScalingLawElectrons(; p=2.5, Cj=2e-3, Ca))
		ray_o = @set ray.cell_offset = o
		S_direct = S.render(ray_o, obj, S.StokesLinear())
		@test !isapprox(S_direct, S.render(ray, obj, S.StokesLinear()); rtol=1e-4)
		@test sum(S.ray_contribution_profile(obj, ray_o, S.StokesLinear()).dIν_to_obs) ≈ S_direct rtol=1e-12
		@test sum(S.ray_contribution_profile(obj, ray_o).Δτ) ≈ S.render(ray_o, obj, S.OpticalDepth()) rtol=1e-12
	end

	@testset "Empty ray returns empty profile" begin
		# Ray far off-axis that misses the conical geometry
		ray_miss = S.RayZ(; x0=S.FourPosition(0, 100, 0, 0), k=2.0, nz=256)
		profile = S.ray_contribution_profile(region, ray_miss, S.StokesLinear())
		@test isempty(profile)
	end
end

@testitem "Stokes contribution profile: attribution, twisted field" begin
	import Synchray as S

	# Slab whose field turns by 1 rad per unit z about the LOS; emits only where `emits(z)`, absorbs everywhere.
	struct TwistedSlab{T,F} <: S.AbstractMedium
		slab::T
		emits::F
	end
	field(obj::TwistedSlab, x4) = RotZ(x4.z) * obj.slab.B0
	S.z_interval(obj::TwistedSlab, ray::S.Ray) = S.z_interval(obj.slab, ray)
	S.four_velocity(obj::TwistedSlab, x4) = S.four_velocity(obj.slab, x4)
	S.coefficients(K, obj::TwistedSlab, x4, k′) = begin
		B = field(obj, x4)
		c = S.field_coefficients(K, S._populations_at(obj.slab.electrons, nothing, x4), B, k′)
		S.with_axis(K, obj.emits(x4.z) ? c : S._scale(c, false, true), B)
	end

	slab = S.UniformSynchrotronSlab(; z=0.0..3.0, u0=S.FourVelocity(SVector(0.1, 0.0, 0.3)),
		B0=SVector(0.9, 0.2, 0.0), electrons=S.Profiles.Constant(1.0) => S.ScalingLawElectrons(; p=2.5, Cj=0.7, Ca=2.5))
	whole = TwistedSlab(slab, Returns(true))
	ray = S.RayZ(; x0=S.FourPosition(0.0, 0.0, 0.0, 0.0), k=2.0, nz=300)
	@test S.render(ray, whole, S.OpticalDepth()) ≈ 1.291 rtol=1e-3

	profile = S.ray_contribution_profile(whole, ray, S.StokesLinear())
	@test sum(profile.dIν_to_obs) ≈ S.render(ray, whole, S.StokesLinear()) rtol=1e-12
	# A region's summed contributions = the image of its emission alone, seen through the whole slab.
	back(z) = z < 1.5
	@testset for region in (back, !back)
		@test sum(filter(r -> region(r.x4.z), profile).dIν_to_obs) ≈ S.render(ray, TwistedSlab(slab, region), S.StokesLinear()) rtol=1e-12
	end
end

@testitem "_stokes_step_affine" begin
	import Synchray as S

	# (M, ΔS) reproduces one polarized rendering step for any input, in both step branches (linear, exponential).
	slab = S.UniformSynchrotronSlab(; z=0.0..2.0, u0=S.FourVelocity(SVector(0.1, 0.0, 0.3)),
		B0=SVector(0.9, 0.2, 0.0), electrons=S.Profiles.Constant(1.3) => S.ScalingLawElectrons(; p=2.5, Cj=0.7, Ca=0.3))
	st = S.RayState(S.RayZ(; x0=S.FourPosition(0.0, 0.0, 0.0, 0.0), k=2.0, nz=1))
	x4 = S.FourPosition(0.0, 0.0, 0.0, 1.0)
	p = S.medium_at(slab, x4)
	u = S.four_velocity(p)
	(c, B′) = S.invariant_coefficients(S.LinearlyPolarized(), p, S.lorentz_unboost(u, st.k), st.ν_ref)
	R = S.field_basis_rotation(u, st, B′)
	@testset for Δλ in (1e-4, 0.5)
		(; M, ΔS) = @inferred S._stokes_step_affine(S.StokesIQU, c, R, Δλ)
		@test !isdiag(M)  # field basis ≠ camera basis: (I,Q,U) mix
		@testset for S_in in (S.StokesIQU(0.0, 0.0, 0.0), S.StokesIQU(1.0, 0.3, -0.5), S.StokesIQU(2.0, -1.0, 0.7))
			@test M * S_in + ΔS ≈ S._integrate_ray_step(S.AccValue{S.StokesLinear}(S_in), slab, x4, st, Δλ).value rtol=1e-14
		end
	end
end

@testitem "step_contribution" begin
	import Synchray as S

	# stationary ball with constant (j, α) = (0.7, 1.3); ν = 2, Δλ = 0.05 ⇒ Δτ = 0.13 (exponential branch)
	ball = S.EmissionRegion(geometry=S.Geometries.Ball(S.Geometries.StationaryAtOrigin(), 5.0), emission=S.FixedEmission(S=0.7 / 1.3, α=1.3))
	st = S.RayState(S.RayZ(; x0=S.FourPosition(0.0, 0.0, 0.0, 0.0), k=2.0, nz=1))
	c = @inferred S.step_contribution(ball, S.FourPosition(0.0, 0.0, 0.0, 2.0), st, 0.05)
	@test c.Δτ ≈ 0.13
	@test c.dIinv_source ≈ 0.06564092181200544
	# equals one rendering step from zero intensity
	@test c.dIinv_source ≈ S._integrate_ray_step(S.AccValue{S.Intensity}(0.0), ball, S.FourPosition(0.0, 0.0, 0.0, 2.0), st, 0.05).value
end

@testitem "attenuate_to_observer" begin
	import Synchray as S

	p = S.attenuate_to_observer(S.StructArray(; s=[1, 2, 3], Δτ=[0.1, 0.2, 0.3], dIinv_source=[1.0, 2.0, 3.0]))
	@test p.s == [1, 2, 3]
	@test p.τ_front ≈ [0.5, 0.3, 0.0]
	@test p.dIν_to_obs ≈ [0.6065306597126334, 1.4816364413634358, 3.0]
end

@testitem "Stokes() contribution profile: twisted field with Faraday rotation and conversion" begin
	import Synchray as S

	# moving slab whose comoving field turns by 1 rad per unit z; emits only where `emits(z)`, absorbs and rotates everywhere
	struct TwistedPolarizedSlab{T,F} <: S.AbstractMedium
		slab::T
		emits::F
	end
	S.z_interval(obj::TwistedPolarizedSlab, ray::S.Ray) = S.z_interval(obj.slab, ray)
	S.four_velocity(obj::TwistedPolarizedSlab, x4) = obj.slab.u0
	S.coefficients(K::S.Polarized, obj::TwistedPolarizedSlab, x4, k′) =
		S.with_axis(K, S._scale(S.frequency(k′) * obj.slab.coeffs, obj.emits(x4.z), true), RotZ(x4.z) * obj.slab.b)

	slab = S.UniformPolarizedSlab(; z=0.0..3.0, u0=S.FourVelocity(SVector(0.1, 0.0, 0.3)), b=SVector(0.9, 0.2, 0.0),
		coeffs=S.PolarizedCoefficients(1.0, 0.6, -0.1, 0.8, 0.4, 0.1, 0.5, 3.0))
	whole = TwistedPolarizedSlab(slab, Returns(true))
	back(z) = z < 1.5
	@testset "nz = $nz" for nz in (1, 7, 300)
		ray = S.RayZ(; x0=S.FourPosition(0.0, 0.0, 0.0, 0.0), k=2.0, nz)
		profile = S.ray_contribution_profile(whole, ray, S.Stokes())
		@test eltype(profile.dIν_to_obs) == S.StokesParams{Float64}
		s = S.render(ray, whole, S.Stokes())
		@test all(x -> abs(x) > 1e-3 * s.I, s)
		@test sum(profile.dIν_to_obs) ≈ s rtol=1e-12
		# a region's summed contributions = the image of its emission alone, seen through the whole slab
		nz > 1 && @testset for region in (back, !back)
			@test sum(filter(r -> region(r.x4.z), profile).dIν_to_obs) ≈ S.render(ray, TwistedPolarizedSlab(slab, region), S.Stokes()) rtol=1e-12
		end
	end

	# (M, ΔS) reproduces one rendering step for any input, in the thin and exact branches
	st = S.RayState(S.RayZ(; x0=S.FourPosition(0.0, 0.0, 0.0, 0.0), k=2.0, nz=1))
	x4 = S.FourPosition(0.0, 0.0, 0.0, 1.0)
	p = S.medium_at(whole, x4)
	u = S.four_velocity(p)
	(c, b′) = S.invariant_coefficients(S.Polarized(), p, S.lorentz_unboost(u, st.k), st.ν_ref)
	R = S.field_basis_rotation(u, st, b′)
	@testset for Δλ in (1e-4, 0.5)
		(; M, ΔS) = @inferred S._stokes_step_affine(S.StokesParams, c, R, Δλ)
		@test M isa SMatrix{4,4,Float64}
		@testset for S_in in (S.StokesParams(0.0, 0.0, 0.0, 0.0), S.StokesParams(1.0, 0.3, -0.5, 0.2), S.StokesParams(2.0, -1.0, 0.7, -0.4))
			@test M * S_in + ΔS ≈ S._integrate_ray_step(S.AccValue{S.Stokes}(S_in), whole, x4, st, Δλ).value rtol=1e-14
		end
	end
end
