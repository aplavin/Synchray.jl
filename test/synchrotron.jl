@testmodule Coeffs begin
	import Synchray as S
	# (ν′j, ν′α) of one electron population of density `ne` in the comoving field `field`
	jα(model, ne, field, k′) = let c = S.field_coefficients(S.Unpolarized(), ((; ne, model),), field, k′)
		(c.j, c.α)
	end
end


@testitem "Synchrotron slab scalings" setup=[Coeffs] begin
	import Synchray as S
	using Accessors

	L = 2
	ν = 2.0
	electrons = S.ScalingLawElectrons(; p=3.2, Cj=0.7, Ca=0.0)
	ne0 = 1.3
	B0 = 0.9
	ray = S.RayZ(; x0=S.FourPosition(0, 0, 0, 0), k=ν, nz=4_000)

	cases = (
		S.FourVelocity(SVector(0, 0, 0)),
		S.FourVelocity(SVector(0, 0, 0.3)),
		S.FourVelocity(SVector(0.3, 0, 0.5)),
	)

	@testset for u0 in cases
		δ = S.doppler_factor(u0, SVector(0, 0, 1))
		ν′ = ν / δ

		slab = S.UniformSynchrotronSlab(; z=0..L, u0, B0=S.FullyTangled(B0), electrons=S.Profiles.Constant(ne0) => electrons)

		@testset "optically thin" begin
			I_num = S.render(ray, slab)
			@test I_num > 0
			@test S.render(ray, slab, S.OpticalDepth()) ≈ 0

			k′ = S.photon_k(ν′, SVector(0, 0, 1))
			(j0, _) = Coeffs.jα(electrons, ne0, slab.B0, k′) ./ ν′
			I_exact = j0 * L * (δ^2)
			@test I_num ≈ I_exact rtol=2e-3

			@test S.render(ray, @set slab.electrons.ne.val *= 2) ≈ 2I_num rtol=2e-3
			@test S.render(ray, @set slab.B0 *= 2) ≈ I_num * (2^((electrons.p + 1) / 2)) rtol=2e-3
			@test S.render((@set S.frequency(ray) *= 2), slab) ≈ I_num * (2^(-(electrons.p - 1) / 2)) rtol=2e-3

			αobs = S.render(ray, slab, S.SpectralIndex())
			@test αobs ≈ (-(electrons.p - 1) / 2) atol=2e-4
		end

		@testset "very optically thick" begin
			electrons_thick = @set electrons.Ca = 5e6
			slab_thick = @set slab.electrons.model = electrons_thick
			k′ = S.photon_k(ν′, SVector(0, 0, 1))
			(j_thick, α_thick) = Coeffs.jα(electrons_thick, ne0, slab.B0, k′) ./ ν′

			I_num_thick = S.render(ray, slab_thick)
			I_exact_thick = (j_thick / α_thick) * (δ^3)
			@test I_num_thick ≈ I_exact_thick rtol=2e-3
			@test S.render(ray, slab_thick, S.OpticalDepth()) ≈ (α_thick * (L / δ)) rtol=2e-3
			@test S.render(ray, slab_thick, S.SpectralIndex()) ≈ 5/2 atol=2e-4
			@test S.render((@set S.frequency(ray) *= 2), slab_thick) ≈ I_num_thick * (2^(5/2)) rtol=2e-3

			@test S.render(ray, @set slab_thick.electrons.ne.val *= 2) ≈ I_num_thick rtol=1e-3
		end
	end
end


@testitem "Ordered-field synchrotron (minimal)" setup=[Coeffs] begin
	import Synchray as S
	using Accessors

	L = 2
	ν = 2.0
	p = 3.2
	electrons = S.ScalingLawElectrons(; p, Cj=0.7, Ca=0)
	ne0 = 1.3
	B0 = 0.9

	ray = S.RayZ(; x0=S.FourPosition(0, 0, 0, 0), k=ν, nz=4_000)
	u0 = S.FourVelocity(SVector(0, 0, 0))
	k′ = S.photon_k(ν, SVector(0, 0, 1))

	@testset "B parallel to photon => zero emissivity" begin
		slab = S.UniformSynchrotronSlab(; z=0..L, u0, B0=SVector(0, 0, B0), electrons=S.Profiles.Constant(ne0) => electrons)
		I = S.render(ray, slab)
		@test I ≈ 0
		(j, α) = Coeffs.jα(electrons, ne0, slab.B0, k′)
		@test j ≈ 0
		@test α ≈ 0
	end

	@testset "B ⟂ photon => thin-slab analytic limit" begin
		slab = S.UniformSynchrotronSlab(; z=0..L, u0, B0=SVector(B0, 0, 0), electrons=S.Profiles.Constant(ne0) => electrons)
		I_num = S.render(ray, slab)
		(j, _) = Coeffs.jα(electrons, ne0, slab.B0, k′) ./ ν
		I_exact = j * L
		@test I_num ≈ I_exact  rtol=1e-3
	end

	@testset "sin(theta) scaling" begin
		slab_perp = S.UniformSynchrotronSlab(; z=0..L, u0, B0=SVector(B0, 0, 0), electrons=S.Profiles.Constant(ne0) => electrons)
		I_perp = S.render(ray, slab_perp)

		slab_45 = @set slab_perp.B0 = B0 * normalize(SVector(1, 0, 1))

		expected = (1 / √2)^((p + 1) / 2)
		@test (S.render(ray, slab_45) / I_perp) ≈ expected
	end
end


@testitem "TangledOrderedMixture magnetic field" setup=[Coeffs] begin
	import Synchray as S

	p = 3.2
	ne0 = 1.3
	B0 = 0.9
	ν = 2.0
	k′ = S.photon_k(ν, SVector(0.0, 0.0, 1.0))

	electrons = S.PowerLawElectrons(; p, γmin=1)

	# A generic non-perpendicular field direction.
	b = B0 .* normalize(SVector(1.0, 0.0, 2.0))
	@testset "limits" begin
		(j_t, α_t) = Coeffs.jα(electrons, ne0, S.FullyTangled(B0), k′)
		(j_0, α_0) = Coeffs.jα(electrons, ne0, S.TangledOrderedMixture(b; ordered_fraction=0.0), k′)
		(j_1, α_1) = Coeffs.jα(electrons, ne0, S.TangledOrderedMixture(b; ordered_fraction=1.0), k′)
		(j_ord, α_ord) = Coeffs.jα(electrons, ne0, b, k′)

		@test j_0 ≈ j_t
		@test α_0 ≈ α_t
		@test j_1 ≈ j_ord
		@test α_1 ≈ α_ord
	end

	@testset "intermediate ordered fraction matches interpolation" begin
		f = 2/3
		(j_mid, α_mid) = Coeffs.jα(electrons, ne0, S.TangledOrderedMixture(b; ordered_fraction=f), k′)

		B = norm(b)
		(j_perp, α_perp) = Coeffs.jα(electrons, ne0, SVector(B, 0.0, 0.0), k′)

		μ = b.z / B
		sinθ2 = clamp(1 - μ^2, 0, 1)
		qj = (p + 1) / 2
		qa = (p + 2) / 2
		sinpow_j = sinθ2^(qj / 2)
		sinpow_a = sinθ2^(qa / 2)
		Aj = (1 - f) * electrons.sinavg_j + f * sinpow_j
		Aa = (1 - f) * electrons.sinavg_a + f * sinpow_a

		@test j_mid ≈ j_perp * Aj
		@test α_mid ≈ α_perp * Aa

		(j_0, α_0) = Coeffs.jα(electrons, ne0, S.TangledOrderedMixture(b; ordered_fraction=0.0), k′)
		(j_1, α_1) = Coeffs.jα(electrons, ne0, S.TangledOrderedMixture(b; ordered_fraction=1.0), k′)
		@test min(j_0, j_1) ≤ j_mid ≤ max(j_0, j_1)
		@test min(α_0, α_1) ≤ α_mid ≤ max(α_0, α_1)
	end

	@testset "ordered fraction outside [0, 1]" for f in (-0.1, 1.1)
		@test_throws AssertionError Coeffs.jα(electrons, ne0, S.TangledOrderedMixture(b; ordered_fraction=f), k′)
	end
end


@testitem "Ordered vs tangled consistency" setup=[Coeffs] begin
	import Synchray as S

	avg_sin_pow(q) = √pi * S.SpecialFunctions.gamma((q + 2) / 2) / (2 * S.SpecialFunctions.gamma((q + 3) / 2))

	p = 3.2
	ne0 = 1.3
	B0 = 0.9
	ν = 2.0
	k′ = S.photon_k(ν, SVector(0.0, 0.0, 1.0))

	electrons = S.PowerLawElectrons(; p, γmin=1)

	(j_t, α_t) = Coeffs.jα(electrons, ne0, S.FullyTangled(B0), k′)
	(j_o_perp, α_o_perp) = Coeffs.jα(electrons, ne0, SVector(B0, 0.0, 0.0), k′)

	@testset "analytic ratio vs orthogonal field" begin
		qj = (p + 1) / 2
		qa = (p + 2) / 2
		@test (j_t / j_o_perp) ≈ avg_sin_pow(qj) rtol=2e-12
		@test (α_t / α_o_perp) ≈ avg_sin_pow(qa) rtol=2e-12
	end

	@testset "numerical angle average matches tangled" begin
		θs = range(0.0, pi; length=100)
		ws = sin.(θs)

		js = map(θ -> begin
			b = B0 .* SVector(sin(θ), 0.0, cos(θ))
			first(Coeffs.jα(electrons, ne0, b, k′))
		end, θs)
		αs = map(θ -> begin
			b = B0 .* SVector(sin(θ), 0.0, cos(θ))
			last(Coeffs.jα(electrons, ne0, b, k′))
		end, θs)

		j_avg = sum(js .* ws) / sum(ws)
		α_avg = sum(αs .* ws) / sum(ws)

		@test j_avg ≈ j_t rtol=2e-3
		@test α_avg ≈ α_t rtol=2e-3
	end
end

@testitem "AnisotropicPitch: φ(θ) scaling" setup=[Coeffs] begin
	import Synchray as S
	using Test

	p = 2.5
	ν = 2
	n_e = 3
	b = SVector(0, 0, 5)

	θ = acos(0.5) # cosθ = 1/2
	n̂ = SVector(sin(θ), 0, cos(θ))
	k′ = S.FourFrequency(ν, (ν .* n̂)...)

	model_iso = S.ScalingLawElectrons(; p, Cj=1, Ca=1)
	model_an1 = S.ScalingLawElectrons(; p, pitch=S.AnisotropicPitch(1), Cj=1, Ca=1)
	model_an = S.ScalingLawElectrons(; p, pitch=S.AnisotropicPitch(0.5), Cj=1, Ca=1)

	(j_iso, α_iso) = Coeffs.jα(model_iso, n_e, b, k′)
	@test j_iso > 0 && α_iso > 0

	(j_an1, α_an1) = Coeffs.jα(model_an1, n_e, b, k′)
	@test j_an1 ≈ j_iso
	@test α_an1 ≈ α_iso

	(j_an, α_an) = Coeffs.jα(model_an, n_e, b, k′)
	cosθ = 0.5
	φ = (1 + (model_an.pitch.η - 1) * cosθ^2)^(-model_an.p / 2) / model_an.pitch_norm
	@test j_an ≈ φ * j_iso
	@test α_an ≈ φ * α_iso
end

@testitem "SinPowerPitch: sin(θ)^k scaling" setup=[Coeffs] begin
	import Synchray as S
	using Test

	p = 2.5
	ν = 2
	n_e = 3
	b = SVector(0, 0, 5)

	θ = acos(0.5)
	n̂ = SVector(sin(θ), 0, cos(θ))
	k′ = S.FourFrequency(ν, (ν .* n̂)...)

	model_iso = S.ScalingLawElectrons(; p, Cj=1, Ca=1)
	model_k0 = S.ScalingLawElectrons(; p, pitch=S.SinPowerPitch(0), Cj=1, Ca=1)
	model_k2 = S.ScalingLawElectrons(; p, pitch=S.SinPowerPitch(2.0), Cj=1, Ca=1)

	(j_iso, α_iso) = Coeffs.jα(model_iso, n_e, b, k′)
	@test j_iso > 0 && α_iso > 0

	# k=0 recovers isotropic
	(j_k0, α_k0) = Coeffs.jα(model_k0, n_e, b, k′)
	@test j_k0 ≈ j_iso
	@test α_k0 ≈ α_iso

	# k=2: verify explicit φ formula
	(j_k2, α_k2) = Coeffs.jα(model_k2, n_e, b, k′)
	cosθ = 0.5
	φ = (1 - cosθ^2)^(model_k2.pitch.k / 2) / model_k2.pitch_norm
	@test j_k2 ≈ φ * j_iso
	@test α_k2 ≈ φ * α_iso
end

@testitem "FixedExponent half-integer powers" begin
	import Synchray as S

	xs = [0.1, 0.5, 1.0, 2.3, 7.0, 100.0]

	# Quarter-integer exponents that arise from synchrotron physics:
	# p=3 → p/2=1.5, (p+1)/2=2, (p+2)/2=2.5
	# p=2.5 → p/2=1.25; p=3.5 → p/2=1.75; negative ones from the broken power law
	half_int_exponents = [0.5, 1.5, 2.5, 3.5, -0.5, -1.5, 0.25, 0.75, 1.25, 1.75, 2.25, -0.25, -1.25, -1.75]

	@testset "P=$P" for P in half_int_exponents
		fe = S.FixedExponent{P}()
		@testset "x=$x" for x in xs
			@test x^fe ≈ x^P rtol=1e-15
		end
	end

	@testset "non-quarter-integer P=$P" for P in [1.3, 2.7, -0.7, 0.862]
		fe = S.FixedExponent{P}()
		@test map(x -> x^fe, xs) ≈ map(x -> x^P, xs) rtol=1e-14
		fe32 = S.FixedExponent{Float32(P)}()
		@test map(x -> Float64(Float32(x)^fe32), xs) ≈ map(x -> Float64(Float32(x))^Float64(Float32(P)), xs) rtol=3e-6
		@test S.ForwardDiff.derivative(ν -> (0 * ν)^fe, 2.0) == 0   # a zero base independent of the AD variable
	end

	@test S.FixedExponent{3.5}() - S.FixedExponent{2.0}() === S.FixedExponent{1.5}()

	@testset "integer P=$P" for P in [0, 1, 2, 3]
		fe = S.FixedExponent{P}()
		for x in xs
			@test x^fe == x^P
		end
	end
end

@testitem "prepare_for_computations is idempotent for FixedExponent fields" begin
	import Synchray as S

	@test S.FixedExponent(S.FixedExponent{1.5}()) === S.FixedExponent{1.5}()

	objs = (
		S.PowerLawElectrons(; p=2.5, γmin=1),
		S.PowerLawElectrons(; p=2.5, pitch=S.AnisotropicPitch(0.5), γmin=1),
		S.PowerLawElectrons(; p=2.5, pitch=S.SinPowerPitch(2.0), γmin=1),
		S.BrokenPowerLaw(S.PowerLawElectrons; γmin=1, p_low=2.0, p_high=3.5, γ_break=S.Profiles.Constant(30.0)),
		S.Profiles.PowerLaw(-1.5; val0=2.0, s0=1.0),
		S.Profiles.DoublePowerLaw(1.5, 2.0; val0=10.0, s0=2.0),
		S.Geometries.Parabolic(; rotation_local_to_lab=RotY(0.0), R_ref=1.0, z_ref=2.0, a=0.5, z=1.0 .. 10.0),
		S.Geometries.PowerLawDisk(; r_range=1.0 .. 50.0, h_ref=0.5, r_ref=1.0, a=0.5),
	)
	@testset for obj in objs
		once = S.prepare_for_computations(obj)
		@test S.prepare_for_computations(once) === once
	end
end

@testitem "prepare_for_computations reaches every nested part" begin
	import Synchray as S

	cone = S.Geometries.Conical(; rotation_local_to_lab=RotY(0.2), φj=0.05, z=1.0..10.0)
	@test S.prepare_for_computations(union(cone, cone)).geometries === (S.prepare_for_computations(cone), S.prepare_for_computations(cone))
	@test S.prepare_for_computations(cone).φj isa S.Geometries.AngleTrigCached

	slab = S.UniformSynchrotronSlab(; z=0.0..1.0, u0=S.FourVelocity(SVector(0.0, 0.0, 0.0)), B0=S.FullyTangled(1.0),
		electrons=S.Profiles.Constant(1.0) => S.PowerLawElectrons(; p=2.5, γmin=1))
	@test S.prepare_for_computations(slab).electrons.model.p === S.FixedExponent{2.5}()
	@test S.prepare_for_computations(S.CombinedMedium([slab, slab])).objects == fill(S.prepare_for_computations(slab), 2)

	# a type stored as a value is left alone
	B = S.BFieldSpec(S.Profiles.Axial(S.PowerLaw(-1; val0=3.0, s0=1.0)), S.Directions.Scalar(), S.FullyTangled)
	@test S.prepare_for_computations(B) ===
		S.BFieldSpec(S.Profiles.Axial(S.PowerLaw(S.FixedExponent{-1}(); val0=3.0, s0=1.0)), S.Directions.Scalar(), S.FullyTangled)
end

@testitem "BrokenPowerLaw" setup=[Coeffs] begin
	import Synchray as S
	using Test

	ne0 = 1.3
	B0 = 0.9
	ν = 2.0
	# fields at sinθ = 1 and sinθ = 0.6 to the photon (+z)
	b_perp = SVector(B0, 0, 0)
	b_oblique = B0 * SVector(0.6, 0, 0.8)
	jα(model, b, ν) = Coeffs.jα(S.model_at(model, nothing, nothing), ne0, b, S.photon_k(ν, SVector(0, 0, 1)))

	@testset "p_low = p_high recovers simple power law" begin
		for p in [2.0, 2.5, 3.0]
			simple = S.PowerLawElectrons(; p, γmin=1)
			broken = S.BrokenPowerLaw(S.PowerLawElectrons; γmin=1, p_low=p, p_high=p, γ_break=S.Profiles.Constant(1e4))
			broken_prep = S.prepare_for_computations(broken)

			for B in (b_perp, b_oblique), ν_test in (ν, 1e17)
				k_test = S.photon_k(ν_test, SVector(0, 0, 1))
				(j_s, α_s) = Coeffs.jα(simple, ne0, B, k_test)
				# BrokenPowerLaw needs geom and x4 — use nothing since γ_break is constant
				(j_b, α_b) = Coeffs.jα(S.model_at(broken_prep, nothing, nothing), ne0, B, k_test)
				@test j_b ≈ j_s rtol=1e-10
				@test α_b ≈ α_s rtol=1e-10
			end
		end
	end

	@testset "below break matches p_low" begin
		p_lo, p_hi = 2.0, 3.0
		γ_b = 1e4
		bpl = S.prepare_for_computations(
			S.BrokenPowerLaw(S.PowerLawElectrons; γmin=1, p_low=p_lo, p_high=p_hi, γ_break=S.Profiles.Constant(γ_b)))
		simple_lo = S.PowerLawElectrons(; p=p_lo, γmin=1)

		# break frequency: (3e/4πm_e c) × B⊥ × γ_b²
		ν_break = 3.779e14

		# Well below break: should match p_low
		for ν_test in [1.0, 100.0, ν_break / 100]
			k_test = S.photon_k(ν_test, SVector(0, 0, 1))
			(j_b, α_b) = Coeffs.jα(S.model_at(bpl, nothing, nothing), ne0, b_perp, k_test)
			(j_s, α_s) = Coeffs.jα(simple_lo, ne0, b_perp, k_test)
			@test j_b ≈ j_s rtol=0.01
			@test α_b ≈ α_s rtol=0.01
		end
	end

	# γmin = 1, γ_b = 100: ν_break = 4.1988735e10·B⊥; ne_low = ne0·γ_b^p_lo/((p_lo-1)·∫N), with ∫N = 9950 for (2, 3) and
	# 500050 for (3, 2); above the break the p_hi power law with Cj, Ca times (4.1988735e10)^((p_hi-p_lo)/2)
	@testset "two power laws joined at ν_break ∝ B⊥, p_low=$p_lo, p_high=$p_hi" for (p_lo, p_hi, ne_low, C_high) in (
			(2.0, 3.0, ne0 * 200 / 199, 204911.52969),
			(3.0, 2.0, ne0 * 10000 / 10001, 4.8801548723e-6))
		low = S.ScalingLawElectrons(; p=p_lo, Cj=0.7, Ca=0.3)
		high = S.ScalingLawElectrons(; p=p_hi, Cj=0.7 * C_high, Ca=0.3 * C_high)
		broken = S.BrokenPowerLaw(S.ScalingLawElectrons; γmin=1, p_low=p_lo, p_high=p_hi, γ_break=S.Profiles.Constant(100.0), Cj=0.7, Ca=0.3)
		@testset for model in (broken, S.prepare_for_computations(broken)), (b, sinθ) in ((b_perp, 1.0), (b_oblique, 0.6))
			ν_break = 4.1988735e10 * B0 * sinθ
			@testset for x in (1e-3, 0.8)
				k_test = S.photon_k(x * ν_break, SVector(0, 0, 1))
				@test collect(jα(model, b, x * ν_break)) ≈ collect(Coeffs.jα(low, ne_low, b, k_test)) rtol=1e-8
			end
			@testset for x in (1.25, 1e3)
				k_test = S.photon_k(x * ν_break, SVector(0, 0, 1))
				@test collect(jα(model, b, x * ν_break)) ≈ collect(Coeffs.jα(high, ne_low, b, k_test)) rtol=1e-8
			end
			@test collect(jα(model, b, (1 - 1e-7) * ν_break)) ≈ collect(jα(model, b, (1 + 1e-7) * ν_break)) rtol=1e-6
		end
	end

	@testset "above the break: p_high angular dependence" begin
		broken = S.prepare_for_computations(S.BrokenPowerLaw(S.ScalingLawElectrons; γmin=1, p_low=2.0, p_high=3.0,
			γ_break=S.Profiles.Constant(100.0), Cj=0.7, Ca=0.3))
		ν_test = 1e14
		# sinθ = 0.6: 0.6^((p_high+1)/2), 0.6^((p_high+2)/2)
		@test collect(jα(broken, b_oblique, ν_test) ./ jα(broken, b_perp, ν_test)) ≈ [0.36, 0.278854800926934] rtol=1e-12
	end

	@testset "pitch-angle factor on both sides, $inner_type" for (inner_type, kwargs) in (
			(S.ScalingLawElectrons, (; Cj=0.7, Ca=0.3)), (S.PowerLawElectrons, (;)))
		pitchy(pitch) = S.prepare_for_computations(S.BrokenPowerLaw(inner_type; γmin=1, p_low=2.0, p_high=3.0,
			γ_break=S.Profiles.Constant(100.0), pitch, kwargs...))
		# sinθ = 0.6: φ = 0.6² / P, P = ∫₀¹ dμ (1 - μ²) = 2/3; ν_break = 2.27e10
		@testset for ν_test in (1e8, 1e14)
			@test collect(jα(pitchy(S.SinPowerPitch(2.0)), b_oblique, ν_test) ./ jα(pitchy(S.IsotropicPitch()), b_oblique, ν_test)) ≈
				[0.54, 0.54] rtol=1e-12
		end
	end

	@test_throws TypeError S.BrokenPowerLaw(S.PowerLawElectrons; γmin=1, p_low=2.0, p_high=3.0, γ_break=S.Profiles.Constant(1e4),
		pitch=S.AnisotropicPitch(0.5))

	@testset "field along the line of sight: zero, p_low=$p_lo, p_high=$p_hi, $T" for (p_lo, p_hi) in ((2.0, 3.5), (3.0, 2.2)), T in (Float64, Float32)
		broken = S.BrokenPowerLaw(S.PowerLawElectrons; γmin=1, p_low=p_lo, p_high=p_hi, γ_break=S.Profiles.Constant(1e4))
		@testset for model in (S.to_float_type(T, broken), S.to_float_type(T, S.prepare_for_computations(broken)))
			pops = ((; ne=T(ne0), model=S.model_at(model, nothing, nothing)),)
			k_test = S.photon_k(T(2), SVector{3, T}(0, 0, 1))
			b0 = T(B0)
			@test (@inferred S.field_coefficients(S.Unpolarized(), pops, SVector(0, 0, b0), k_test)) === S.UnpolarizedCoefficients(zero(T), zero(T))
			@test (@inferred S.field_coefficients(S.Unpolarized(), pops, SVector(b0, 0, 0), k_test)) isa S.UnpolarizedCoefficients{T}
			jα_sum(b) = let c = S.field_coefficients(S.Unpolarized(), pops, b, k_test); c.j + c.α end
			@test S.ForwardDiff.derivative(t -> jα_sum(SVector(0, 0, t)), b0) === zero(T)
			@test S.ForwardDiff.derivative(t -> jα_sum(SVector(t, 0, b0)), zero(T)) === zero(T)
		end
	end

	@testset "jet seen end-on, axial field: zero on the line of sight" begin
		jet = S.EmissionRegion(;
			geometry = S.Geometries.Conical(; rotation_local_to_lab=RotY(0.0), φj=0.1, z=1.0..10.0),
			velocity = S.VelocitySpec(S.Directions.Axial(), S.gamma, S.Profiles.Constant(3.0)),
			emission = S.SynchrotronEmission(;
				B = S.BFieldSpec(S.Profiles.Axial(S.PowerLaw(-1; val0=3.0, s0=1.0)), S.Directions.Axial(), identity),
				electrons = S.Profiles.Axial(S.PowerLaw(-2; val0=2.0, s0=1.0)) =>
					S.BrokenPowerLaw(S.ScalingLawElectrons; γmin=1, p_low=2.0, p_high=3.0, γ_break=S.Profiles.Constant(1e2), Cj=0.7, Ca=0.3)),
		) |> S.prepare_for_computations
		@testset for T in (Float64, Float32), ν_test in (1e8, 1e14)
			ray = S.to_float_type(T, S.RayZ(; x0=S.FourPosition(0.0, 0.0, 0.0, 0.0), k=ν_test, nz=64))
			@test S.render(ray, S.to_float_type(T, jet)) === zero(T)
			@test S.render(ray, S.to_float_type(T, jet), S.OpticalDepth()) === zero(T)
		end
	end

	@testset "spectral index below and above break" begin
		p_lo, p_hi = 2.0, 3.5
		γ_b = 1e4
		bpl = S.prepare_for_computations(
			S.BrokenPowerLaw(S.PowerLawElectrons; γmin=1, p_low=p_lo, p_high=p_hi, γ_break=S.Profiles.Constant(γ_b)))

		ν_break = 3.779e14

		# Spectral index below break: α = -(p_lo-1)/2
		ν1, ν2 = ν_break / 1e4, ν_break / 1e3
		k1 = S.photon_k(ν1, SVector(0, 0, 1))
		k2 = S.photon_k(ν2, SVector(0, 0, 1))
		(j1, _) = Coeffs.jα(S.model_at(bpl, nothing, nothing), ne0, b_perp, k1) ./ ν1
		(j2, _) = Coeffs.jα(S.model_at(bpl, nothing, nothing), ne0, b_perp, k2) ./ ν2
		α_below = log(j2 / j1) / log(ν2 / ν1)
		@test α_below ≈ -(p_lo - 1) / 2  atol=0.01

		# Spectral index above break: α = -(p_hi-1)/2
		ν3, ν4 = ν_break * 1e3, ν_break * 1e4
		k3 = S.photon_k(ν3, SVector(0, 0, 1))
		k4 = S.photon_k(ν4, SVector(0, 0, 1))
		(j3, _) = Coeffs.jα(S.model_at(bpl, nothing, nothing), ne0, b_perp, k3) ./ ν3
		(j4, _) = Coeffs.jα(S.model_at(bpl, nothing, nothing), ne0, b_perp, k4) ./ ν4
		α_above = log(j4 / j3) / log(ν4 / ν3)
		@test α_above ≈ -(p_hi - 1) / 2  atol=0.01
	end

	@testset "slab ray: spectral index and frequency scaling" begin
		using Accessors

		L = 2
		p_lo, p_hi = 2.0, 3.0
		γ_b = 1e4
		bpl = S.BrokenPowerLaw(S.ScalingLawElectrons; γmin=1, p_low=p_lo, p_high=p_hi,
			γ_break=S.Profiles.Constant(γ_b), Cj=0.7, Ca=0.0)
		u0 = S.FourVelocity(SVector(0, 0, 0))
		slab = S.UniformSynchrotronSlab(; z=0..L, u0, B0=b_perp, electrons=S.Profiles.Constant(ne0) => bpl)

		ν_break = 3.779e14

		# Below break: spectral index = -(p_lo-1)/2
		ν_below = ν_break / 1000
		ray_below = S.RayZ(; x0=S.FourPosition(0, 0, 0, 0), k=ν_below, nz=4_000)
		α_below = S.render(ray_below, slab, S.SpectralIndex())
		@test α_below ≈ -(p_lo - 1) / 2 atol=1e-3

		# Above break: spectral index = -(p_hi-1)/2
		ν_above = ν_break * 1000
		ray_above = S.RayZ(; x0=S.FourPosition(0, 0, 0, 0), k=ν_above, nz=4_000)
		α_above = S.render(ray_above, slab, S.SpectralIndex())
		@test α_above ≈ -(p_hi - 1) / 2 atol=1e-3

		# Frequency scaling below break: I(2ν)/I(ν) = 2^(-(p_lo-1)/2)
		I1 = S.render(ray_below, slab)
		I2 = S.render((@set S.frequency(ray_below) *= 2), slab)
		@test I2 / I1 ≈ 2.0^(-(p_lo - 1) / 2) rtol=2e-3

		# Frequency scaling above break: I(2ν)/I(ν) = 2^(-(p_hi-1)/2)
		I3 = S.render(ray_above, slab)
		I4 = S.render((@set S.frequency(ray_above) *= 2), slab)
		@test I4 / I3 ≈ 2.0^(-(p_hi - 1) / 2) rtol=2e-3
	end
end

@testitem "prepare_for_computations preserves synchrotron coeffs" setup=[Coeffs] begin
	import Synchray as S
	using Test

	ne0 = 1.3
	ν = 2
	k′ = S.photon_k(ν, SVector(0, 0, 1))

	models = (
		S.ScalingLawElectrons(; p=3.2, Cj=0.7, Ca=0.3),
		S.ScalingLawElectrons(; p=2.5, pitch=S.AnisotropicPitch(0.5), Cj=1, Ca=1),
		S.ScalingLawElectrons(; p=2.5, pitch=S.SinPowerPitch(2.0), Cj=1, Ca=1),
	)

	b = SVector(1, 0, 2)
	B_ordered = (SVector(3, 0, 0), SVector(0, 0, 3))
	B_tangled = (
		S.FullyTangled(3),
		S.TangledOrderedMixture(b; ordered_fraction=0),
		S.TangledOrderedMixture(b; ordered_fraction=2/3),
		S.TangledOrderedMixture(b; ordered_fraction=1),
	)

	@testset for electrons in models
		prepared = S.prepare_for_computations(electrons)
		Bs = (B_ordered..., B_tangled...)

		@testset for B in Bs
			(j1, α1) = Coeffs.jα(electrons, ne0, B, k′)
			(j2, α2) = Coeffs.jα(prepared, ne0, B, k′)

			B == SVector(0,0,3) || @test j1 > 0 && α1 > 0
			@test j1 ≈ j2 rtol=0.5e-3
			@test α1 ≈ α2 rtol=0.5e-3
		end
	end
end


@testitem "Float32 coefficients at physical ν — no underflow (GPU dynamic-range guard)" begin
	import Synchray as S

	# At a physical observing frequency with Float32 emission coefficients (the Metal/GPU path),
	# the transfer quantities must stay in Float32 range: the rendered image is finite and nonzero,
	# and agrees with the Float64 reference. Guards against the j/ν² Float32 underflow.
	mkslab(::Type{T}, electrons; L, ne0, B0) where {T} = S.UniformSynchrotronSlab(;
		z = T(0)..T(L), u0 = S.FourVelocity(SVector(T(0), T(0), T(0.3))),
		B0 = S.FullyTangled(T(B0)), electrons = S.Profiles.Constant(T(ne0)) => electrons)

	cases = [
		[(; ν, p=3.0) for ν in (1.5e9, 1.5e10, 1e14)];   # radio → optical
		# faint extended sources, where j_ν itself is below floatmin(Float32):
		(; ν=1.4e9,  p=2.5, L=3e21, ne0=1e-4, B0=3e-5);   # kiloparsec jet
		(; ν=150e6,  p=2.5, L=3e22, ne0=1e-5, B0=5e-6);   # radio lobe
		(; ν=408e6,  p=3.0, L=3e22, ne0=1e-5, B0=5e-6);   # Galactic disk
		(; ν=23e9,   p=3.0, L=3e22, ne0=1e-7, B0=1e-6);   # Galactic halo
		(; ν=5e14,   p=2.5, L=3e21, ne0=1e-4, B0=1e-4);   # kiloparsec knot, optical
		(; ν=2.4e17, p=2.5, L=3e21, ne0=1e-4, B0=1e-4);   # kiloparsec knot, X-ray
	]
	prev = get_zero_subnormals()
	try
		@test set_zero_subnormals(true)   # as a GPU does
		@testset for (; ν, p, L, ne0, B0) in merge.(Ref((; L=3, ne0=2e2, B0=1e-2)), cases)
			slab64 = mkslab(Float64, S.PowerLawElectrons(; p, γmin=1, γmax=1e5); L, ne0, B0)
			slab32 = mkslab(Float32, S.to_float_type(Float32, S.PowerLawElectrons(; p, γmin=1, γmax=1e5)); L, ne0, B0)
			I64 = S.render(S.RayZ(; x0=S.FourPosition(0.0,0,0,0), k=ν,           nz=2000), slab64)
			I32 = S.render(S.RayZ(; x0=S.FourPosition(0f0,0,0,0), k=Float32(ν),  nz=2000), slab32)
			@test I32 isa Float32
			@test I32 ≈ I64 rtol=1e-3
			@test I64 > 0
		end
	finally
		set_zero_subnormals(prev)
	end
end


@testitem "FixedExponent power: AD-safe derivative at 0" begin
	import Synchray as S
	FD = S.ForwardDiff

	# x^P through the FixedExponent operator must have a FINITE derivative at x=0 for P>1
	# (true derivative of x^P at 0 is 0 for P>1). √-at-0 must stay finite under AD.
	@testset for P in (1.25, 1.5, 2.5)
		fe = S.FixedExponent{P}()
		g = FD.derivative(x -> x^fe, 0.0)
		@test isfinite(g)
		@test g == 0.0
		# forward values unchanged for x>0
		@testset for x in (0.3, 1.0, 2.5)
			@test x^fe ≈ x^P rtol=1e-12
		end
	end
end


@testitem "Ordered-B coefficient gradient is finite at B∥LOS" setup=[Coeffs] begin
	import Synchray as S
	FD = S.ForwardDiff

	ν = 1.3; ne = 2.5; B0 = 0.6
	k′ = S.photon_k(ν, SVector(0.0, 0.0, 1.0))            # photon along +z
	models = (
		S.ScalingLawElectrons(; p=2.5, Cj=1.0, Ca=1e-6),
		S.ScalingLawElectrons(; p=2.5, pitch=S.AnisotropicPitch(1.5), Cj=1.0, Ca=1e-6),
		S.ScalingLawElectrons(; p=2.5, pitch=S.SinPowerPitch(2.0), Cj=1.0, Ca=1e-6),
	)
	@testset for m0 in models
		m = S.prepare_for_computations(m0)               # p → FixedExponent (the real render path)
		bpar = SVector(0.0, 0.0, B0)                     # b ∥ photon ⇒ Bperp = 0 exactly
		jpar, αpar = Coeffs.jα(m, ne, bpar, k′)
		@test jpar ≈ 0 atol=1e-12
		@test αpar ≈ 0 atol=1e-12

		gj = FD.gradient(b -> Coeffs.jα(m, ne, b, k′)[1], bpar)
		gα = FD.gradient(b -> Coeffs.jα(m, ne, b, k′)[2], bpar)
		@test all(isfinite, gj) && all(isfinite, gα)
		@test all(x -> abs(x) < 1e-10, gj) && all(x -> abs(x) < 1e-10, gα)   # true grad → 0 here

		# near-singular: analytic gradient matches central finite differences of the forward
		b0 = SVector(1e-3, 0.0, B0)                      # tiny ⟂ component
		@testset for sel in (1, 2)
			an = FD.gradient(b -> Coeffs.jα(m, ne, b, k′)[sel], b0)
			h = 1e-7
			fd = map(1:3) do i
				bp = setindex(b0, b0[i]+h, i); bm = setindex(b0, b0[i]-h, i)
				(Coeffs.jα(m, ne, bp, k′)[sel] - Coeffs.jα(m, ne, bm, k′)[sel]) / 2h
			end
			@test all(isfinite, an)
			@test maximum(abs.(an .- fd)) / (maximum(abs, fd) + 1e-30) < 1e-3
		end
	end
end


@testitem "Ordered/mixture B∥LOS gradients stay finite" setup=[Coeffs] begin
	import Synchray as S
	FD = S.ForwardDiff
	ν = 1.3; ne = 2.5; B0 = 0.6
	k′ = S.photon_k(ν, SVector(0.0, 0.0, 1.0))
	m = S.prepare_for_computations(S.ScalingLawElectrons(; p=2.5, Cj=1.0, Ca=1e-6))
	bpar = SVector(0.0, 0.0, B0)                      # b ∥ photon

	# ordered polarization only rescales jI/αI by constant Π fractions ⇒ finite once Stokes-I is fixed
	linear(field) = S.field_coefficients(S.LinearlyPolarized(), ((; ne, model=m),), field, k′)
	gpol_ord = FD.gradient(bpar) do b
		(; jI, jQ, αI, αQ) = linear(b)
		jI + jQ + αI + αQ
	end
	@test all(isfinite, gpol_ord)

	# TangledOrderedMixture takes its angle from the same sqrt₀-based B⊥
	gmix = FD.gradient(b -> Coeffs.jα(m, ne, S.TangledOrderedMixture(b, 2/3), k′)[1], bpar)
	@test all(isfinite, gmix)
	gpol_mix = FD.gradient(bpar) do b
		(; jI, jQ, αI, αQ) = linear(S.TangledOrderedMixture(b, 2/3))
		jI + jQ + αI + αQ
	end
	@test all(isfinite, gpol_mix)
end


@testitem "OrderedFieldView: B⊥, the signed B∥ and sin²θ accurate at small field–photon angles" begin
	import Synchray as S

	@testset for T in (Float32, Float64), θ in (1e-8, 1e-4, 1e-2, 1.0, π/2 - 1e-4, π - 1e-4)
		b = SVector{3,T}(0.6sin(θ), 0, 0.6cos(θ))
		f = @inferred S.OrderedFieldView(b, S.photon_k(T(1e9), SVector{3,T}(0, 0, 1)))
		@test f.ν == T(1e9)
		@test f.Bperp ≈ 0.6sin(θ) rtol=(T == Float32 ? 1e-6 : 1e-15)
		@test f.sin²θ ≈ sin(θ)^2 rtol=(T == Float32 ? 1e-6 : 1e-15)
		@test f.Bpar ≈ 0.6cos(θ) atol=(T == Float32 ? 1e-6 : 1e-15)
		@test S.OrderedFieldView(-b, S.photon_k(T(1e9), SVector{3,T}(0, 0, 1))).Bpar == -f.Bpar
	end
	@test S.OrderedFieldView(SVector(0.0, 0, 0), S.photon_k(1e9, SVector(0.0, 0, 1))) === S.OrderedFieldView(1e9, 0.0, 0.0, 0.0)
end


@testitem "ThermalElectrons vs Symphony" setup=[Coeffs] begin
	import Synchray as S

	# Symphony (Pandya+ 2016) numerical Maxwell–Jüttner integration at B = 30 G, n_e = 1 cm⁻³;
	# rtol is the measured accuracy of the Dexter (2016) fit at that point.
	B = 30.0
	νB = 8.397751626735478e7   # eB/(2πmₑc)
	refs = [
		(Θe=100, θ=60, ν_νB=1e6, j=2.3347649e-23, α=1.8171809e-26, rtol=0.005),
		(Θe=100, θ=10, ν_νB=1e4, j=6.5490152e-23, α=5.0971922e-22, rtol=0.003),
		(Θe=30,  θ=85, ν_νB=1e3, j=4.1548479e-22, α=1.0779259e-18, rtol=0.002),
		(Θe=10,  θ=30, ν_νB=1e5, j=5.2705021e-28, α=4.1021071e-28, rtol=0.005),
		(Θe=10,  θ=10, ν_νB=1e2, j=6.9381925e-23, α=5.4000945e-17, rtol=0.06),
		(Θe=3,   θ=85, ν_νB=1e5, j=5.7451285e-34, α=1.4905052e-33, rtol=0.001),
		(Θe=3,   θ=60, ν_νB=1e2, j=2.4586916e-22, α=6.3787829e-16, rtol=0.015),
		(Θe=1,   θ=30, ν_νB=1e3, j=6.4382562e-28, α=5.0109869e-23, rtol=0.002),
		(Θe=1,   θ=89, ν_νB=1e4, j=2.2926464e-33, α=1.7843995e-30, rtol=0.012),
		(Θe=1,   θ=10, ν_νB=1e4, j=1.3195693e-45, α=1.0270397e-42, rtol=0.035),
		(Θe=0.3, θ=60, ν_νB=1e5, j=2.9264459e-93, α=7.5923169e-92, rtol=0.026),
		(Θe=1,   θ=60, ν_νB=3,   j=3.3466606e-22, α=2.8941709e-12, rtol=0.32),
	]
	@testset for r in refs
		θ = deg2rad(r.θ)
		(j, α) = Coeffs.jα(S.ThermalElectrons(float(r.Θe)), 1.0, B .* SVector(sin(θ), 0, cos(θ)), S.photon_k(r.ν_νB * νB, SVector(0.0, 0, 1))) ./ (r.ν_νB * νB)
		@test j ≈ r.j rtol=r.rtol
		@test α ≈ r.α rtol=r.rtol
	end
end


@testitem "ThermalElectrons: Kirchhoff, scalings, zeros" setup=[Coeffs] begin
	import Synchray as S

	el = S.ThermalElectrons(1.0)
	k′ = S.photon_k(230e9, SVector(0.0, 0, 1))
	b = SVector(30.0, 0, 10.0)
	(j, α) = Coeffs.jα(el, 1e6, b, k′)

	# Planck B_ν(Te) from Unitful constants, computed independently
	(j_hot, α_hot) = Coeffs.jα(S.ThermalElectrons(100.0), 1.0, SVector(1e4, 0, 0), S.photon_k(2e21, SVector(0.0, 0, 1)))
	@test j_hot / α_hot ≈ 6.7136116531e17 rtol=1e-9
	@test j / α ≈ 9.6377279472e-05 rtol=1e-9   # 230 GHz, Θe = 1
	# hν/kTe ≈ 2 (Wien side; electrons just above the γ_emit bound)
	@testset for T in (Float64, Float32)
		(jw, αw) = Coeffs.jα(S.ThermalElectrons(T(1e-3)), T(1), SVector{3,T}(3.9e8, 0, 0), S.photon_k(T(2.5e17), SVector{3,T}(0, 0, 1)))
		@test jw / αw ≈ 3.5102149262e4 rtol=(T == Float32 ? 1e-6 : 1e-9)
	end
	# Rayleigh–Jeans: B_ν = 2ν²kTe/c² = 2ν²Θe·mₑ
	@test j / α ≈ 2 * 230e9^2 * 9.1093837015e-28 rtol=1e-8

	@test all(Coeffs.jα(el, 3e6, b, k′) .≈ (3j, 3α))
	@test all(Coeffs.jα(el, 1e6, -b, k′) .≈ (j, α))
	@test Coeffs.jα(el, 1e6, SVector(0.0, 0, 10.0), k′) == (0.0, 0.0)
	@test Coeffs.jα(el, 1e6, SVector(0.0, 0, -10.0), k′) == (0.0, 0.0)
	@test Coeffs.jα(el, 1e6, SVector(0.0, 0, 0), k′) == (0.0, 0.0)
	@test all(isnan, Coeffs.jα(el, 1e6, SVector(NaN, 0, 10.0), k′))
	@test all(isnan, Coeffs.jα(S.ThermalElectrons(NaN), 1e6, b, k′))
	@test all(isnan, Coeffs.jα(el, 1e6, b, S.photon_k(NaN, SVector(0.0, 0, 1))))

	@test S.prepare_for_computations(el) === el
	@test S.to_float_type(Float32, el) === S.ThermalElectrons(1f0)
	@test_throws MethodError Coeffs.jα(el, 1e6, S.FullyTangled(30.0), k′)
end


@testitem "ThermalElectrons: Θe profile in a medium" setup=[Coeffs] begin
	import Synchray as S
	using Unitful

	k′ = S.photon_k(230e9, SVector(0.0, 0, 1))
	b = SVector(30.0, 0, 10.0)
	x4 = S.FourPosition(0.0, 3.0, 4.0, 0.0)   # |r| = 5
	el = S.ThermalElectrons(S.Profiles.Radial(S.Profiles.PowerLaw(-1; val0=10.0, s0=1.0)))   # Θe = 10/|r| = 2 at x4
	point = Coeffs.jα(S.ThermalElectrons(2.0), 1e6, b, k′)
	@test all(Coeffs.jα(S.model_at(el, nothing, x4), 1e6, b, k′) .≈ point)
	prepared = S.prepare_for_computations(el)
	@test prepared.Θe.f.exp isa S.FixedExponent
	@test all(Coeffs.jα(S.model_at(prepared, nothing, x4), 1e6, b, k′) .≈ point)
	@test S.is_time_independent(el)

	# Θe is dimensionless: to_code_units converts only the profile argument
	stripped = S.to_code_units(S.ThermalElectrons(S.Profiles.Radial(S.Profiles.PowerLaw(-1; val0=10.0, s0=1.0u"m"))))
	@test stripped.Θe.f.val0 === 10.0
	@test stripped.Θe.f.s0 ≈ 100   # cm

	# a medium needs a Θe profile; point evaluation needs a number
	@test_throws MethodError Coeffs.jα(S.model_at(S.ThermalElectrons(2.0), nothing, x4), 1e6, b, k′)
	@test_throws MethodError Coeffs.jα(el, 1e6, b, k′)
end


@testitem "ThermalElectrons: Float32 over physical ranges" setup=[Coeffs] begin
	import Synchray as S

	coeffs(T, (; Θe, ne, B, θ, ν)) = Coeffs.jα(S.ThermalElectrons(T(Θe)), T(ne), T.(B .* SVector(sin(θ), 0, cos(θ))), S.photon_k(T(ν), SVector{3,T}(0, 0, 1)))
	@test (@inferred coeffs(Float32, (Θe=1, ne=1e6, B=30, θ=1, ν=230e9))) isa Tuple{Float32, Float32}

	grid = vec([(; Θe, ne, B, θ, ν) for Θe in exp10.(-1:0.5:3), ne in exp10.(-3:2:9), B in exp10.(-4:3), θ in (0.3, 1.0, π/2), ν in exp10.(9:0.5:13)])
	res = map(p -> (r32=coeffs(Float32, p), r64=coeffs(Float64, p)), grid)
	# compare wherever the Float64 value is a normal Float32 number
	normal32(x) = floatmin(Float32) < x < floatmax(Float32)
	pairs = [(Float64(x32), x64) for r in res for (x32, x64) in zip(r.r32, r.r64) if normal32(x64)]
	@test length(pairs) > 0.6 * 2length(res)   # the rest lies below Float32 range
	@test maximum(((x32, x64),) -> abs(x32 / x64 - 1), pairs) < 2e-5

	# full coefficients, also for a field pointing away from the observer; within 10³ of the Float32 floor, products
	# of the emission formula lose precision to gradual underflow
	full(T, (; Θe, ne, B, θ, ν)) = S._fields(S.electron_coefficients(S.Polarized(), S.ThermalElectrons(T(Θe)), T(ne),
		S.OrderedFieldView(T.(B .* SVector(sin(θ), 0, cos(θ))), S.photon_k(T(ν), SVector{3,T}(0, 0, 1)))))
	@test (@inferred full(Float32, (Θe=1, ne=1e6, B=30, θ=1, ν=230e9))) isa NTuple{8, Float32}
	resfull = map(p -> (r32=full(Float32, p), r64=full(Float64, p)), vcat(grid, map(p -> merge(p, (; θ=2.5)), grid)))
	@test all(r -> all(isfinite, r.r32), resfull)
	inrange(x) = 1e3 * floatmin(Float32) < abs(x) < floatmax(Float32)
	pairsfull = [(Float64(x32), x64) for r in resfull for (x32, x64) in zip(r.r32, r.r64) if inrange(x64)]
	@test length(pairsfull) > 0.6 * 8length(resfull)
	@test maximum(((x32, x64),) -> abs(x32 / x64 - 1), pairsfull) < 2e-5
end


@testitem "ThermalElectrons: ForwardDiff" setup=[Coeffs] begin
	import Synchray as S
	FD = S.ForwardDiff

	el = S.ThermalElectrons(1.0)
	b = SVector(30.0, 0, 10.0)
	coef(ν, b) = Coeffs.jα(el, 1e6, b, S.photon_k(ν, SVector(0.0, 0, 1)))
	ν = 230e9
	@testset for sel in (1, 2)
		d = FD.derivative(ν -> coef(ν, b)[sel], ν)
		h = 1e-4ν
		@test d ≈ (coef(ν + h, b)[sel] - coef(ν - h, b)[sel]) / 2h rtol=1e-6
	end
	@testset for bpar in (SVector(0.0, 0, 10.0), SVector(0.0, 0, 0.0))
		@test FD.gradient(b -> sum(coef(ν, b)), bpar) == zeros(3)
	end
end


@testitem "ThermalElectrons: uniform slab" setup=[Coeffs] begin
	import Synchray as S

	ray = S.RayZ(; x0=S.FourPosition(0.0, 0, 0, 0), k=230e9, nz=1000)
	mkslab(L) = S.UniformSynchrotronSlab(; z=0..L, u0=S.FourVelocity(SVector(0.0, 0, 0)), B0=SVector(30.0, 0, 10.0), electrons=S.Profiles.Constant(1e6) => S.ThermalElectrons(S.Profiles.Constant(1.0)))

	thick = mkslab(1e20)
	@test S.render(ray, thick, S.OpticalDepth()) > 100
	@test S.render(ray, thick) ≈ 9.6377279472e-05 rtol=1e-8   # B_ν(Te) at 230 GHz, Θe = 1
	@test S.render(ray, thick, S.SpectralIndex()) ≈ 2 atol=1e-8

	thin = mkslab(1e12)
	(j, α) = Coeffs.jα(S.ThermalElectrons(1.0), 1e6, thin.B0, S.photon_k(230e9, SVector(0.0, 0, 1))) ./ 230e9
	@test S.render(ray, thin, S.OpticalDepth()) ≈ α * 1e12 rtol=1e-12
	@test S.render(ray, thin) ≈ j * 1e12 rtol=2e-6

	ray32 = S.RayZ(; x0=S.FourPosition(0f0, 0, 0, 0), k=230f9, nz=1000)
	@test S.render(ray32, S.to_float_type(Float32, thick)) ≈ 9.6377279472e-05 rtol=1e-5
end


@testitem "ThermalElectrons: finite for all Θe > 0, Kirchhoff" setup=[Coeffs] begin
	import Synchray as S
	using Unitful

	coeffs(T, (; Θe, ne, B, θ, ν)) = Coeffs.jα(S.ThermalElectrons(T(Θe)), T(ne), T.(B .* SVector(sin(θ), 0, cos(θ))), S.photon_k(T(ν), SVector{3,T}(0, 0, 1)))
	Bν(ν, Θe) = ustrip(u"erg/s/cm^2/Hz", 2Unitful.h * (ν * u"Hz")^3 / Unitful.c0^2 / expm1(Unitful.h * ν * u"Hz" / (Θe * Unitful.me * Unitful.c0^2)))

	grid = vec([(; Θe, ne, B, θ, ν) for Θe in exp10.(-12:0.5:3), ne in exp10.(-3:3:9), B in exp10.(-4:3), θ in (0.01, 0.3, 1.0, π/2), ν in exp10.(9:0.5:13)])
	@testset for T in (Float32, Float64)
		res = map(p -> (; p, r=coeffs(T, p)), grid)
		@test all(x -> all(y -> isfinite(y) && y ≥ 0, x.r), res)
		# j/α = B_ν wherever both are normal numbers
		kirch = [Float64(x.r[1]) / Float64(x.r[2]) / Bν(x.p.ν, x.p.Θe) for x in res if all(≥(floatmin(T)), x.r)]
		@test length(kirch) > 0.1length(res)
		@test maximum(k -> abs(k - 1), kirch) < (T == Float32 ? 1e-6 : 1e-14)
	end
end


@testitem "ThermalElectrons: emission bound γ_emit > 1 + hν/mₑc²" setup=[Coeffs] begin
	import Synchray as S

	el = S.ThermalElectrons(0.05)
	k′ = S.photon_k(230e9, SVector(0.0, 0, 1))
	Bc = 18487.64206103796   # B⊥ where γ_emit = 1.8899·(ν/ν_c)^{1/3}·Θe equals 1 + hν/mₑc²
	# just above the bound: the plain Dexter (2016) fit, j/B_ν (SpecialFunctions.besselk, Unitful Planck)
	(j, α) = Coeffs.jα(el, 1.0, SVector(Bc * (1 - 1e-6), 0, 0), k′) ./ 230e9
	@test j ≈ 1.0160585935165837e-17 rtol=1e-13
	@test α ≈ 2.108502371200117e-12 rtol=1e-13
	@testset for f in (1, 1 + 1e-12, 1 + 1e-6, 2, 1e6)
		@test S.electron_coefficients(S.Unpolarized(), el, 1.0, S.OrderedFieldView(SVector(Bc * f, 0, 0), k′)) === S.UnpolarizedCoefficients(0.0, 0.0)
	end
end


@testitem "Transfer coefficients: algebra" begin
	import Synchray as S

	u = S.UnpolarizedCoefficients(1.0, 2.0)
	l = S.LinearCoefficients(1.0, 0.5, 2.0, -0.25)
	@test isbits(u) && isbits(l)
	@test u + S.UnpolarizedCoefficients(3.0, 4.0) === S.UnpolarizedCoefficients(4.0, 6.0)
	@test l + S.LinearCoefficients(1.0, 1.0, 1.0, 1.0) === S.LinearCoefficients(2.0, 1.5, 3.0, 0.75)
	@test 2 * u === S.UnpolarizedCoefficients(2.0, 4.0)
	@test 0.5 * l === S.LinearCoefficients(0.5, 0.25, 1.0, -0.125)
	@test zero(l) === S.LinearCoefficients(0.0, 0.0, 0.0, 0.0)
	@test zero(u) === S.UnpolarizedCoefficients(0.0, 0.0)
	# promotion; unpolarized embeds into linear with zero Q terms
	@test S.UnpolarizedCoefficients(1f0, 2.0) === u
	@test S.UnpolarizedCoefficients(1f0, 2f0) + u === S.UnpolarizedCoefficients(2.0, 4.0)
	@test S.LinearCoefficients(u) === S.LinearCoefficients(1.0, 0.0, 2.0, 0.0)
	@test S._lift(S.LinearlyPolarized(), u) === S.LinearCoefficients(u)
	@test S._lift(S.Unpolarized(), u) === u
	@test u ≈ S.UnpolarizedCoefficients(1.0 + 1e-12, 2.0)
	@test !(l ≈ S.LinearCoefficients(1.0, 0.6, 2.0, -0.25))
	# kinds do not mix
	@test_throws MethodError u + l
	# a polarized answer carries the axis, an unpolarized one none
	b = SVector(0.0, 1.0, 0.0)
	@test S.with_axis(S.Unpolarized(), u, b) === u
	@test S.with_axis(S.LinearlyPolarized(), l, b) === (l, b)
	@test S.with_axis(S.LinearlyPolarized(), u, nothing) === (u, nothing)
	@test_throws MethodError S.with_axis(S.LinearlyPolarized(), l, nothing)
	@test_throws MethodError S.with_axis(S.LinearlyPolarized(), u, b)
end


@testitem "TangledOrderedMixture = f·ordered + (1−f)·tangled, all pitch distributions" begin
	import Synchray as S

	ne = 1.3
	b = 0.9 * normalize(SVector(1.0, 0.3, 2.0))
	k′ = S.photon_k(2.0, normalize(SVector(0.2, 0.0, 1.0)))
	pops(model) = ((; ne, model),)
	models = (
		iso = S.ScalingLawElectrons(; p=3.2, Cj=0.7, Ca=0.3),
		aniso = S.ScalingLawElectrons(; p=2.5, pitch=S.AnisotropicPitch(0.5), Cj=0.7, Ca=0.3),
		sinpow = S.ScalingLawElectrons(; p=2.5, pitch=S.SinPowerPitch(2.0), Cj=0.7, Ca=0.3),
		phys = S.PowerLawElectrons(; p=2.5, γmin=10.0, γmax=1e5),
	)
	# (jI, jQ, αI, αQ) in the field basis: f·ordered + (1−f)·tangled, with ordered from the closed-form power-law
	# coefficients and tangled the numerical direction average of the ordered coefficients (aniso, sinpow)
	expected = Dict(
		(:iso, 1/3) => (0.3154949304390636, 0.013048388697659601, 0.020779471436031028, 0.0005320628257695473),
		(:iso, 2/3) => (0.1835335666934782, 0.02609677739531923, 0.01139246950504274, 0.0010641256515390967),
		(:aniso, 1/3) => (0.4258330631670391, 0.04096420120738686, 0.026495675714507293, 0.0016969884050325595),
		(:aniso, 2/3) => (0.29777094837024953, 0.08192840241477373, 0.016547537533705844, 0.003393976810065119),
		(:sinpow, 1/3) => (0.4956706715820085, 0.0032526938750706636, 0.033919907727173404, 0.00013474652570840282),
		(:sinpow, 2/3) => (0.25457305881793635, 0.006505387750141327, 0.017221960996908595, 0.00026949305141680564),
		(:phys, 1/3) => (4.5994640931505636e-17, 2.588182426917898e-18, 3.234140825162213e13, 1.163154117999625e12),
		(:phys, 2/3) => (2.835855549293989e-17, 5.1763648538357945e-18, 1.8432392688588113e13, 2.326308235999251e12),
	)
	@testset for name in keys(models), f in (1/3, 2/3)
		model = models[name]
		mixture = S.TangledOrderedMixture(b, f)
		c = @inferred S.field_coefficients(S.LinearlyPolarized(), pops(model), mixture, k′)
		@test c ≈ S.LinearCoefficients(expected[(name, f)]...) rtol=(name == :aniso ? 1e-11 : 1e-14)   # aniso: the model's quadrature
		# the combination itself, and Stokes I alone the same as its I terms
		ordered = S.field_coefficients(S.LinearlyPolarized(), pops(model), b, k′)
		tangled = S.field_coefficients(S.LinearlyPolarized(), pops(model), S.FullyTangled(norm(b)), k′)
		@test tangled isa S.UnpolarizedCoefficients
		@test c === f * ordered + (1 - f) * S.LinearCoefficients(tangled)
		@test S.field_coefficients(S.Unpolarized(), pops(model), mixture, k′) === S.UnpolarizedCoefficients(c.jI, c.αI)
	end
end


@testitem "FullyTangled = direction average of the ordered coefficients, all pitch distributions" setup=[Coeffs] begin
	import Synchray as S

	ne = 1.3
	B = 0.9
	k′ = S.photon_k(2.0, normalize(SVector(0.2, 0.0, 1.0)))
	n̂ = normalize(SVector(0.2, 0.0, 1.0))
	e = normalize(cross(n̂, SVector(0.0, 1.0, 0.0)))
	# midpoint rule over the field–photon angle θ, directions weighted by sinθ/2
	θs = range(0, π; length=4001)[1:end-1] .+ π / 8000
	diravg(model) = sum(θ -> sin(θ) * π / 8000 .* SVector(Coeffs.jα(model, ne, B .* (sin(θ) .* e .+ cos(θ) .* n̂), k′)), θs)
	models = (
		S.ScalingLawElectrons(; p=3.2, Cj=0.7, Ca=0.3),
		S.ScalingLawElectrons(; p=2.5, pitch=S.AnisotropicPitch(0.5), Cj=0.7, Ca=0.3),
		S.ScalingLawElectrons(; p=3.1, pitch=S.AnisotropicPitch(3.0), Cj=0.7, Ca=0.3),
		S.ScalingLawElectrons(; p=2.5, pitch=S.SinPowerPitch(2.0), Cj=0.7, Ca=0.3),
		S.ScalingLawElectrons(; p=2.2, pitch=S.SinPowerPitch(0.7), Cj=0.7, Ca=0.3),
		S.PowerLawElectrons(; p=2.5, γmin=10.0, γmax=1e5, pitch=S.AnisotropicPitch(0.2)),
	)
	@testset for model in models
		avg = diravg(model)
		@test SVector(Coeffs.jα(model, ne, S.FullyTangled(B), k′)) ≈ avg rtol=1e-11
		# the mixture at f = 0, whatever the ordered direction
		@test SVector(Coeffs.jα(model, ne, S.TangledOrderedMixture(B * normalize(SVector(1.0, 0.3, 2.0)); ordered_fraction=0.0), k′)) ≈ avg rtol=1e-11
		@test SVector(Coeffs.jα(S.prepare_for_computations(model), ne, S.FullyTangled(B), k′)) ≈ avg rtol=1e-11
	end
end


@testitem "Electron populations" begin
	import Synchray as S
	using Unitful
	using InteractiveUtils: code_llvm

	geometry = S.Geometries.Conical(; rotation_local_to_lab=RotY(0.0), φj=0.1, z=1.0..10.0)
	velocity = S.VelocitySpec(S.Directions.Axial(), S.gamma, S.Profiles.Constant(2.0))
	ne1 = S.Profiles.Axial(S.PowerLaw(-2; val0=2.0, s0=1.0))
	ne2 = S.Profiles.Axial(S.PowerLaw(-1; val0=0.5, s0=1.0))
	m1 = S.ScalingLawElectrons(; p=2.5, Cj=1.0, Ca=0.3)
	m2 = S.ScalingLawElectrons(; p=3.1, pitch=S.AnisotropicPitch(0.4), Cj=0.4, Ca=1.0)
	m3 = S.BrokenPowerLaw(S.ScalingLawElectrons; γmin=1, p_low=2.0, p_high=3.0, γ_break=S.Profiles.Axial(S.PowerLaw(1; val0=1e2, s0=1.0)), Cj=0.2, Ca=0.1)
	region(B, electrons) = S.EmissionRegion(; geometry, velocity, emission=S.SynchrotronEmission(; B, electrons)) |> S.prepare_for_computations
	Bs = (
		ordered = S.BFieldSpec(S.Profiles.Axial(S.PowerLaw(-1; val0=3.0, s0=1.0)), S.Directions.HelicalAT(0.4), identity),
		tangled = S.BFieldSpec(S.Profiles.Axial(S.PowerLaw(-1; val0=3.0, s0=1.0)), S.Directions.Scalar(), b -> S.FullyTangled(b)),
		mixture = S.BFieldSpec(S.Profiles.Axial(S.PowerLaw(-1; val0=3.0, s0=1.0)), S.Directions.HelicalAT(0.4), b -> S.TangledOrderedMixture(b; ordered_fraction=0.6)),
	)

	@test S.SynchrotronEmission(; B=Bs.ordered, electrons=ne1 => m1).electrons === S.ElectronPopulation(ne1, m1)
	@test S.SynchrotronEmission(; B=Bs.ordered, electrons=(ne1 => m1, S.ElectronPopulation(ne2, m2))).electrons === (S.ElectronPopulation(ne1, m1), S.ElectronPopulation(ne2, m2))
	@test (@set region(Bs.ordered, ne1 => m1).emission.electrons = ne2 => m2).emission.electrons === S.ElectronPopulation(ne2, m2)

	const x4 = S.FourPosition(0.0, 0.25, 0.1, 4.0)
	const k′ = S.photon_k(2.0, normalize(SVector(0.3, 0.1, 1.0)))
	coeffs(K, obj) = S.coefficients(K, S.medium_at(obj, x4), k′)
	@testset "two populations = sum of each, $Bname" for (Bname, B) in pairs(Bs)
		both = region(B, (ne1 => m1, ne2 => m2))
		(r1, r2) = (region(B, ne1 => m1), region(B, ne2 => m2))
		@test (@inferred coeffs(S.Unpolarized(), both)) ≈ coeffs(S.Unpolarized(), r1) + coeffs(S.Unpolarized(), r2) rtol=1e-15
		(c, b′) = @inferred coeffs(S.LinearlyPolarized(), both)
		(c1, b1) = coeffs(S.LinearlyPolarized(), r1)
		(c2, b2) = coeffs(S.LinearlyPolarized(), r2)
		@test b′ === b1 === b2
		@test c ≈ c1 + c2 rtol=1e-15
		@test S.electron_density(both, x4) ≈ S.electron_density(r1, x4) + S.electron_density(r2, x4)
		# optical depths add along a ray, and so do emissions without absorption
		ray = S.RayZ(; x0=S.FourPosition(0.0, 0.3, 0.0, 0.0), k=2.0, nz=64)
		@test S.render(ray, both, S.OpticalDepth()) ≈ S.render(ray, r1, S.OpticalDepth()) + S.render(ray, r2, S.OpticalDepth()) rtol=1e-14
		thin(m) = @set m.Ca = 0.0
		@test S.render(ray, region(B, (ne1 => thin(m1), ne2 => thin(m2)))) ≈ S.render(ray, region(B, ne1 => thin(m1))) + S.render(ray, region(B, ne2 => thin(m2))) rtol=1e-14
	end

	@testset "a population whose model has profile parameters" begin
		both = region(Bs.ordered, (ne1 => m1, ne2 => m3))
		@test coeffs(S.Unpolarized(), both) ≈
			coeffs(S.Unpolarized(), region(Bs.ordered, ne1 => m1)) + coeffs(S.Unpolarized(), region(Bs.ordered, ne2 => m3)) rtol=1e-15
		@test S.model_at(m3, geometry, x4).γ_break ≈ 1e2 * 4.0
		@test S.is_time_independent(both)
		@test !S.is_time_independent(region(Bs.tangled, (ne1 => m1, S.Profiles.Raw((geom, x4) -> 1.0) => m2)))
	end

	@testset "single population: no overhead over a 1-tuple, allocation-free" begin
		single = region(Bs.mixture, ne1 => m1)
		one = region(Bs.mixture, (ne1 => m1,))
		two = region(Bs.mixture, (ne1 => m1, ne2 => m2))
		llvm_lines(obj, K) = count(==('\n'), sprint(io -> code_llvm(io, coeffs, (typeof(K), typeof(obj)); debuginfo=:none)))
		@testset for K in (S.Unpolarized(), S.LinearlyPolarized())
			@test coeffs(K, single) === coeffs(K, one)
			@test llvm_lines(single, K) == llvm_lines(one, K) < llvm_lines(two, K)
			allocs(obj) = (coeffs(K, obj); @allocated coeffs(K, obj))
			@test allocs(single) == allocs(two) == 0
		end
	end

	@testset "Float32: inferred medium query" begin
		r32 = S.to_float_type(Float32, region(Bs.mixture, (ne1 => m1, ne2 => m2)))
		p = S.medium_at(r32, S.to_float_type(Float32, x4))
		k32 = S.to_float_type(Float32, k′)
		@test (@inferred S.coefficients(S.Unpolarized(), p, k32)) isa S.UnpolarizedCoefficients
		@test (@inferred S.coefficients(S.LinearlyPolarized(), p, k32)) isa Tuple{S.LinearCoefficients, SVector{3, Float32}}
	end

	@testset "density code units" begin
		em = S.SynchrotronEmission(; B=S.BFieldSpec(S.Profiles.Constant(1.0u"Gauss"), S.Directions.Scalar(), S.FullyTangled), electrons=(S.Profiles.Constant(2.0u"m^-3") => m1, S.Profiles.Constant(1.0u"cm^-3") => m2))
		@test map(pop -> pop.ne.val, S.to_code_units(em).electrons) == (2e-6, 1.0)
	end
end


@testitem "Transfer step: type-stable for populations and CombinedMedium" begin
	import Synchray as S

	ne = S.Profiles.Axial(S.PowerLaw(-2; val0=1e3, s0=1e17))
	B = S.BFieldSpec(S.Profiles.Axial(S.PowerLaw(-1; val0=0.1, s0=1e17)), S.Directions.HelicalAT(0.5), identity)
	pl = S.PowerLawElectrons(; p=2.5, γmin=10.0, γmax=1e5)
	jet(electrons) = S.EmissionRegion(;
		geometry = S.Geometries.Conical(; rotation_local_to_lab=RotY(1.0), φj=0.05, z=1e17..1e19),
		velocity = S.VelocitySpec(S.Directions.Axial(), S.gamma, S.Profiles.Constant(5.0)),
		emission = S.SynchrotronEmission(; B, electrons)) |> S.prepare_for_computations
	single = jet(ne => pl)
	two = jet((ne => pl, ne => S.PowerLawElectrons(; p=3.0, γmin=100.0, pitch=S.AnisotropicPitch(0.5))))
	media = (; single, two, combined = S.CombinedMedium(single, two))
	targets = (S.Intensity(), S.StokesLinear(), S.OpticalDepth(), S.SpectralIndex(), (S.Intensity(), S.OpticalDepth()))
	@testset for T in (Float32, Float64), name in keys(media), what in targets
		obj = S.to_float_type(T, media[name])
		ray = S.RayZ(; x0=S.FourPosition(zero(T), T(1e18), zero(T), zero(T)), k=T(5e9), nz=32)
		st = S.RayState(ray)
		acc = S._init_acc(typeof(what), S.frequency(ray))
		@inferred S._integrate_ray_step(acc, obj, ray.x0 + T(1e18) * S.direction4(ray), st, T(1e10))
		res = @inferred S.render(ray, obj, what)
		@test all(x -> all(isfinite, x) && eltype(x) == T, res)
	end
end
