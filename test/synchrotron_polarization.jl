@testmodule Modes begin
	import Synchray as S
	# (ν′j, ν′α) of the medium `obj` at `x4`
	jα(obj, x4, k′) = let c = S.coefficients(S.Unpolarized(), S.medium_at(obj, x4), k′)
		(c.j, c.α)
	end
	# its linear coefficients as normal modes (⊥, ∥): emission (j⊥, j∥) and absorption (α⊥, α∥)
	modes(obj, x4, k′) = let (c, _) = S.coefficients(S.LinearlyPolarized(), S.medium_at(obj, x4), k′)
		((perp = (c.jI + c.jQ) / 2, par = (c.jI - c.jQ) / 2), (perp = c.αI + c.αQ, par = c.αI - c.αQ))
	end
end


@testitem "Polarized synchrotron coeffs - basic" setup=[Modes] begin
	import Synchray as S
	using Test

	ν = 2.0
	x4 = S.FourPosition(0.0, 0.0, 0.0, 0.0)
	k′ = S.photon_k(ν, SVector(0.0, 0.0, 1.0))
	u0 = S.FourVelocity(SVector(0.0, 0.0, 0.0))
	ne0 = 1.3
	B0 = 0.9
	z = 0.0..1.0

	cases = (
		S.ScalingLawElectrons(; p=3.2, Cj=0.7, Ca=0.3),
		S.ScalingLawElectrons(; p=2.5, pitch=S.AnisotropicPitch(0.5), Cj=0.7, Ca=0.3),
	)

	@testset for electrons in cases
		slab = S.UniformSynchrotronSlab(; z, u0, B0=SVector(B0, 0.0, 0.0), electrons=S.Profiles.Constant(ne0) => electrons)
		(j, a) = Modes.modes(slab, x4, k′)
		(jI, αI) = Modes.jα(slab, x4, k′)

		@test isfinite(j.perp) && isfinite(j.par)
		@test isfinite(a.perp) && isfinite(a.par)
		@test j.perp ≥ 0 && j.par ≥ 0
		@test a.perp ≥ 0 && a.par ≥ 0
		@test (j.perp + j.par) ≈ jI rtol=5e-15 atol=0
		@test (a.perp + a.par)/2 ≈ αI rtol=5e-15 atol=0
	end
end


@testitem "Polarized synchrotron coeffs - FullyTangled" begin
	import Synchray as S
	using Test

	ν = 2.0
	x4 = S.FourPosition(0.0, 0.0, 0.0, 0.0)
	k′ = S.photon_k(ν, SVector(0.0, 0.0, 1.0))
	u0 = S.FourVelocity(SVector(0.0, 0.0, 0.0))
	ne0 = 1.3
	B0 = 0.9
	z = 0.0..1.0

	electrons = S.ScalingLawElectrons(; p=3.2, Cj=0.7, Ca=0.3)
	slab = S.UniformSynchrotronSlab(; z, u0, B0=S.FullyTangled(B0), electrons=S.Profiles.Constant(ne0) => electrons)
	# no preferred direction: unpolarized coefficients, no axis
	p = S.medium_at(slab, x4)
	@test (@inferred S.coefficients(S.LinearlyPolarized(), p, k′)) === (S.coefficients(S.Unpolarized(), p, k′), nothing)
end


@testitem "Polarized synchrotron coeffs - TangledOrderedMixture" setup=[Modes] begin
	import Synchray as S
	using Test

	ν = 2.0
	x4 = S.FourPosition(0.0, 0.0, 0.0, 0.0)
	k′ = S.photon_k(ν, SVector(0.0, 0.0, 1.0))
	u0 = S.FourVelocity(SVector(0.0, 0.0, 0.0))
	ne0 = 1.3
	B0 = 0.9
	z = 0.0..1.0
	electrons = S.ScalingLawElectrons(; p=3.2, Cj=0.7, Ca=0.3)
	b = SVector(B0, 0.0, 0.0)

	@testset "f=0 depolarized" begin
		field = S.TangledOrderedMixture(b, 0.0)
		slab = S.UniformSynchrotronSlab(; z, u0, B0=field, electrons=S.Profiles.Constant(ne0) => electrons)
		(j, a) = Modes.modes(slab, x4, k′)
		(jI, αI) = Modes.jα(slab, x4, k′)

		@test j.perp ≈ j.par rtol=1e-14
		@test a.perp ≈ a.par rtol=1e-14
		@test (j.perp + j.par) ≈ jI rtol=5e-15 atol=0
		@test (a.perp + a.par)/2 ≈ αI rtol=5e-15 atol=0
	end

	@testset "f=1 ordered" begin
		field_mixed = S.TangledOrderedMixture(b, 1.0)
		slab_mixed = S.UniformSynchrotronSlab(; z, u0, B0=field_mixed, electrons=S.Profiles.Constant(ne0) => electrons)
		(j_mixed, a_mixed) = Modes.modes(slab_mixed, x4, k′)

		slab_ordered = S.UniformSynchrotronSlab(; z, u0, B0=b, electrons=S.Profiles.Constant(ne0) => electrons)
		(j_ordered, a_ordered) = Modes.modes(slab_ordered, x4, k′)

		@test j_mixed.perp ≈ j_ordered.perp rtol=1e-14
		@test j_mixed.par ≈ j_ordered.par rtol=1e-14
		@test a_mixed.perp ≈ a_ordered.perp rtol=1e-14
		@test a_mixed.par ≈ a_ordered.par rtol=1e-14
	end

	@testset "f=2/3 intermediate" begin
		field = S.TangledOrderedMixture(b, 2/3)
		slab = S.UniformSynchrotronSlab(; z, u0, B0=field, electrons=S.Profiles.Constant(ne0) => electrons)
		(j, a) = Modes.modes(slab, x4, k′)
		(jI, αI) = Modes.jα(slab, x4, k′)

		@test j.perp > 1.2j.par
		@test 0.1 < (j.perp - j.par) / (j.perp + j.par) < 0.6
		@test (j.perp + j.par) ≈ jI rtol=5e-15 atol=0
		@test (a.perp + a.par)/2 ≈ αI rtol=5e-15 atol=0

		slab_ordered = S.UniformSynchrotronSlab(; z, u0, B0=b, electrons=S.Profiles.Constant(ne0) => electrons)
		(j_ord, _) = Modes.modes(slab_ordered, x4, k′)
		pol_frac = (j.perp - j.par) / (j.perp + j.par)
		pol_frac_ord = (j_ord.perp - j_ord.par) / (j_ord.perp + j_ord.par)

		@test 0.1 < pol_frac < 0.9pol_frac_ord
	end

	@testset "Viewing angle dependence" begin
		field = S.TangledOrderedMixture(b, 2/3)
		slab = S.UniformSynchrotronSlab(; z, u0, B0=field, electrons=S.Profiles.Constant(ne0) => electrons)

		k_perp = S.photon_k(ν, SVector(0.0, 0.0, 1.0))
		(j_perp, _) = Modes.modes(slab, x4, k_perp)
		pol_frac_perp = (j_perp.perp - j_perp.par) / (j_perp.perp + j_perp.par)

		k_oblique = S.photon_k(ν, normalize(SVector(1.0, 0.0, 1.0)))
		(j_oblique, _) = Modes.modes(slab, x4, k_oblique)
		pol_frac_oblique = (j_oblique.perp - j_oblique.par) / (j_oblique.perp + j_oblique.par)

		@test 0.1 < pol_frac_perp < 0.6
		@test 0.1 < pol_frac_oblique < 0.6
	end

	@testset "EVPA matches ordered field" begin
		χ = 0.42
		b_oblique = SVector(B0 * cos(χ), B0 * sin(χ), 0.0)

		slab_ordered = S.UniformSynchrotronSlab(; z, u0, B0=b_oblique, electrons=S.Profiles.Constant(ne0) => electrons)
		ray = S.RayZ(; x0=x4, k=k′, nz=40)
		S_ordered = S.render(ray, slab_ordered, S.StokesLinear())
		evpa_ordered = S.evpa(S_ordered)

		@testset for f in [1/3, 2/3, 10/11]
			field_mixed = S.TangledOrderedMixture(b_oblique, f)
			slab_mixed = S.UniformSynchrotronSlab(; z, u0, B0=field_mixed, electrons=S.Profiles.Constant(ne0) => electrons)
			S_mixed = S.render(ray, slab_mixed, S.StokesLinear())
			evpa_mixed = S.evpa(S_mixed)

			@test evpa_mixed ≈ evpa_ordered rtol=1e-12

			pol_deg_ordered = √(S_ordered.Q^2 + S_ordered.U^2) / S_ordered.I
			pol_deg_mixed = √(S_mixed.Q^2 + S_mixed.U^2) / S_mixed.I
			@test 0.1 < pol_deg_mixed < 0.95pol_deg_ordered
		end

		field_depol = S.TangledOrderedMixture(b_oblique, 0.0)
		slab_depol = S.UniformSynchrotronSlab(; z, u0, B0=field_depol, electrons=S.Profiles.Constant(ne0) => electrons)
		S_depol = S.render(ray, slab_depol, S.StokesLinear())
		pol_deg_depol = √(S_depol.Q^2 + S_depol.U^2) / S_depol.I
		@test pol_deg_depol < 1e-10
	end
end

@testitem "Polarized synchrotron coeffs - AnisotropicPitch + TangledOrderedMixture" setup=[Modes] begin
	import Synchray as S
	using Test

	ν = 2.0
	x4 = S.FourPosition(0.0, 0.0, 0.0, 0.0)
	k′ = S.photon_k(ν, SVector(0.0, 0.0, 1.0))
	u0 = S.FourVelocity(SVector(0.0, 0.0, 0.0))
	ne0 = 1.3
	B0 = 0.9
	z = 0.0..1.0
	b = SVector(B0, 0.0, 0.0)

	@testset "η=1 matches IsotropicPitch" begin
		p = 3.2
		electrons_iso = S.ScalingLawElectrons(; p, Cj=0.7, Ca=0.3)
		electrons_aniso = S.ScalingLawElectrons(; p, pitch=S.AnisotropicPitch(1.0), Cj=0.7, Ca=0.3)

		for f in [0.0, 2/3, 1.0]
			field = S.TangledOrderedMixture(b, f)

			slab_iso = S.UniformSynchrotronSlab(; z, u0, B0=field, electrons=S.Profiles.Constant(ne0) => electrons_iso)
			slab_aniso = S.UniformSynchrotronSlab(; z, u0, B0=field, electrons=S.Profiles.Constant(ne0) => electrons_aniso)

			(jI_iso, αI_iso) = Modes.jα(slab_iso, x4, k′)
			(jI_aniso, αI_aniso) = Modes.jα(slab_aniso, x4, k′)

			@test jI_aniso ≈ jI_iso rtol=1e-12
			@test αI_aniso ≈ αI_iso rtol=1e-12

			(j_iso, a_iso) = Modes.modes(slab_iso, x4, k′)
			(j_aniso, a_aniso) = Modes.modes(slab_aniso, x4, k′)

			@test j_aniso.perp ≈ j_iso.perp rtol=1e-12
			@test j_aniso.par ≈ j_iso.par rtol=1e-12
			@test a_aniso.perp ≈ a_iso.perp rtol=1e-12
			@test a_aniso.par ≈ a_iso.par rtol=1e-12
		end
	end

	@testset "f=0 depolarized for anisotropic electrons" begin
		electrons = S.ScalingLawElectrons(; p=2.5, pitch=S.AnisotropicPitch(0.5), Cj=0.7, Ca=0.3)
		field = S.TangledOrderedMixture(b, 0.0)
		slab = S.UniformSynchrotronSlab(; z, u0, B0=field, electrons=S.Profiles.Constant(ne0) => electrons)

		(j, a) = Modes.modes(slab, x4, k′)
		(jI, αI) = Modes.jα(slab, x4, k′)

		# Should be depolarized
		@test j.perp ≈ j.par rtol=1e-14
		@test a.perp ≈ a.par rtol=1e-14
		@test (j.perp + j.par) ≈ jI rtol=5e-15 atol=0
		@test (a.perp + a.par)/2 ≈ αI rtol=5e-15 atol=0
	end

	@testset "f=1 matches ordered anisotropic field" begin
		electrons = S.ScalingLawElectrons(; p=2.5, pitch=S.AnisotropicPitch(0.5), Cj=0.7, Ca=0.3)

		field_mixed = S.TangledOrderedMixture(b, 1.0)
		slab_mixed = S.UniformSynchrotronSlab(; z, u0, B0=field_mixed, electrons=S.Profiles.Constant(ne0) => electrons)
		(j_mixed, a_mixed) = Modes.modes(slab_mixed, x4, k′)

		slab_ordered = S.UniformSynchrotronSlab(; z, u0, B0=b, electrons=S.Profiles.Constant(ne0) => electrons)
		(j_ordered, a_ordered) = Modes.modes(slab_ordered, x4, k′)

		@test j_mixed.perp ≈ j_ordered.perp rtol=1e-14
		@test j_mixed.par ≈ j_ordered.par rtol=1e-14
		@test a_mixed.perp ≈ a_ordered.perp rtol=1e-14
		@test a_mixed.par ≈ a_ordered.par rtol=1e-14
	end

	@testset "f=2/3 intermediate polarization" begin
		electrons = S.ScalingLawElectrons(; p=2.5, pitch=S.AnisotropicPitch(0.5), Cj=0.7, Ca=0.3)
		field = S.TangledOrderedMixture(b, 2/3)
		slab = S.UniformSynchrotronSlab(; z, u0, B0=field, electrons=S.Profiles.Constant(ne0) => electrons)

		(j, a) = Modes.modes(slab, x4, k′)
		(jI, αI) = Modes.jα(slab, x4, k′)

		# Should be polarized but not fully
		@test j.perp > j.par
		@test 0.1 < (j.perp - j.par) / (j.perp + j.par) < 0.9
		@test (j.perp + j.par) ≈ jI rtol=5e-15 atol=0
		@test (a.perp + a.par)/2 ≈ αI rtol=5e-15 atol=0

		# Polarization should be less than fully ordered case
		slab_ordered = S.UniformSynchrotronSlab(; z, u0, B0=b, electrons=S.Profiles.Constant(ne0) => electrons)
		(j_ord, _) = Modes.modes(slab_ordered, x4, k′)
		pol_frac = (j.perp - j.par) / (j.perp + j.par)
		pol_frac_ord = (j_ord.perp - j_ord.par) / (j_ord.perp + j_ord.par)

		@test 0.1 < pol_frac < 0.95pol_frac_ord
	end

	@testset "EVPA matches ordered field" begin
		electrons = S.ScalingLawElectrons(; p=2.5, pitch=S.AnisotropicPitch(0.5), Cj=0.7, Ca=0.3)
		χ = 0.42
		b_oblique = SVector(B0 * cos(χ), B0 * sin(χ), 0.0)

		slab_ordered = S.UniformSynchrotronSlab(; z, u0, B0=b_oblique, electrons=S.Profiles.Constant(ne0) => electrons)
		ray = S.RayZ(; x0=x4, k=k′, nz=40)
		S_ordered = S.render(ray, slab_ordered, S.StokesLinear())
		evpa_ordered = S.evpa(S_ordered)

		@testset for f in [1/3, 2/3, 10/11]
			field_mixed = S.TangledOrderedMixture(b_oblique, f)
			slab_mixed = S.UniformSynchrotronSlab(; z, u0, B0=field_mixed, electrons=S.Profiles.Constant(ne0) => electrons)
			S_mixed = S.render(ray, slab_mixed, S.StokesLinear())
			evpa_mixed = S.evpa(S_mixed)

			@test evpa_mixed ≈ evpa_ordered rtol=1e-12

			pol_deg_ordered = √(S_ordered.Q^2 + S_ordered.U^2) / S_ordered.I
			pol_deg_mixed = √(S_mixed.Q^2 + S_mixed.U^2) / S_mixed.I
			@test 0.1 < pol_deg_mixed < 0.95pol_deg_ordered
		end

		# f=0 should be fully depolarized
		field_depol = S.TangledOrderedMixture(b_oblique, 0.0)
		slab_depol = S.UniformSynchrotronSlab(; z, u0, B0=field_depol, electrons=S.Profiles.Constant(ne0) => electrons)
		S_depol = S.render(ray, slab_depol, S.StokesLinear())
		pol_deg_depol = √(S_depol.Q^2 + S_depol.U^2) / S_depol.I
		@test pol_deg_depol < 1e-10
	end

	@testset "Anisotropy effect on polarization" begin
		p = 2.5
		field = S.TangledOrderedMixture(b, 2/3)

		# η < 1: electrons along field
		electrons_along = S.ScalingLawElectrons(; p, pitch=S.AnisotropicPitch(0.3), Cj=0.7, Ca=0.3)
		slab_along = S.UniformSynchrotronSlab(; z, u0, B0=field, electrons=S.Profiles.Constant(ne0) => electrons_along)
		(j_along, _) = Modes.modes(slab_along, x4, k′)

		# η > 1: electrons perpendicular to field
		electrons_perp = S.ScalingLawElectrons(; p, pitch=S.AnisotropicPitch(3.0), Cj=0.7, Ca=0.3)
		slab_perp = S.UniformSynchrotronSlab(; z, u0, B0=field, electrons=S.Profiles.Constant(ne0) => electrons_perp)
		(j_perp, _) = Modes.modes(slab_perp, x4, k′)

		# Both should be polarized but with different degrees
		pol_frac_along = (j_along.perp - j_along.par) / (j_along.perp + j_along.par)
		pol_frac_perp = (j_perp.perp - j_perp.par) / (j_perp.perp + j_perp.par)

		@test pol_frac_along > 0.01
		@test pol_frac_perp > 0.01
		# The magnitudes should differ due to different anisotropies
		@test abs(pol_frac_along - pol_frac_perp) > 0.01
	end
end


@testitem "Polarized synchrotron coeffs - helpers" begin
	import Synchray as S
	using Test

	@testset "Polarized invariants" begin
		ν = 2.0
		x4 = S.FourPosition(0.0, 0.0, 0.0, 0.0)
		k′ = S.photon_k(ν, SVector(0.0, 0.0, 1.0))
		u0 = S.FourVelocity(SVector(0.0, 0.0, 0.0))
		ne0 = 1.3
		B0 = 0.9
		z = 0.0..1.0

		electrons = S.ScalingLawElectrons(; p=3.2, Cj=0.7, Ca=0.3)
		slab = S.UniformSynchrotronSlab(; z, u0, B0=SVector(B0, 0.0, 0.0), electrons=S.Profiles.Constant(ne0) => electrons)
		(c, b′) = S.coefficients(S.LinearlyPolarized(), S.medium_at(slab, x4), k′)
		ν_ref = 3.0  # reference frequency (≠ local ν=2) to exercise the ν_ref³ renormalization
		(cinv, b′inv) = S.invariant_coefficients(S.LinearlyPolarized(), S.medium_at(slab, x4), k′, ν_ref)
		@test b′inv === b′ === SVector(B0, 0.0, 0.0)
		# 𝓙̂ = ν′j·(ν_ref/ν′)³ (ν′=ν here, slab at rest), 𝓐 = ν′α
		@test cinv ≈ S.LinearCoefficients(c.jI * (ν_ref / ν)^3, c.jQ * (ν_ref / ν)^3, c.αI, c.αQ)
	end
end


@testitem "Linear-polarized uniform slab transfer" begin
	import Synchray as S
	using Test
	using Rotations

	struct ConstPolarizedSlab{TZ,TU,TB,TJ,TA} <: S.AbstractMedium
		z::TZ
		u0::TU
		B0::TB
		j_mode::TJ
		a_mode::TA
	end

	S.z_interval(obj::ConstPolarizedSlab, ray::S.Ray) = S._slab_z_interval(obj.z, ray)
	S.four_velocity(obj::ConstPolarizedSlab, x4) = obj.u0
	# modes (⊥, ∥): jI = j⊥ + j∥, jQ = j⊥ − j∥, αI = (α⊥ + α∥)/2, αQ = (α⊥ − α∥)/2
	linear(obj::ConstPolarizedSlab) = S.LinearCoefficients(sum(obj.j_mode), -(obj.j_mode...), sum(obj.a_mode) / 2, -(obj.a_mode...) / 2)
	S.coefficients(K::S.LinearlyPolarized, obj::ConstPolarizedSlab, x4, k′) = S.with_axis(K, S.frequency(k′) * linear(obj), obj.B0)
	S.coefficients(K::S.Unpolarized, obj::ConstPolarizedSlab, x4, k′) = let c = linear(obj)
		S.frequency(k′) * S.UnpolarizedCoefficients(c.jI, c.αI)
	end

	ν = 2.0
	# Pick χ so that e_perp (the +Q axis) is at angle χ from the camera x-axis.
	χ = 0.31
	B′ = SVector(-sin(χ), cos(χ), 0.0)
	
	z = 0.0 .. 1.0
	u0 = S.FourVelocity(SVector(0.0, 0.0, 0.0))

	# Choose coefficients so Δτ is safely above the linear threshold.
	j_mode = SVector(1.7, 0.4)   # (⊥, ∥)
	a_mode = SVector(2.0, 1.0)
	obj = ConstPolarizedSlab(z, u0, B′, j_mode, a_mode)

	ray = S.RayZ(; x0=S.FourPosition(0.0, 0.0, 0.0, 0.0), k=S.photon_k(ν, SVector(0.0, 0.0, 1.0)), nz=40)

	S_cam = S.render(ray, obj, S.StokesLinear())
	
	# Analytic solution over the physical slab length, independent of sampling.
	seg = S.z_interval(obj, ray)
	Λtot = S.width(seg) / ν

	# u=0 => ν′=ν and invariants are simple.
	Jinv = j_mode / (ν^2)
	Ainv = a_mode * ν
	Iinv_mode(m) = (m[1] / m[2]) * (1 - exp(-m[2] * Λtot))
	Iinv_perp = Iinv_mode((Jinv[1], Ainv[1]))
	Iinv_par = Iinv_mode((Jinv[2], Ainv[2]))
	
	# Field Stokes basis uses +Q along e_perp, so Q_f = I_perp - I_par and U_f=0.
	S_f_inv = S.StokesIQU(Iinv_perp + Iinv_par, Iinv_perp - Iinv_par, 0.0)
	R_fc = RotMatrix{2}(2χ)  # field → camera basis is a −χ rotation, so (Q,U) rotate by +2χ
	S_cam_expected = S.rotate_QU(R_fc, S_f_inv) * ν^3

	@test S_cam.I ≈ S_cam_expected.I rtol=1e-12
	@test S_cam.Q ≈ S_cam_expected.Q rtol=1e-12
	@test S_cam.U ≈ S_cam_expected.U rtol=1e-12
	@test abs(S_cam.U) > 0

	@testset "Depolarized limit matches scalar I" begin
		j0 = 0.8
		a0 = 1.3
		obj0 = ConstPolarizedSlab(z, u0, B′, SVector(j0/2, j0/2), SVector(a0, a0))
		I = S.render(ray, obj0, S.Intensity())
		S0 = S.render(ray, obj0, S.StokesLinear())
		@test S0.I ≈ I
		@test S0.Q ≈ 0 atol=1e-12
		@test S0.U ≈ 0 atol=1e-12
	end
end


@testitem "Synchrotron slab polarization limits (thin/thick, velocity invariance)" begin
	import Synchray as S
	using Test

	p = 3.2
	electrons = S.ScalingLawElectrons(; p, Cj=0.7, Ca=0.3)
	ν = 2.0
	z = 0.0 .. 1.0
	ray = S.RayZ(; x0=S.FourPosition(0.0, 0.0, 0.0, 0.0), k=S.photon_k(ν, SVector(0.0, 0.0, 1.0)), nz=80)

	Πj = S._Pi_j(p)
	Πα = S._Pi_a(p)
	Πthick = let
		Sperp = (1 + Πj) / (1 + Πα)
		Spar = (1 - Πj) / (1 - Πα)
		(Sperp - Spar) / (Sperp + Spar)
	end

	# Stokes convention (matches the standard astronomy/IAU usage in a fixed sky basis):
	# Q = I_x − I_y and U = I_{45°} − I_{135°}, where angles are measured in the camera
	# screen plane from +x toward +y (right-handed). Therefore for a polarization angle χ
	# relative to +x we expect (Q,U)/I = Π(cos(2χ), sin(2χ)).
	#
	# Here `χ` parameterizes the orientation of the field-aligned +Q axis (e_perp) relative
	# to the camera x-axis.
	# Choose B′ in the screen plane so the +Q axis (e_perp) aligns with camera x (U≈0).
	Bmag = 0.9
	B_align = SVector(0.0, Bmag, 0.0)
	
	# And a rotated field where the camera sees both Q and U.
	χ = 0.23
	B_rot = Bmag * SVector(-sin(χ), cos(χ), 0.0)

	u_rest = S.FourVelocity(SVector(0.0, 0.0, 0.0))
	u_move = S.FourVelocity(SVector(0.0, 0.0, 0.5))
	us = [u_rest, u_move]

	# Helper: scale ne0 so that the actual ray optical depth hits a target τ.
	with_tau(u0, B0, τ_target) = begin
		slab1 = S.UniformSynchrotronSlab(; z, u0, B0, electrons=S.Profiles.Constant(1.0) => electrons)
		τ1 = S.render(ray, slab1, S.OpticalDepth())
		@test τ1 > 0
		ne0 = τ_target / τ1
		S.UniformSynchrotronSlab(; z, u0, B0, electrons=S.Profiles.Constant(ne0) => electrons)
	end

	targets = (
		(τ=1e-4, Π=Πj),
		(τ=40.0, Π=Πthick),
	)

	@testset "Aligned field: U≈0, Q/I matches Π" begin
		for (; τ, Π) in targets
			vals = map(us) do u0
				slab = with_tau(u0, B_align, τ)
				S.render(ray, slab, S.StokesLinear())
			end
			fracQ = map(s -> s.Q / s.I, vals)
			fracU = map(s -> s.U / s.I, vals)
			@test fracQ ≈ [Π, Π]  rtol=3e-3
			@test fracU ≈ [0.0, 0.0]  atol=1e-12
			@test fracQ[1] ≈ fracQ[2]
		end
	end

	@testset "Rotated field: direction matches 2χ law" begin
		for (; τ, Π) in targets
			vals = map(us) do u0
				slab = with_tau(u0, B_rot, τ)
				S.render(ray, slab, S.StokesLinear())
			end
			fracQ = map(s -> s.Q / s.I, vals)
			fracU = map(s -> s.U / s.I, vals)
			Qexp = Π * cos(2χ)
			Uexp = Π * sin(2χ)
			@test fracQ ≈ [Qexp, Qexp] rtol=3e-3
			@test fracU ≈ [Uexp, Uexp] rtol=3e-3
			@test fracQ[1] ≈ fracQ[2]
			@test fracU[1] ≈ fracU[2]
		end
	end
end

@testitem "StokesLinear: PolarizedTypes API on results" begin
	import Synchray as S
	using PolarizedTypes: StokesParams, CoherencyMatrix, LinBasis, CirBasis
	using Test

	# thin uniform slab at rest, field in the screen plane at angle χ + π/2 from e1: the EVPA is χ
	χ = 0.3
	slab = S.UniformSynchrotronSlab(; z=0.0..1.0, u0=S.FourVelocity(SVector(0.0, 0.0, 0.0)),
		B0=SVector(-sin(χ), cos(χ), 0.0), electrons=S.Profiles.Constant(1.0) => S.ScalingLawElectrons(; p=2.5, Cj=1.0, Ca=0.01))
	ray = S.RayZ(; x0=S.FourPosition(0.0, 0.0, 0.0, 0.0), k=1.0, nz=10)
	s = S.render(ray, slab, S.StokesLinear())
	@test s isa S.StokesIQU{Float64}
	# two-mode thin slab, I⊥,∥ = j⊥,∥(1 − e^(−α⊥,∥L))/α⊥,∥ (Δτ below the linear-update threshold: rtol 1e-6)
	@test s ≈ [0.9922519032472044, 0.5915220505860278, 0.4046820077516582] rtol=1e-6
	@test StokesParams(s) isa StokesParams{Float64}
	@test StokesParams(s) == [s.I, s.Q, s.U, 0]

	@test S.evpa(s) ≈ χ rtol=1e-12
	@test abs(S.linearpol(s)) / s.I ≈ 0.7223013257046504 rtol=1e-6  # just below Π = (p+1)/(p+7/3) = 0.724: slight absorption
	@test S.mpol(s) ≈ S.linearpol(s) / s.I
	@test S.polarization(s) == [s.Q, s.U, 0]
	@test S.fracpolarization(s) ≈ [s.Q, s.U, 0] / s.I
	(; a, b, evpa, sn) = S.polellipse(s)
	@test [a, b, evpa, sn] ≈ [abs(S.linearpol(s)), 0, χ, 0] atol=1e-14
	@test StokesParams(CoherencyMatrix(s, CirBasis(), LinBasis())) ≈ StokesParams(s)
	@test CoherencyMatrix{CirBasis,LinBasis}(s) == CoherencyMatrix(s, CirBasis(), LinBasis())

	s32 = S.render(S.to_float_type(Float32, ray), S.to_float_type(Float32, slab), S.StokesLinear())
	@test s32 isa S.StokesIQU{Float32}
	@test s32 ≈ s rtol=1e-5
	@test S.evpa(s32) isa Float32
end

@testitem "Polarized transfer: ForwardDiff through emission coefficients only" begin
	import Synchray as S
	using Test
	FD = S.ForwardDiff

	# Dual nₑ makes j, α Dual while the field geometry stays Float64: mode-space broadcasts must widen their eltype.
	# Ordered B ⟂ LOS at rest: each mode has dIₘ/dnₑ = jₘ·L·e^(−αₘL)/nₑ; field +Q is ŷ, camera e1 is x̂ ⇒ Q = −(I⊥ − I∥).
	ray = S.RayZ(; x0=S.FourPosition(0.0, 0.0, 0.0, 0.0), k=1.0, nz=10)
	slab(ne) = S.UniformSynchrotronSlab(; z=0.0 .. 1.0, u0=S.FourVelocity(SVector(0.0, 0.0, 0.0)),
		B0=SVector(1.0, 0.0, 0.0), electrons=S.Profiles.Constant(ne) => S.ScalingLawElectrons(; p=2.5, Cj=1.0, Ca=1.0))
	dS = FD.derivative(ne -> S.render(ray, slab(ne), S.StokesLinear()), 1.0)
	@test dS ≈ [0.2563766754942558, -0.036881651593099085, 0] rtol=1e-12
end

@testitem "Stokes QU rotation" begin
	import Synchray as S
	using Test
	using Rotations

	@testset "basis rotated by χ: (Q,U) rotate by −2χ, inverse is the transpose" begin
		χ = 0.37
		R = S.stokes_QU_rotation(SVector(1, 0, 0), SVector(0, 1, 0), SVector(cos(χ), sin(χ), 0))
		@test R ≈ RotMatrix{2}(-2χ)
		QU0 = SVector(0.7, -1.2)
		@test R' * (R * QU0) ≈ QU0
		@test S.rotate_QU(R, S.StokesIQU(2.0, QU0...)) ≈ [2.0, (R * QU0)...]
	end

	@testset "45° rotation sign check" begin
		# For χ = 45° (π/4), the Stokes rotation is by 2χ = 90°:
		# Q' = U,  U' = -Q.
		R = S.stokes_QU_rotation(SVector(1, 0, 0), SVector(0, 1, 0), SVector(1, 1, 0) / √2)
		@test R ≈ (@SMatrix [0 1; -1 0])

		QU0 = SVector(3, 5)
		QU1 = R * QU0
		@test QU1[1] ≈ QU0[2]
		@test QU1[2] ≈ -QU0[1]
	end

	@testset "Simple geometry gives identity" begin
		ν = 2
		k = S.photon_k(ν, SVector(0, 0, 1))
		u = S.FourVelocity(SVector(0, 0, 0))
		(n′, e1′, e2′) = S.comoving_screen_basis(u, k, SVector(1, 0, 0), SVector(0, 1, 0))

		# Choose B′ so that e_perp aligns with e1′ up to a 180° flip.
		(_, e_perp) = S.linear_polarization_basis_from_B(n′, SVector(0, 1, 0))
		R = S.stokes_QU_rotation(e1′, e2′, e_perp)
		@test R ≈ SMatrix{2,2}(I)
	end

	@testset "Known nonzero rotation in screen plane" begin
		ν = 2
		k = S.photon_k(ν, SVector(0, 0, 1))
		u = S.FourVelocity(SVector(0, 0, 0))
		(n′, e1′, e2′) = S.comoving_screen_basis(u, k, SVector(1, 0, 0), SVector(0, 1, 0))

		# Choose B′ so that e_perp (the +Q axis) is at a known angle χ from e1′.
		χ = 0.41
		B′ = sin(χ) * e1′ - cos(χ) * e2′
		(e_par, e_perp) = S.linear_polarization_basis_from_B(n′, B′)
		@test dot(e_par, B′) ≈ norm(B′)

		Rgeom = S.stokes_QU_rotation(e1′, e2′, e_perp)
		@test Rgeom ≈ RotMatrix{2}(-2χ)
	end

	@testset "Boosted screen basis + identity when B′ projects to e1′" begin
		ν = 2
		k = S.photon_k(ν, SVector(0, 0, 1))
		u = S.FourVelocity(SVector(0.3, 0.2, 0.5))
		(n′, e1′, e2′) = S.comoving_screen_basis(u, k, SVector(1, 0, 0), SVector(0, 1, 0))

		# Basis should remain orthonormal and right-handed in the comoving frame.
		@test norm(n′) ≈ 1
		@test norm(e1′) ≈ 1
		@test norm(e2′) ≈ 1
		@test dot(n′, e1′) ≈ 0  atol=√eps(1.)
		@test dot(n′, e2′) ≈ 0  atol=√eps(1.)
		@test dot(e1′, e2′) ≈ 0  atol=√eps(1.)
		@test cross(n′, e1′) ≈ e2′

		# Construct B′ with a nonzero component along n′, while e_perp aligns with e1′ (up to a 180° flip).
		B′ = -e2′ + 0.2 * n′
		(_, e_perp) = S.linear_polarization_basis_from_B(n′, B′)
		R = S.stokes_QU_rotation(e1′, e2′, e_perp)
		@test R ≈ SMatrix{2,2}(I)
	end

	@testset "Edge cases (expected failures / non-finite outputs)" begin
		ν = 2
		u0 = S.FourVelocity(SVector(0, 0, 0))

		@testset "Ray parallel to camera axes" begin
			kx = S.photon_k(ν, SVector(1, 0, 0))
			ky = S.photon_k(ν, SVector(0, 1, 0))
			# Z-camera basis (x̂, ŷ) degenerates when ray is along x̂ or ŷ
			@test_throws AssertionError S.comoving_screen_basis(u0, kx, SVector(1, 0, 0), SVector(0, 1, 0))
			@test_throws AssertionError S.comoving_screen_basis(u0, ky, SVector(1, 0, 0), SVector(0, 1, 0))
		end

		@testset "Magnetic field degeneracies" begin
			n = SVector(0, 0, 1)
			(e_par, e_perp) = S.linear_polarization_basis_from_B(n, SVector(0, 0, 0))
			@test norm(e_par) ≈ 1
			@test norm(e_perp) ≈ 1

			(e_par, e_perp) = S.linear_polarization_basis_from_B(n, n)
			@test norm(e_par) ≈ 1
			@test norm(e_perp) ≈ 1
		end

		@testset "Arbitrary basis for zero direction" begin
			(e1, e2) = S._arbitrary_screen_basis(SVector(0, 0, 0))
			@test any(!isfinite, e1) || any(!isfinite, e2)
		end
	end
end

@testitem "Polarized rendering: rotated screen basis and arbitrary-angle rays" begin
	import Synchray as S
	using Test
	using Rotations

	ν = 2.0
	ne0 = 1.3
	Bmag = 0.9
	z = 0.0 .. 1.0
	u0 = S.FourVelocity(SVector(0.0, 0.0, 0.0))
	electrons = S.ScalingLawElectrons(; p=3.2, Cj=0.7, Ca=0.3)

	@testset "Rotated screen basis: Stokes QU rotation" begin
		# Slab with B along Y → in standard basis: Q > 0, U ≈ 0
		B = SVector(0.0, Bmag, 0.0)
		slab = S.UniformSynchrotronSlab(; z, u0, B0=B, electrons=S.Profiles.Constant(ne0) => electrons)

		# Reference: standard Z-ray with default screen basis (e1=x̂, e2=ŷ)
		ray_std = S.RayZ(; x0=S.FourPosition(0.0, 0.0, 0.0, 0.0), k=S.photon_k(ν, SVector(0.0, 0.0, 1.0)), nz=80)
		S_std = S.render(ray_std, slab, S.StokesLinear())
		@test S_std.Q > 0
		@test abs(S_std.U) < 1e-12

		# Z-ray with rotated screen basis: e1 rotated by χ in the xy-plane
		@testset "χ=$χ" for χ in [0.3, π/4, 1.1]
			e1_rot = SVector(cos(χ), sin(χ), 0.0)
			e2_rot = SVector(-sin(χ), cos(χ), 0.0)
			k = S.photon_k(ν, SVector(0.0, 0.0, 1.0))
			ray_rot = S.Ray(S.FourPosition(0.0, 0.0, 0.0, 0.0), k, e1_rot, e2_rot, 80)
			S_rot = S.render(ray_rot, slab, S.StokesLinear())

			# I should be unchanged
			@test S_rot.I ≈ S_std.I rtol=1e-12

			# (Q, U) should rotate by −2χ
			@test SVector(S_rot.Q, S_rot.U) ≈ RotMatrix{2}(-2χ) * SVector(S_std.Q, S_std.U) rtol=1e-12
		end
	end

	@testset "FullyTangled sphere: depolarized from any angle" begin
		R = 1.0
		center = S.FourPosition(0, 0, 0, 0)
		sphere = S.UniformSynchrotronSphere(;
			center, radius=R,
			u0=S.FourVelocity(SVector(0, 0, 0)),
			B0=0.9,
			electrons=S.Profiles.Constant(1.3) => S.ScalingLawElectrons(; p=3.2, Cj=0.7, Ca=0.3),
		)

		# Reference: Z-direction
		ray_z = S.RayZ(; x0=S.FourPosition(0.0, 0.0, 0.0, 0.0), k=S.photon_k(ν, SVector(0.0, 0.0, 1.0)), nz=256)
		S_z = S.render(ray_z, sphere, S.StokesLinear())

		# Arbitrary directions: I should match, Q and U should be ≈ 0
		dirs = [
			SVector(1.0, 0.0, 0.0),
			normalize(SVector(1.0, 0.0, 1.0)),
			normalize(SVector(-0.3, 0.7, 0.5)),
		]

		@testset for n̂ in dirs
			up = abs(dot(SVector(0.0, 1.0, 0.0), n̂)) < 0.9 ? SVector(0.0, 1.0, 0.0) : SVector(1.0, 0.0, 0.0)
			e1 = normalize(cross(up, n̂))
			e2 = cross(n̂, e1)
			k = S.photon_k(ν, n̂)
			origin = -10.0 * n̂
			ray = S.Ray(S.FourPosition(0.0, origin), k, e1, e2, 256)
			S_arb = S.render(ray, sphere, S.StokesLinear())

			# I should match Z-direction (sphere is symmetric)
			@test S_arb.I ≈ S_z.I rtol=1e-6
			# FullyTangled → Q≈0, U≈0
			@test S_arb.Q ≈ 0 atol=1e-12
			@test S_arb.U ≈ 0 atol=1e-12
		end
	end
end

@testitem "Polarized light through a FullyTangled screen" begin
	import Synchray as S
	using RectiGrids

	p = 2.5
	region(geometry, Bwrap; Cj, Ca) = S.EmissionRegion(; geometry,
		emission=S.SynchrotronEmission(
			B=S.BFieldSpec(S.Profiles.Constant(1.0), S.Directions.Scalar(), Bwrap),
			electrons=S.Profiles.Constant(1.0) => S.ScalingLawElectrons(; p, Cj, Ca))) |> S.prepare_for_computations
	screen(x0, u; Cj, Bwrap=b -> S.FullyTangled(b)) =
		region(S.Geometries.Ball(; center=S.Geometries.InertialWorldline(; x0, u), size=1.5), Bwrap; Cj, Ca=0.5)
	# optically thin, ordered field: polarized background
	back = region(S.Geometries.Ball(S.Geometries.StationaryAtOrigin(), 2.0), b -> SVector(b, b / 2, zero(b)); Cj=1.0, Ca=1e-4)
	# with the time at which the observed light crosses z = 4, where the moving screen is centered then
	cams = [
		(S.CameraOrtho(; xys=grid(SVector, range(-1.5, 1.5, 9), range(-1.5, 1.5, 9)), nz=200, ν=1.0, t=0.0), 4.0),
		(S.CameraPerspective(; rotation_local_to_lab=RotY(-0.02) * RotX(-0.01), origin=SVector(0.0, 0.0, 12.0), xys=grid(SVector, range(-0.15, 0.15, 9), range(-0.15, 0.15, 9)), nz=200, ν=1.0, t=0.0), -8.0),
	]

	@testset "basis-free tangled step == basis path with the same coefficients (f = 0 mixture)" for (cam, t_cross) in cams, Cj in (0.0, 1.0)
		img_back = S.render(cam, back, S.StokesLinear())
		@test map(s -> hypot(s.Q, s.U) / s.I, filter(s -> s.I > 0, img_back)) ≈ fill((p + 1) / (p + 7/3), count(s -> s.I > 0, img_back)) rtol=1e-3

		x0, u = S.FourPosition(t_cross, 0.2, -0.1, 4.0), S.FourVelocity(SVector(0.4, -0.2, 0.3))
		via_tangled = S.render(cam, S.CombinedMedium(back, screen(x0, u; Cj)), S.StokesLinear())
		via_mixture = S.render(cam, S.CombinedMedium(back, screen(x0, u; Cj, Bwrap=b -> S.TangledOrderedMixture(SVector(zero(b), b, zero(b)); ordered_fraction=0.0))), S.StokesLinear())
		@test via_tangled ≈ via_mixture rtol=1e-12
	end

	@testset "absorbing tangled screen attenuates every Stokes component by exp(−τ)" begin
		# coarse steps: Δτ above the linear-update threshold, so each step attenuates exactly exponentially
		cam = S.CameraOrtho(; xys=grid(SVector, range(-1.5, 1.5, 9), range(-1.5, 1.5, 9)), nz=20, ν=1.0, t=0.0)
		absorber = screen(S.FourPosition(0.0, 0.0, 0.0, 4.0), S.FourVelocity(SVector(0.0, 0.0, 0.0)); Cj=0.0)
		τ = S.render(cam, absorber, S.OpticalDepth())
		@test maximum(τ) ≈ 0.5 * 0.6444512702131954 * 3.0 rtol=1e-12  # Ca·⟨sin^(9/4)θ⟩ · diameter, through the center
		@test S.render(cam, S.CombinedMedium(back, absorber), S.StokesLinear()) ≈ S.render(cam, back, S.StokesLinear()) .* exp.(-τ) rtol=1e-12
	end
end

@testitem "StokesLinear: result type, unpolarized for a tangled field" begin
	import Synchray as S
	using RectiGrids

	jet(wrap, dir; θ=0.1, Ca=1.0) = S.EmissionRegion(;
		geometry = S.Geometries.Conical(; rotation_local_to_lab=RotY(θ), φj=0.05, z=0.1..50.0),
		velocity = S.VelocitySpec(S.Directions.Radial(), S.gamma, S.Profiles.Constant(3.0)),
		emission = S.SynchrotronEmission(;
			B = S.BFieldSpec(S.Profiles.Axial(S.PowerLaw(-1.0; val0=1.0, s0=1.0)), dir, wrap),
			electrons = S.Profiles.Axial(S.PowerLaw(-2.0; val0=1.0, s0=1.0)) => S.ScalingLawElectrons(; p=2.5, Cj=1.0, Ca))) |> S.prepare_for_computations
	helical = S.Directions.HelicalAT(0.5)
	ordered = jet(identity, helical; Ca=3.0)
	tangled = jet(b -> S.FullyTangled(b), S.Directions.Scalar())
	mixture = jet(b -> S.TangledOrderedMixture(b; ordered_fraction=one(eltype(b)) / 2), helical)
	media = (; ordered, tangled, mixture, combined = S.CombinedMedium(jet(identity, helical; θ=π + 0.1), mixture, jet(b -> S.FullyTangled(b), S.Directions.Scalar(); θ=0.12)))
	cam = S.CameraOrtho(; xys=grid(SVector, range(0.5, 4, 12), range(-0.2, 0.2, 5)), nz=64, ν=1.0, t=0.0)
	@testset for T in (Float64, Float32), name in keys(media)
		img = S.render(S.to_float_type(T, cam), S.to_float_type(T, media[name]), S.StokesLinear())
		@test eltype(img) == S.StokesIQU{T}
		@test count(s -> s.I > 0, img) > 30
		@test (name == :tangled) == all(s -> s.Q == s.U == 0, img)
	end
end

@testitem "polarization EVPA handedness anchor (diagonal B)" begin
	# Pins the ABSOLUTE Stokes-U sign / EVPA rotation sense of the flat Synchray polarized
	# render against physics — ipole-independent. A cardinal-axis anchor is handedness-
	# BLIND (φ_B=90° ⇒ χ=0≡0 under a U→−U flip); a DIAGONAL projected B breaks the degeneracy.
	#
	# Screen convention (Synchray src): e1, e2, n are the columns of the camera rotation (right-handed,
	# e1×e2=n); +Q along e1 (camera.jl); χ = ½·atan2(U,Q) is the E-vector angle measured
	# FROM e1 TOWARD e2 (the +sense fixed by stokes_QU_rotation, polarization.jl).
	# Thin synchrotron ⇒ E ⊥ projected-B ⇒ χ = φ_B + 90° (mod 180), φ_B = B's screen angle (e1→e2).
	#
	# Geometry: RotY(π/2)·RotZ(π/2) ⇒ e1=ŷ, e2=ẑ, LOS n=x̂. B=(ŷ+ẑ)/√2 lies in the screen plane at φ_B=45°.
	# DERIVED physics: χ = 45° + 90° = 135° ≡ −45°. A global U→−U flip would give +45° instead;
	# 135° ≢ 45° (mod 180), so this value is handedness-sensitive.
	import Synchray as S
	using RectiGrids

	Δχ180(a, b) = rem(a - b, 180, RoundNearest)
	function slab_evpa(Bwrap)                       # flat thin synchrotron slab, single pixel
		ball = S.EmissionRegion(;
			geometry = S.Geometries.Ball(S.Geometries.StationaryAtOrigin(), 400.0),
			velocity = nothing,
			emission = S.SynchrotronEmission(
				B = S.BFieldSpec(S.Profiles.Constant(30.0), S.Directions.Scalar(), Bwrap),
				electrons = S.Profiles.Constant(1e5) => S.PowerLawElectrons(; p=2.5, γmin=10.0, γmax=1e5)),
		) |> S.prepare_for_computations
		cam = S.CameraOrtho(; rotation_local_to_lab=RotY(π/2) * RotZ(π/2), xys=grid(SVector, x=[0.0], y=[0.0]), nz=400, ν=1e9, t=0.0)
		τ = S.render(S.camera_ray(cam, SVector(0.0, 0.0)), ball, S.OpticalDepth())
		s = collect(S.render(cam, ball, S.StokesLinear()))[1]
		(; τ, Π = hypot(s.Q, s.U) / s.I, χ = rad2deg(atan(s.U, s.Q)) / 2)
	end

	diag = slab_evpa(b -> b * normalize(SVector(0.0, 1.0, 1.0)))   # φ_B = 45°
	@test diag.τ < 1e-2                                            # optically thin
	@test diag.Π > 0.7                                             # strongly polarized (non-vacuous)
	@test abs(Δχ180(diag.χ, 135.0)) ≤ 2.0    # DERIVED physics: χ = φ_B+90 = 135° (≡−45°); flip ⇒ +45°

	# Metamorphic sensitivity: rotate projected B to φ_B=90° (B=ẑ, the cardinal case) ⇒ χ=0°≡180°.
	# As φ_B rises 45°→90°, χ rises 135°→180° in the SAME e1→e2 sense ⇒ signed Δχ = +45°.
	# A global U→−U flip reverses this to −45°; +45° is safely off the ±90° rem(·,180) branch cut.
	rot = slab_evpa(b -> b * SVector(0.0, 0.0, 1.0))              # φ_B = 90°
	@test abs(Δχ180(rot.χ, 0.0)) ≤ 2.0
	@test Δχ180(rot.χ, diag.χ) ≈ 45.0 atol=2.0   # N→E sense: χ ↑ with φ_B (handedness-locked; flip ⇒ −45°)
end

@testitem "Unitful + EmissionRegion: works; Stokes I matches scalar when α=0" begin
	import Synchray as S
	using Test
	using Unitful, UnitfulAstro
	using RectiGrids

	# For an ordered field, the polarized transfer generally differs from the scalar-I-only
	# pipeline once polarized absorption is present (dichroism generates Q which feeds back
	# into dI/ds). In the absorption-free limit (α=0), both must agree because I is just the
	# line integral of j_I and j_I = j_⊥ + j_∥ by construction.
	region = S.EmissionRegion(;
		geometry=S.Geometries.Conical(rotation_local_to_lab=RotY(0.0), φj=2u"°", z=1e-3u"pc"..50u"pc"),
		velocity=S.VelocitySpec(S.Directions.Axial(), S.beta, S.Profiles.Constant(0.0)),
		emission=S.SynchrotronEmission(
			B=S.BFieldSpec(S.Profiles.Axial(S.PowerLaw(-1; val0=3u"Gauss", s0=1u"pc")), S.Directions.Axial(), b -> b),
			electrons=S.Profiles.Axial(S.PowerLaw(-2; val0=2u"cm^-3", s0=1u"pc")) => S.ScalingLawElectrons(; p=2.5, Cj=1.0, Ca=0.0),
		),
	) |> S.to_code_units

	cam = S.to_code_units(S.CameraOrtho(
		xys=grid(SVector, range(0.01u"pc"..0.1u"pc", 2), range(-0.001u"pc"..0.001u"pc", 2)),
		nz=40,
		ν=230u"GHz",
		t=0u"yr",
	))

	img_I = S.render(cam, region, S.Intensity())
	img_stokes = S.render(cam, region, S.StokesLinear())
	@test getproperty.(img_stokes, :I) ≈ img_I

	img_I_u = S.withunits(S.render, cam, region, S.Intensity())
	img_stokes_u = S.withunits(S.render, cam, region, S.StokesLinear())
	@test getproperty.(img_stokes_u, :I) ≈ img_I_u
end

@testitem "coefficient_kind, needs_polarization_basis" begin
	import Synchray as S

	struct UnknownTarget end

	@testset for (what, K) in [(S.Intensity(), S.Unpolarized()), (S.OpticalDepth(), S.Unpolarized()),
			(S.SpectralIndex(), S.Unpolarized()), (S.StokesLinear(), S.LinearlyPolarized()), (S.Stokes(), S.Polarized())]
		@test (@inferred S.coefficient_kind(what)) === K
	end
	@test_throws MethodError S.coefficient_kind(UnknownTarget())

	# Val(...) of the answer is a compile-time constant, so integrators can gate the basis on it.
	gate(what) = Val(S.needs_polarization_basis(what))
	@testset for (what, expected) in [
			(S.Intensity(), false), (S.StokesLinear(), true), (S.Stokes(), true), (S.OpticalDepth(), false), (S.SpectralIndex(), false),
			((S.Intensity(), S.SpectralIndex()), false), ((S.Intensity(), S.OpticalDepth()), false),
			((S.Intensity(), S.StokesLinear()), true), ((S.OpticalDepth(), S.Intensity(), S.StokesLinear()), true), ((S.Intensity(), S.Stokes()), true)]
		@test (@inferred gate(what)) === Val(expected)
	end
	@test_throws MethodError S.needs_polarization_basis(UnknownTarget())
	@test_throws MethodError S.needs_polarization_basis((S.Intensity(), UnknownTarget()))
end


@testitem "PolarizedCoefficients: algebra, embedding, invariant scaling" begin
	import Synchray as S

	a = S.PolarizedCoefficients(1, 2, 3, 4, 5, 6, 7, 8)
	@test a isa S.PolarizedCoefficients{Int}
	@test S.PolarizedCoefficients(1, 2.0, 3, 4, 5, 6, 7, 8) isa S.PolarizedCoefficients{Float64}
	b = S.PolarizedCoefficients(0.5, 0, 0, 1, 0, 0, 0, 0.25)
	@test a + b ≈ S.PolarizedCoefficients(1.5, 2, 3, 5, 5, 6, 7, 8.25)
	@test 2 * a === S.PolarizedCoefficients(2, 4, 6, 8, 10, 12, 14, 16)
	@test zero(b) === S.PolarizedCoefficients(0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0)
	@test !(a ≈ 2 * a)
	u = S.UnpolarizedCoefficients(2.0, 3.0)
	@test S.PolarizedCoefficients(u) === S._lift(S.Polarized(), u) === S.PolarizedCoefficients(2.0, 0.0, 0.0, 3.0, 0.0, 0.0, 0.0, 0.0)

	coeffs = S.PolarizedCoefficients(1.0, 0.5, 0.2, 2.0, 0.3, 0.1, 0.4, 1.5)
	slab = S.UniformPolarizedSlab(; z=0.0..1.0, u0=S.FourVelocity(SVector(0.0, 0.0, 0.0)), b=SVector(0.0, 1.0, 0.0), coeffs)
	p = S.medium_at(slab, S.FourPosition(0.0, 0.0, 0.0, 0.5))
	k′ = S.photon_k(2.0, SVector(0.0, 0.0, 1.0))
	# ν′ = 2, ν_ref = 3: emission × ν′(ν_ref/ν′)³ = 6.75, absorption and Faraday terms × ν′ = 2
	(c, b′) = @inferred S.invariant_coefficients(S.Polarized(), p, k′, 3.0)
	@test b′ === SVector(0.0, 1.0, 0.0)
	@test c ≈ S.PolarizedCoefficients(6.75, 3.375, 1.35, 4.0, 0.6, 0.2, 0.8, 3.0)
	# the test slab answers the other kinds with its linear and Stokes-I terms
	@test S.coefficients(S.LinearlyPolarized(), p, k′) === (S.LinearCoefficients(2.0, 1.0, 4.0, 0.6), b′)
	@test S.coefficients(S.Unpolarized(), p, k′) === S.UnpolarizedCoefficients(2.0, 4.0)
end


@testitem "Stokes: field structure of full coefficients" begin
	import Synchray as S

	# an electron model with ordered-field full coefficients ∝ ne·B⊥ and an unpolarized tangled average ∝ ne·B
	struct ToyElectrons end
	S.electron_coefficients(::S.Polarized, ::ToyElectrons, ne, f::S.OrderedFieldView) = ne * f.Bperp * S.PolarizedCoefficients(1.0, 0.6, 0.1, 2.0, 1.0, 0.2, 0.3, 5.0)
	S.electron_coefficients(::S.Unpolarized, ::ToyElectrons, ne, f::S.TangledFieldView) = ne * f.B * S.UnpolarizedCoefficients(0.8, 1.6)
	pops = ((; ne=2.0, model=ToyElectrons()),)
	k′ = S.photon_k(1.0, SVector(0.0, 0.0, 1.0))
	b = SVector(0.0, 3.0, 0.0)

	(c, axis) = S.synchrotron_coefficients(S.Polarized(), pops, b, k′)
	@test axis === b
	@test c ≈ S.PolarizedCoefficients(6.0, 3.6, 0.6, 12.0, 6.0, 1.2, 1.8, 30.0)
	(c, axis) = S.synchrotron_coefficients(S.Polarized(), pops, S.FullyTangled(3.0), k′)
	@test axis === nothing
	@test c ≈ S.UnpolarizedCoefficients(4.8, 9.6)
	# f·ordered + (1 − f)·(tangled average, embedded): f = 1/4
	(c, axis) = S.synchrotron_coefficients(S.Polarized(), pops, S.TangledOrderedMixture(b; ordered_fraction=0.25), k′)
	@test axis === b
	@test c ≈ S.PolarizedCoefficients(5.1, 0.9, 0.15, 10.2, 1.5, 0.3, 0.45, 7.5)
end


@testitem "Full-Stokes step: exact against the matrix exponential" begin
	import Synchray as S
	using Random
	FD = S.ForwardDiff

	K(c) = [c.αI c.αQ 0 c.αV; c.αQ c.αI c.ρV 0; 0 -c.ρV c.αI c.ρQ; c.αV 0 -c.ρQ c.αI]
	# exp of the augmented matrix maps (S, 1) to (O·S + W·J, 1), O = e^(−KΔ), W = ∫₀^Δ e^(−Ks) ds
	augmented_exp(c, Δ) = exp([-K(c) * Δ [c.jI, c.jQ, 0, c.jV] * Δ; zeros(1, 5)])
	reference(Sv, c, Δ) = (augmented_exp(c, Δ) * [Sv; 1])[1:4]
	# normwise error of the step, relative to |O|·|S| + |W·J|
	steperr(Sv, c, Δ) = let E = augmented_exp(S.to_float_type(Float64, c), Float64(Δ)), S64 = Float64.(collect(Sv))
		maximum(abs, collect(S._rt_step_polarized(Sv, c, Δ)) - (E * [S64; 1])[1:4]) / (maximum(abs.(E[1:4, 1:4]) * abs.(S64)) + maximum(abs, E[1:4, 5]))
	end
	normKΔ(c, Δ) = (c.αI + abs(c.αQ) + abs(c.αV) + abs(c.ρQ) + abs(c.ρV)) * Δ
	# rounding of the inputs: an error ∝ the optical and Faraday depths of the step
	conditioning(c, Δ) = max(1, c.αI * Δ, hypot(c.ρQ, c.ρV) * Δ)

	logu(rng, lo, hi) = exp10(lo + (hi - lo) * rand(rng))
	# physical: |(αQ, αV)| ≤ αI; some fully polarized, some unpolarized, some a ⊥ ρ, some without absorption or Faraday terms
	randcoeffs(rng) = begin
		αI = rand(rng) < 0.1 ? 0.0 : logu(rng, -4, 2)
		f = rand(rng) < 0.05 ? 1.0 : rand(rng) < 0.2 ? 0.0 : rand(rng)
		ψ = 2π * rand(rng)
		ρ = rand(rng) < 0.15 ? 0.0 : logu(rng, -4, 2)
		χ = rand(rng) < 0.1 ? ψ + π/2 : 2π * rand(rng)
		S.PolarizedCoefficients(1.0, 0.7, -0.1, αI, αI * f * cos(ψ), αI * f * sin(ψ), ρ * cos(χ), ρ * sin(χ))
	end
	rng = MersenneTwister(1)
	cases = [(randcoeffs(rng), logu(rng, -2, 0.5)) for _ in 1:500]
	mk(αI, αQ, αV, ρQ, ρV) = S.PolarizedCoefficients(1.0, 0.6, -0.2, αI, αQ, αV, ρQ, ρV)
	edge = [(c, Δ) for Δ in (0.03, 1.0, 7.0), s in (0.3, 1.0, 5.0)
		for c in (mk(0.0, 0, 0, 0, s), mk(0.0, 0, 0, s, 0), mk(s, 0.7s, 0.1s, 0, 0), mk(s, s, 0, 0, 0), mk(s, 0.6s, 0.8s, 0, 0),
			mk(s, 0.5s, 0, 0, 2s), mk(s, 0.8s, 0, 0, 0.3s), mk(s, 0.6s, 0.8s, -0.8s, 0.6s), mk(s, s, 0, 0, s), mk(s, 0, 0, 0, 0))]
	# unphysical, |(αQ, αV)| > αI: a growing mode, the same exact solution
	growing = [(mk(0.5, 3.8, 0.1, 0, 0.2), 1.0), (mk(0.2, 0.9, 0, 0, 0), 1.0), (mk(1.5, 4.0, 0, 0.3, 0), 1.0)]

	@testset "$T" for T in (Float64, Float32)
		Sv = S.StokesParams{T}(1.0, 0.4, -0.3, 0.2)
		errs = map(vcat(cases, edge, growing)) do (c, Δ)
			(cT, ΔT) = (S.to_float_type(T, c), T(Δ))
			e = steperr(Sv, cT, ΔT)
			# thin steps: first-order series, error ‖KΔ‖²/6; otherwise exact to rounding
			e / (8eps(T) * conditioning(cT, ΔT) + (normKΔ(cT, ΔT) < 0.01 ? normKΔ(cT, ΔT)^2 / 6 : 0))
		end
		@test all(isfinite, errs)
		@test maximum(errs) < 1
		@test count(((c, Δ),) -> normKΔ(c, Δ) ≥ 0.01, vcat(cases, edge)) > 400

		c = S.to_float_type(T, mk(0.7, 0.3, -0.1, 0.4, 2.0))
		@test (@inferred S._rt_step_polarized(Sv, c, T(0.5))) isa S.StokesParams{T}
		@test (@allocated S._rt_step_polarized(Sv, c, T(0.5))) == 0
		# a zero-length step is the identity
		@test S._rt_step_polarized(Sv, c, zero(T)) === Sv
		# a NaN coefficient shows in every component
		@testset for i in 1:8
			@test all(isnan, S._rt_step_polarized(Sv, S.PolarizedCoefficients(Base.setindex(S._fields(c), T(NaN), i)...), T(0.5)))
		end
	end

	@testset "ForwardDiff: $name" for (name, p) in [
			"all zero" => [0.0, 0, 0, 0, 0], "unpolarized" => [0.5, 0, 0, 0, 0], "unpolarized, thick" => [3.0, 0, 0, 0, 0],
			"rotation, no absorption" => [0.0, 0, 0, 0, 2.0], "conversion, no absorption" => [0.0, 0, 0, 1.5, 0],
			"absorption, no Faraday" => [2.0, 1.2, 0, 0, 0], "fully polarized absorption" => [2.0, 2.0, 0, 0, 1.0],
			"fully polarized absorption, no Faraday" => [2.0, 2.0, 0, 0, 0], "a ⊥ ρ" => [0.5, 0.3, 0, 0, 1.0],
			"nilpotent" => [1.0, 0.6, 0.8, -0.8, 0.6], "generic" => [0.7, 0.3, -0.1, 0.4, 2.0], "just above thin" => [0.01001, 0, 0, 0, 0],
			"growing mode" => [0.5, 2.0, 0.1, 0, 0.2]]
		Sv = S.StokesParams(1.0, 0.4, -0.3, 0.2)
		coeffs(q) = S.PolarizedCoefficients(q[6], q[7], q[8], q[1], q[2], q[3], q[4], q[5])
		q0 = [p; 1.0; 0.5; 0.1]
		J = FD.jacobian(q -> collect(S._rt_step_polarized(Sv, coeffs(q), 1.0)), q0)
		h = 1e-6
		Jfd = reduce(hcat, map(i -> (reference(collect(Sv), coeffs(q0 + h * (1:8 .== i)), 1.0) - reference(collect(Sv), coeffs(q0 - h * (1:8 .== i)), 1.0)) / 2h, 1:8))
		@test all(isfinite, J)
		@test J ≈ Jfd rtol=1e-8
		# along the step, dS/dΔ = J − K·S
		c = coeffs(q0)
		@test FD.derivative(Δ -> S._rt_step_polarized(Sv, c, Δ), 1.0) ≈ [c.jI, c.jQ, 0, c.jV] - K(c) * S._rt_step_polarized(Sv, c, 1.0) rtol=1e-12
	end
end


@testitem "Stokes: analytic slabs" begin
	import Synchray as S

	rest = S.FourVelocity(SVector(0.0, 0.0, 0.0))
	ray(nz) = S.RayZ(; x0=S.FourPosition(0.0, 0.0, 0.0, 0.0), k=1.0, nz)
	coeffs(; jI=0.0, jQ=0.0, jV=0.0, αI=0.0, αQ=0.0, αV=0.0, ρQ=0.0, ρV=0.0) = S.PolarizedCoefficients(jI, jQ, jV, αI, αQ, αV, ρQ, ρV)
	# b = ŷ: the field basis is the camera basis, +Q along x̂
	slab(z, c; b=SVector(0.0, 1.0, 0.0), u0=rest) = S.UniformPolarizedSlab(; z, u0, b, coeffs=c)
	# non-absorbing linearly polarized background, z ∈ [0, 1], and the same with +Q at 45° (U in the camera basis)
	back = slab(0.0..1.0, coeffs(jI=1.0, jQ=0.5))
	back45 = slab(0.0..1.0, coeffs(jI=1.0, jQ=0.5); b=SVector(-sin(π/4), cos(π/4), 0.0))
	@test S.render(ray(3), back, S.Stokes()) ≈ [1, 0.5, 0, 0] rtol=1e-15
	@test S.render(ray(3), back45, S.Stokes()) ≈ [1, 0, 0.5, 0] atol=1e-15
	# negative absorption is an error, as for the scalar targets
	@test_throws AssertionError S.render(ray(3), slab(0.0..1.0, coeffs(jI=1.0, αI=-2.0)), S.Stokes())
	# and for the linear kind, of either mode αI ± αQ; and of unpolarized coefficients under both Stokes targets
	@testset for αQ in (1.5, -1.5)
		@test_throws AssertionError S.render(ray(3), slab(0.0..1.0, coeffs(; jI=1.0, αI=1.0, αQ)), S.StokesLinear())
	end
	@test S.render(ray(3), slab(0.0..1.0, coeffs(jI=1.0, αI=1.0, αQ=1.0)), S.StokesLinear()) isa S.StokesIQU
	@testset for what in (S.StokesLinear(), S.Stokes())
		@test_throws AssertionError S.render(ray(3), S.UniformSlab(0.0..1.0, rest, 1.0, -2.0), what)
	end

	@testset "Faraday rotation by ρV·L, nz = $nz" for nz in (1, 4, 60), b in (SVector(0.0, 1.0, 0.0), SVector(0.6, -0.3, 0.5))
		# (Q, U) = 0.5·(cos ρV, sin ρV): from +Q toward +U for ρV > 0, in any field basis
		@testset for (ρV, expected) in ((0.8, [1, 0.3483533546735827, 0.3586780454497614, 0]), (-0.8, [1, 0.3483533546735827, -0.3586780454497614, 0]),
				(50.0, [1, 0.48248301424605666, -0.13118742685196438, 0]))
			s = S.render(ray(nz), S.CombinedMedium(back, slab(1.0..2.0, coeffs(; ρV); b)), S.Stokes())
			@test s ≈ expected rtol=1e-13
		end
		@test S.evpa(S.render(ray(nz), S.CombinedMedium(back, slab(1.0..2.0, coeffs(ρV=0.8); b)), S.Stokes())) ≈ 0.4 rtol=1e-13
	end

	@testset "Faraday conversion of U into V, nz = $nz" for nz in (1, 5)
		# (U, V) = 0.5·(cos ρQ, sin ρQ)
		@test S.render(ray(nz), S.CombinedMedium(back45, slab(1.0..2.0, coeffs(ρQ=1.3))), S.Stokes()) ≈ [1, 0, 0.13374941431229367, 0.4817790927085965] rtol=1e-13
		# field basis at 22.5°: its (Q, U) = 0.5·(cos 45°, −sin 45°), so V = −0.5·sin 45°·sin ρQ and camera (Q, U) = 0.25·(1 ± cos ρQ)
		tilted = slab(1.0..2.0, coeffs(ρQ=1.3); b=SVector(-sin(π/8), cos(π/8), 0.0))
		@test S.render(ray(nz), S.CombinedMedium(back, tilted), S.Stokes()) ≈ [1, 0.31687470715614685, 0.18312529284385315, -0.3406692634881509] rtol=1e-13
	end

	@testset "Faraday-thick emitting slab, nz = $nz" for nz in (1, 7, 1000)
		# Q + iU = jQ·(e^(iψ) − 1)/(iρV) = jQ·L·(sin x/x)·e^(ix), x = ψ/2 = ρV·L/2 = 10
		s = S.render(ray(nz), slab(0.0..1.0, coeffs(jI=1.0, jQ=0.5, ρV=20.0)), S.Stokes())
		@test s ≈ [1, 0.022823631268190692, 0.0147979484546652, 0] rtol=1e-12
		@test hypot(s.Q, s.U) ≈ 0.02720105554446849 rtol=1e-10
	end

	@testset "optically thick, Kirchhoff: unpolarized at the source function, $T, nz = $nz" for T in (Float64, Float32), nz in (1, 10, 1000)
		# J = B·(αI, αQ, 0, αV): the source function K⁻¹J = (B, 0, 0, 0) for any Faraday terms
		B = 0.7
		(αI, αQ, αV) = (2.0, 1.2, 0.3)
		thick = slab(0.0..100.0, coeffs(; jI=B * αI, jQ=B * αQ, jV=B * αV, αI, αQ, αV, ρQ=0.5, ρV=4.0))
		bright = slab(-1.0..0.0, coeffs(jI=1e3, jQ=500.0, jV=100.0))
		for obj in (thick, S.CombinedMedium(bright, thick))
			s = S.render(S.to_float_type(T, ray(nz)), S.to_float_type(T, obj), S.Stokes())
			@test s isa S.StokesParams{T}
			@test s ≈ [0.7, 0, 0, 0] rtol=20eps(T)
		end
		# saturated: e^(−αI·Δ) underflows in a single step
		saturated = slab(0.0..1e5, coeffs(; jI=B * αI, jQ=B * αQ, jV=B * αV, αI, αQ, αV, ρQ=0.5, ρV=4.0))
		@test S.render(S.to_float_type(T, ray(nz)), S.to_float_type(T, saturated), S.Stokes()) ≈ [0.7, 0, 0, 0] rtol=20eps(T)
	end

	@testset "no Faraday or V terms: the StokesLinear result, u0 = $u0" for u0 in (rest, S.FourVelocity(SVector(0.3, 0.1, 0.4)))
		# per-cell mode optical depths above the scalar thin-step threshold, so both steps are exact
		obj = slab(0.0..1.0, coeffs(jI=1.0, jQ=0.6, αI=2.0, αQ=1.5); b=SVector(0.6, -0.3, 0.5), u0)
		lin = S.render(ray(10), obj, S.StokesLinear())
		s = S.render(ray(10), obj, S.Stokes())
		@test [s.I, s.Q, s.U] ≈ lin rtol=1e-13
		@test s.V == 0
		@test abs(s.U) > 0.01 * s.I
	end

	@testset "a uniform slab is one cell or many" begin
		# all terms nonzero, ‖KΔ‖ ≥ 0.02 per cell
		obj = slab(0.0..2.0, coeffs(jI=1.0, jQ=0.6, jV=-0.1, αI=3.0, αQ=1.5, αV=0.5, ρQ=1.0, ρV=4.0); b=SVector(0.6, -0.3, 0.5))
		one_cell = S.render(ray(1), obj, S.Stokes())
		@testset for nz in (2, 7, 1000)
			@test S.render(ray(nz), obj, S.Stokes()) ≈ one_cell rtol=1e-12
		end
	end

	@testset "moving along the line of sight: δ³ times the comoving slab, β = $β" for β in (0.5, -0.5)
		u0 = S.FourVelocity(SVector(0.0, 0.0, β))
		δ = S.doppler_factor(u0, SVector(0.0, 0.0, 1.0))
		c = coeffs(jI=1.0, jQ=0.6, jV=-0.1, αI=3.0, αQ=1.5, αV=0.5, ρQ=1.0, ρV=4.0)
		@test S.render(ray(5), slab(0.0..1.0, c; u0), S.Stokes()) ≈ δ^3 * S.render(ray(5), slab(0.0..1/δ, c), S.Stokes()) rtol=1e-12
	end

	@testset "ForwardDiff through the render" begin
		# emitting and rotating slab, L = 1: Q + iU = jQ·(e^(iρV) − 1)/(iρV), at ρV = 0.8 its value and ρV-derivative
		FD = S.ForwardDiff
		render_at(ρV) = S.render(ray(4), slab(0.0..1.0, coeffs(; jI=1.0, jQ=0.5, ρV)), S.Stokes())
		@test render_at(0.8) ≈ [1, 0.44834755681220173, 0.18955830665802162, 0] rtol=1e-14
		@test FD.derivative(render_at, 0.8) ≈ [0, -0.12499275267327377, 0.2113996734896747, 0] rtol=1e-12
	end
end


@testitem "Stokes: media without a preferred direction, CombinedMedium, render API" begin
	import Synchray as S
	using RectiGrids
	using Unitful

	ray = S.RayZ(; x0=S.FourPosition(0.0, 0.0, 0.0, 0.0), k=2.0, nz=20)
	rest = S.FourVelocity(SVector(0.0, 0.0, 0.0))
	uniform = S.UniformSlab(0.0..1.0, rest, 0.7, 1.3)
	ball = S.EmissionRegion(geometry=S.Geometries.Ball(S.Geometries.StationaryAtOrigin(), 1.0), emission=S.FixedEmission(S=0.5, α=1.3))
	tangled = S.UniformSynchrotronSlab(; z=0.0..1.0, u0=S.FourVelocity(SVector(0.1, 0.0, 0.3)), B0=S.FullyTangled(0.9),
		electrons=S.Profiles.Constant(1.0) => S.ScalingLawElectrons(; p=2.5, Cj=0.7, Ca=0.3))
	@testset "emission in I only, the Intensity result: $(nameof(typeof(obj)))" for obj in (uniform, ball, tangled)
		s = @inferred S.render(ray, obj, S.Stokes())
		@test s isa S.StokesParams{Float64}
		@test s == [S.render(ray, obj), 0, 0, 0]
	end

	# full polarized background (z ∈ [-2, -1]) behind a FullyTangled absorbing screen
	back = S.UniformPolarizedSlab(; z=(-2.0)..(-1.0), u0=rest, b=SVector(0.6, -0.3, 0.5), coeffs=S.PolarizedCoefficients(1.0, 0.6, -0.1, 0.5, 0.2, 0.05, 0.3, 2.0))
	# Δτ per step above the thin-step threshold: exact exponential attenuation
	absorber = @set tangled.electrons.model = S.ScalingLawElectrons(; p=2.5, Cj=0.0, Ca=3.0)
	τ = S.render(ray, absorber, S.OpticalDepth())
	@test τ > 0.2
	s_back = S.render(ray, back, S.Stokes())
	@test all(x -> abs(x) > 1e-3, s_back)
	@test S.render(ray, S.CombinedMedium(back, absorber), S.Stokes()) ≈ s_back * exp(-τ) rtol=1e-12
	front = @set back.z = 1.0..2.0
	@test S.render(ray, S.CombinedMedium([back, front]), S.Stokes()) == S.render(ray, S.CombinedMedium(back, front), S.Stokes())

	@testset "$T" for T in (Float64, Float32)
		rayT = S.to_float_type(T, ray)
		@testset for obj in (back, absorber, S.CombinedMedium(back, absorber, front))
			@test (@inferred S.render(rayT, S.to_float_type(T, obj), S.Stokes())) isa S.StokesParams{T}
		end
	end

	cam = S.CameraOrtho(; xys=grid(SVector, range(-0.5, 0.5, 3), range(-0.5, 0.5, 2)), nz=20, ν=2.0, t=0.0)
	img = S.render(cam, back, S.Stokes())
	@test eltype(img) == S.StokesParams{Float64}
	@test all(==(s_back), img)
	imgu = S.withunits(S.render, cam, back, S.Stokes())
	@test first(imgu) ≈ s_back * u"erg/s/cm^2/Hz/sr"
end


@testmodule FullStokes begin
	import Synchray as S
	using Synchray: SVector
	# a field of strength B at the angle θ to the photon (+z), projected along x̂
	field_view(θ, ν; B=30.0) = S.OrderedFieldView(B * SVector(sin(θ), 0.0, cos(θ)), S.photon_k(ν, SVector(0.0, 0.0, 1.0)))
	# coefficients per unit length (not times ν): (jI, jQ, jV, αI, αQ, αV, ρQ, ρV)
	per_length(model, θ, ν; B=30.0, ne=1.0) = collect(S._fields(S.electron_coefficients(S.Polarized(), model, ne, field_view(θ, ν; B)))) ./ ν
	ray(ν; nz=1) = S.RayZ(; x0=S.FourPosition(0.0, 0.0, 0.0, 0.0), k=ν, nz)
	const rest = S.FourVelocity(SVector(0.0, 0.0, 0.0))
	slab(z, B0, pops; u0=rest) = S.UniformSynchrotronSlab(; z, u0, B0, electrons=pops)
	# rotation measure per (cm⁻³ μG pc), in rad m⁻²: e³/(2π mₑ² c⁴) with CODATA e, mₑ, c
	const RM_CONSTANT = 0.8119012
	const pc = 3.0856775814913673e18
	const c_m = 299792458.0
end


@testitem "PowerLawElectrons: full coefficients against exact integration" setup=[FullStokes] begin
	import Synchray as S
	using .FullStokes: per_length

	# rimphony (exact integration; B = 30 G, n_e = 1, γmax = 1e7) in this package's convention (j_Q, α_Q negated), per unit
	# length; its ρ less the edge terms at γmin of the flat phase-space core below γmin that its power law includes (zero at
	# γmin = 1): the hard-edged power law. x = ν/(γmin²ν_B sinθ). ρ_Q: Jones & O'Dell overestimates the exact value, most
	# at low x and p = 2, and by ~20% at any x for γmin = 1.
	refs = [
		(; p=2.5, θ=π/3, γmin=10.0, ν=8.397750611285506e12, rtolQ=0.1,  # x = 1.2e3
			exact=[4.338846e-24, 3.141947e-24, 1.361983e-26, 5.030647e-25, 3.880777e-25, 1.873312e-27, 3.515130e-24, 1.418052e-22]),
		(; p=2.5, θ=π/3, γmin=10.0, ν=2.655601915373351e11, rtolQ=0.3,  # x = 37
			exact=[5.782188e-23, 4.186217e-23, 1.020645e-24, 3.769629e-20, 2.907328e-20, 7.889620e-22, 6.749311e-20, 1.407853e-19]),
		(; p=3.0, θ=π/4, γmin=1.0, ν=2.655601915373351e10, rtolQ=0.3,  # x = 450
			exact=[2.133553e-24, 1.592211e-24, 2.034431e-25, 5.021926e-19, 3.939605e-19, 5.521806e-20, 4.800638e-18, 8.400674e-16]),
		# field pointing away from the observer: V terms and ρ_V negative
		(; p=2.0, θ=3π/4, γmin=30.0, ν=2.655601915373350e13, rtolQ=0.25,  # x = 500
			exact=[2.263631e-23, 1.567117e-23, -5.559528e-26, 9.993752e-26, 7.495376e-26, -3.030352e-28, 2.455568e-25, -2.332748e-24]),
	]
	@testset for (; p, θ, γmin, ν, rtolQ, exact) in refs
		c = per_length(S.PowerLawElectrons(; p, γmin, γmax=1e7), θ, ν)
		ratio = c ./ exact
		@test ratio[[1, 2, 4, 5]] ≈ ones(4) rtol=0.015
		@test ratio[[3, 6]] ≈ ones(2) rtol=0.015
		@test ratio[8] ≈ 1 rtol=0.01
		@test ratio[7] ≈ 1 rtol=rtolQ
	end
end


@testitem "PowerLawElectrons: full coefficients, limits and scalings" setup=[FullStokes] begin
	import Synchray as S
	using .FullStokes: per_length, field_view
	FD = S.ForwardDiff

	model = S.PowerLawElectrons(; p=2.5, γmin=10.0, γmax=1e7)
	(θ, ν) = (π/3, 1e13)
	c = per_length(model, θ, ν)
	# the I and Q terms are those of the linear request
	lin = S.electron_coefficients(S.LinearlyPolarized(), model, 1.0, field_view(θ, ν))
	@test c[[1, 2, 4, 5]] ≈ [lin.jI, lin.jQ, lin.αI, lin.αQ] / ν rtol=1e-14
	@test all(>(0), c)
	# field reversal: j_V, α_V, ρ_V odd, the rest even
	@test per_length(model, π - θ, ν) ≈ c .* [1, 1, -1, 1, 1, -1, 1, -1] rtol=1e-12
	# along the line of sight: only the rotation, ρ_V = ρ_V(θ)/cosθ, exact zeros otherwise
	@test per_length(model, 0.0, ν) == [0, 0, 0, 0, 0, 0, 0, c[8] / cos(θ)]
	@test per_length(model, 0.0, ν)[8] ≈ c[8] / cos(θ) rtol=1e-14
	# ρ_V ∝ cosθ (no B⊥ dependence), at fixed B
	@test per_length(model, 1.2, ν)[8] / c[8] ≈ cos(1.2) / cos(θ) rtol=1e-12
	# power laws in ν and B: j_V ∝ B^(1+p/2) ν^(-p/2), α_V ∝ B^((p+3)/2) ν^(-(p+5)/2), ρ_V ∝ B ν^(-2); linear in n_e
	@test per_length(model, θ, 4ν)[[3, 6, 8]] ./ c[[3, 6, 8]] ≈ [4^-1.25, 4^-3.75, 4^-2] rtol=1e-12
	@test per_length(model, θ, ν; B=120.0)[[3, 6, 8]] ./ c[[3, 6, 8]] ≈ [4^2.25, 4^2.75, 4] rtol=1e-12
	@test per_length(model, θ, ν; ne=3.0) ≈ 3c rtol=1e-14
	# ρ_Q: (ν_B⊥/ν)³ at high frequency for p > 2, the bracket [1 - (γmin²ν_B⊥/ν)^(p/2-1)]/(p/2-1) → 1/(p/2-1)
	model3 = S.PowerLawElectrons(; p=3.0, γmin=10.0, γmax=1e7)
	@test per_length(model3, θ, 1e19)[7] / per_length(model3, θ, 1e20)[7] ≈ 1000 rtol=1e-4
	# p = 2: the logarithm, continuous with p → 2
	@test per_length(S.PowerLawElectrons(; p=2.0, γmin=10.0, γmax=1e7), θ, ν) ≈ per_length(S.PowerLawElectrons(; p=2.0 + 1e-7, γmin=10.0, γmax=1e7), θ, ν) rtol=1e-6
	# ρ_V's γmin = 1 limit: the cold-plasma value times ⟨acosh γ/(γ√(γ²-1))⟩, finite
	@test per_length(S.PowerLawElectrons(; p=2.5, γmin=1.0, γmax=1e7), θ, ν)[8] / per_length(S.ColdElectrons(), θ, ν)[8] ≈ 0.5184859 rtol=1e-6

	# FixedExponent exponents (prepare_for_computations), also at the special p = 2, 3
	@testset for p in (2.0, 2.5, 3.0)
		m = S.PowerLawElectrons(; p, γmin=10.0, γmax=1e7)
		@test per_length(S.prepare_for_computations(m), θ, ν) ≈ per_length(m, θ, ν) rtol=1e-12
	end

	# exact zeros with finite derivatives at zero field and at B ∥ line of sight; ρ_V's derivative there is its slope in B∥
	m = S.prepare_for_computations(model)
	coeffs(m, b) = collect(S._fields(S.electron_coefficients(S.Polarized(), m, 1.0, S.OrderedFieldView(b, S.photon_k(ν, SVector(0.0, 0.0, 1.0))))))
	@testset for model in (m, S.ColdElectrons()), b0 in (SVector(0.0, 0.0, 0.0), SVector(0.0, 0.0, 0.4), SVector(0.0, 0.0, -0.4))
		J = FD.jacobian(b -> coeffs(model, b), b0)
		@test all(isfinite, J)
		@test J[8, :] ≈ [0, 0, coeffs(model, SVector(0.0, 0.0, 1.0))[8]] rtol=1e-14
		@test J[1:7, :] == zeros(7, 3)
	end

	@inferred S.electron_coefficients(S.Polarized(), m, 1.0, field_view(θ, ν))
	f32 = S.OrderedFieldView(SVector(15f0, 0f0, 26f0), S.photon_k(1f13, SVector(0f0, 0f0, 1f0)))
	@test (@inferred S.electron_coefficients(S.Polarized(), S.to_float_type(Float32, m), 1f0, f32)) isa S.PolarizedCoefficients{Float32}
	@test (@inferred S.electron_coefficients(S.Polarized(), S.ColdElectrons(), 1f0, f32)) isa S.PolarizedCoefficients{Float32}
	alloc(model, f) = @allocated S.electron_coefficients(S.Polarized(), model, 1.0, f)
	alloc(m, field_view(θ, ν)); alloc(S.ColdElectrons(), field_view(θ, ν))
	@test alloc(m, field_view(θ, ν)) == 0
	@test alloc(S.ColdElectrons(), field_view(θ, ν)) == 0
end


@testitem "ColdElectrons: coefficients, rotation measure and conversion anchors" setup=[FullStokes] begin
	import Synchray as S
	using .FullStokes: per_length, ray, rest, slab, RM_CONSTANT, pc, c_m

	# Huang & Shcherbakov (2011) eq. 47 at Θₑ → 0: ρ_Q = 2πe²Ω₀²sin²θ/(mₑcω³), ρ_V = 4πe²Ω₀cosθ/(mₑcω²) (n_e = 10³, B = 1 G, 1 GHz)
	@test per_length(S.ColdElectrons(), π/2, 1e9; B=1.0, ne=1e3) ≈ [0, 0, 0, 0, 0, 0, 6.619658e-14, 0] rtol=1e-6
	@test per_length(S.ColdElectrons(), 0.0, 1e9; B=1.0, ne=1e3) ≈ [0, 0, 0, 0, 0, 0, 0, 4.729596e-11] rtol=1e-6
	# no emission or absorption for the other requests, nor in a tangled field
	f = S.OrderedFieldView(SVector(0.3, 0.2, 0.5), S.photon_k(1e9, SVector(0.0, 0.0, 1.0)))
	@test S.electron_coefficients(S.Unpolarized(), S.ColdElectrons(), 2.0, f) === S.UnpolarizedCoefficients(0.0, 0.0)
	@test S.electron_coefficients(S.LinearlyPolarized(), S.ColdElectrons(), 2.0, f) === S.LinearCoefficients(0.0, 0.0, 0.0, 0.0)
	@test S.electron_coefficients(S.Unpolarized(), S.ColdElectrons(), 2.0, S.TangledFieldView(1e9, 0.6)) === S.UnpolarizedCoefficients(0.0, 0.0)

	# linearly polarized background at EVPA 0 (+Q along e1 = x̂) behind a cold Faraday screen, 1 pc of n_e = 0.1 cm⁻³ in a
	# 2 μG field along ±z: toward the observer (the photon direction) the EVPA grows, from e1 toward e2, by RM·λ²
	ν = 350e6
	back = S.UniformPolarizedSlab(; z=(-1.0)..0.0, u0=rest, b=SVector(0.0, 1.0, 0.0), coeffs=S.PolarizedCoefficients(1.0, 0.5, 0, 0, 0, 0, 0, 0))
	screen(Bz) = slab(0.0..pc, SVector(0.0, 0.0, Bz), S.Profiles.Constant(0.1) => S.ColdElectrons())
	χ = RM_CONSTANT * 0.1 * 2 * 1 * (c_m / ν)^2
	@test χ ≈ 0.1191348 rtol=1e-6
	# nz = 10: Faraday depth 0.012 per cell, above the thin-step series (relative error ‖KΔ‖²/6)
	@testset for nz in (1, 10), (Bz, χexp) in ((2e-6, χ), (-2e-6, -χ))
		s = S.render(ray(ν; nz), S.CombinedMedium(back, screen(Bz)), S.Stokes())
		@test S.evpa(s) ≈ χexp rtol=1e-6
		@test [s.I, hypot(s.Q, s.U), s.V] ≈ [1, 0.5, 0] atol=1e-12
	end
	# the same screen in front of a power-law source whose field is in the sky plane (no rotation in it): rotated by RM·λ²
	source = slab((-1e17)..0.0, SVector(0.0, 1e-4, 0.0), S.Profiles.Constant(1.0) => S.PowerLawElectrons(; p=2.5, γmin=10.0))
	s0 = S.render(ray(ν), source, S.Stokes())
	@test S.evpa(s0) ≈ 0 atol=1e-14
	@test S.evpa(S.render(ray(ν), S.CombinedMedium(source, screen(2e-6)), S.Stokes())) ≈ χ rtol=1e-6

	# conversion: B = 1 G at 45° in the sky plane (no rotation), n_e = 10³, 10¹³ cm at 1 GHz: ρ_Q·L = 0.6619658; the field
	# basis' +U is the camera's +Q, and the faster mode (E ⊥ B) leads: +U turns into +V, (U, V) = 0.5·(cos, sin)(ρ_Q L)
	back1 = S.UniformPolarizedSlab(; z=(-1.0)..0.0, u0=rest, b=SVector(0.0, 1.0, 0.0), coeffs=S.PolarizedCoefficients(1.0, 0.5, 0, 0, 0, 0, 0, 0))
	converter = slab(0.0..1e13, SVector(1.0, 1.0, 0.0) / √2, S.Profiles.Constant(1e3) => S.ColdElectrons())
	@testset for nz in (1, 7)
		@test S.render(ray(1e9; nz), S.CombinedMedium(back1, converter), S.Stokes()) ≈ [1, 0.5cos(0.6619658), 0, 0.5sin(0.6619658)] rtol=1e-6
	end
end


@testitem "PowerLawElectrons: the sign of circular polarization" setup=[FullStokes] begin
	import Synchray as S
	using .FullStokes: per_length, ray, slab

	# electrons gyrate counterclockwise about B; for B toward the observer the emission is right-handed (IEEE/IAU), V > 0.
	# A thin slab (τ = 1e-4, Faraday depth 0.03) at the first reference point of the exact-integration test:
	# V/I = j_V/j_I = 1.361983e-26 / 4.338846e-24 (rimphony)
	(p, γmin, θ, ν) = (2.5, 10.0, π/3, 8.397750611285506e12)
	model = S.PowerLawElectrons(; p, γmin, γmax=1e7)
	L = 1e-4 / per_length(model, θ, ν)[4]
	@testset for (sgn, θ) in ((1, θ), (-1, π - θ))
		s = S.render(ray(ν), slab(0.0..L, 30 * SVector(sin(θ), 0.0, cos(θ)), S.Profiles.Constant(1.0) => model), S.Stokes())
		@test s.V / s.I ≈ sgn * 3.139040e-3 rtol=0.015
	end

	# an optically thin uniform source's own conversion: its Q, rotated into U (ρ_V), converted into V (ρ_Q):
	# V = j_Q·ρ_V·ρ_Q·L³/6 to leading order, with the sign of the intrinsic j_V·L (Wardle & Homan 2003 eqs. 7, 13: both ∝ cotθ)
	@testset for θ in (θ, π - θ)
		c = per_length(model, θ, ν)
		L = 0.1 / abs(c[8])  # ρ_V·L = 0.1
		coeffs(c) = L * S.PolarizedCoefficients(c...)
		unit_slab(c) = S.UniformPolarizedSlab(; z=0.0..1.0, u0=FullStokes.rest, b=SVector(sin(θ), 0.0, cos(θ)), coeffs=coeffs(c))
		conversion = S.render(ray(ν; nz=20), unit_slab(c .* [1, 1, 0, 0, 0, 0, 1, 1]), S.Stokes()).V
		intrinsic = S.render(ray(ν; nz=20), unit_slab(c .* [1, 1, 1, 0, 0, 0, 0, 0]), S.Stokes()).V
		@test conversion ≈ c[2] * c[8] * c[7] * L^3 / 6 rtol=0.01
		@test intrinsic ≈ c[3] * L rtol=1e-12
		@test sign(conversion) == sign(intrinsic) == sign(cos(θ))
	end
end


@testitem "ThermalElectrons: full coefficients against exact integration" setup=[FullStokes] begin
	import Synchray as S
	using .FullStokes: per_length

	# rimphony (exact integration; B = 30 G, n_e = 1) in this package's convention (j_Q, α_Q negated), per unit length, at
	# ν/ν_B ≥ 100, where its Faraday terms agree with symphony's (susceptibility tensor) within 8%.
	# rtol (emission and absorption, ρ_Q, ρ_V): the measured accuracy of the Dexter (2016) and Shcherbakov (2008) fits there.
	refs = [
		(; Θe=3.0, θ=π/3, ν=8.397750611285506e10, rtol=(0.015, 0.08, 0.015),
			exact=[1.959344e-23, 1.614585e-23, 8.673162e-25, 5.083287e-19, 4.188850e-19, 2.250149e-20, 1.240010e-18, 7.305824e-18]),
		(; Θe=10.0, θ=π/3, ν=8.397750611285506e10, rtol=(0.012, 0.05, 0.012),
			exact=[2.567544e-22, 1.820837e-22, 7.407905e-24, 1.998357e-18, 1.417184e-18, 5.765680e-20, 6.341580e-19, 1.190313e-18]),
		(; Θe=10.0, θ=π/3, ν=8.397750611285507e11, rtol=(0.008, 0.08, 0.015),
			exact=[2.337170e-23, 1.917236e-23, 3.215537e-25, 1.819054e-21, 1.492213e-21, 2.502699e-23, 4.006950e-21, 1.221677e-20]),
		(; Θe=10.0, θ=deg2rad(85), ν=8.397750611285507e11, rtol=(0.008, 0.08, 0.015),
			exact=[3.432805e-23, 2.794960e-23, 7.478526e-26, 2.671802e-21, 2.175358e-21, 5.820645e-24, 5.100094e-21, 2.128921e-21]),
		(; Θe=30.0, θ=π/3, ν=2.655601915373351e12, rtol=(0.008, 0.06, 0.02),
			exact=[1.015409e-22, 7.844909e-23, 6.527879e-25, 2.634359e-22, 2.035269e-22, 1.693581e-24, 2.309141e-22, 1.958865e-22]),
		# below the sign change of ρ_Q (ν < ν_c)
		(; Θe=100.0, θ=π/3, ν=8.397750611285506e10, rtol=(0.006, 0.2, 0.07),
			exact=[2.353916e-22, 1.268151e-22, 3.043222e-24, 1.832087e-19, 9.870203e-20, 2.368583e-21, -4.188145e-20, 1.837776e-20]),
		# mildly relativistic emitting electrons (γ ≈ 6)
		(; Θe=1.0, θ=π/3, ν=8.397750611285506e9, rtol=(0.08, 0.09, 0.008),
			exact=[2.707914e-23, 2.203505e-23, 3.674356e-24, 2.107609e-16, 1.715020e-16, 2.859805e-17, 4.200570e-16, 2.587449e-15]),
	]
	@testset for (; Θe, θ, ν, rtol, exact) in refs
		ratio = per_length(S.ThermalElectrons(Θe), θ, ν) ./ exact
		@test all(isapprox.(ratio[1:6], 1; rtol=rtol[1]))
		@test ratio[7] ≈ 1 rtol=rtol[2]
		@test ratio[8] ≈ 1 rtol=rtol[3]
	end
end


@testitem "ThermalElectrons: full coefficients, limits and structure" setup=[FullStokes] begin
	import Synchray as S
	using .FullStokes: per_length, field_view
	FD = S.ForwardDiff

	model = S.ThermalElectrons(10.0)
	(θ, ν) = (π/3, 1e12)
	c = per_length(model, θ, ν)
	@test all(>(0), c)
	# one Stokes I for every request kind; the linear coefficients are the full ones without V and Faraday terms
	unpol = S.electron_coefficients(S.Unpolarized(), model, 1.0, field_view(θ, ν))
	lin = S.electron_coefficients(S.LinearlyPolarized(), model, 1.0, field_view(θ, ν))
	@test [unpol.j, unpol.α] / ν == c[[1, 4]]
	@test [lin.jI, lin.jQ, lin.αI, lin.αQ] / ν == c[[1, 2, 4, 5]]
	# Kirchhoff: one source function, B_ν, for every Stokes component
	@test c[[1, 2, 3]] ./ c[[4, 5, 6]] ≈ fill(c[1] / c[4], 3) rtol=1e-14
	# field reversal: j_V, α_V, ρ_V odd, the rest even
	@test per_length(model, π - θ, ν) ≈ c .* [1, 1, -1, 1, 1, -1, 1, -1] rtol=1e-12
	# along the line of sight: only the rotation
	@test per_length(model, 0.0, ν)[1:7] == zeros(7)
	# high-frequency limit: the cold-plasma coefficients times K₀/K₂ and K₁/K₂ + 6Θe (SpecialFunctions, Θe = 1)
	hot = per_length(S.ThermalElectrons(1.0), θ, 1e20)
	cold = per_length(S.ColdElectrons(), θ, 1e20)
	@test hot[8] / cold[8] ≈ 0.25911765073716414 rtol=1e-6
	@test hot[7] / cold[7] ≈ 6.370441174631418 rtol=1e-4
	# Θe → 0: the anchors of `ColdElectrons` (Huang & Shcherbakov 2011, n_e = 10³, B = 1 G, 1 GHz)
	@test per_length(S.ThermalElectrons(1e-7), π/2, 1e9; B=1.0, ne=1e3) ≈ [0, 0, 0, 0, 0, 0, 6.619658e-14, 0] rtol=1e-5
	@test per_length(S.ThermalElectrons(1e-7), 0.0, 1e9; B=1.0, ne=1e3) ≈ [0, 0, 0, 0, 0, 0, 0, 4.729596e-11] rtol=1e-5

	# at most 100% polarized: the fits exceed it at small field–photon angles, bounded there and untouched elsewhere
	sweep = map(Iterators.product((0.3, 1.0, 3.0, 30.0), (0.01, 0.1, 0.3, 1.0), (30, 1e3, 1e5))) do (Θe, θ, s)
		f = field_view(θ, s * 8.397751626735478e7)   # ν/ν_B = s at 30 G
		(; full = S.electron_coefficients(S.Polarized(), S.ThermalElectrons(Θe), 1.0, f),
		   lin = S.electron_coefficients(S.LinearlyPolarized(), S.ThermalElectrons(Θe), 1.0, f))
	end
	emitting = filter(p -> p.full.jI > 0, vec(sweep))
	capped = filter(p -> p.full.jQ < p.lin.jQ, emitting)
	uncapped = filter(p -> !(p.full.jQ < p.lin.jQ), emitting)
	@test !isempty(capped) && !isempty(uncapped)
	@test all(p -> hypot(p.full.jQ, p.full.jV) ≈ p.full.jI && hypot(p.full.αQ, p.full.αV) ≈ p.full.αI, capped)
	@test all(p -> hypot(p.full.jQ, p.full.jV) < p.full.jI && p.full.jQ === p.lin.jQ && p.full.αQ === p.lin.αQ, uncapped)

	# exact zeros with finite derivatives at zero field and at B ∥ line of sight; ρ_V's derivative there is its slope in B∥
	coeffs(b) = collect(S._fields(S.electron_coefficients(S.Polarized(), model, 1.0, S.OrderedFieldView(b, S.photon_k(ν, SVector(0.0, 0.0, 1.0))))))
	@testset for b0 in (SVector(0.0, 0.0, 0.0), SVector(0.0, 0.0, 0.4), SVector(0.0, 0.0, -0.4))
		J = FD.jacobian(coeffs, b0)
		@test J[8, :] ≈ [0, 0, coeffs(SVector(0.0, 0.0, 1.0))[8]] rtol=1e-14
		@test J[1:7, :] == zeros(7, 3)
	end

	f32 = S.OrderedFieldView(SVector(15f0, 0f0, 26f0), S.photon_k(1f11, SVector(0f0, 0f0, 1f0)))
	@testset for (K, C) in ((S.Unpolarized(), S.UnpolarizedCoefficients), (S.LinearlyPolarized(), S.LinearCoefficients), (S.Polarized(), S.PolarizedCoefficients))
		@test (@inferred S.electron_coefficients(K, model, 1.0, field_view(θ, ν))) isa C{Float64}
		@test (@inferred S.electron_coefficients(K, S.ThermalElectrons(10f0), 1f0, f32)) isa C{Float32}
		alloc(K, model, f) = @allocated S.electron_coefficients(K, model, 1.0, f)
		alloc(K, model, field_view(θ, ν))
		@test alloc(K, model, field_view(θ, ν)) == 0
	end
end


@testitem "ThermalElectrons: polarized slabs" setup=[FullStokes] begin
	import Synchray as S
	using .FullStokes: per_length, ray, rest

	B0 = SVector(30.0, 0, 10.0)
	mkslab(L) = S.UniformSynchrotronSlab(; z=0..L, u0=rest, B0, electrons=S.Profiles.Constant(1e6) => S.ThermalElectrons(S.Profiles.Constant(1.0)))
	# optically thick in both linear modes (I ± Q absorbed by αI ± αQ, αQ/αI ≈ 0.93 here): the unpolarized blackbody
	# B_ν(Te), whatever the polarized emission and Faraday terms
	@testset for what in (S.Stokes(), S.StokesLinear())
		s = S.render(ray(230e9; nz=1000), mkslab(1e22), what)
		@test s.I ≈ 9.6377279472e-05 rtol=1e-8   # 230 GHz, Θe = 1
		@test maximum(abs, Iterators.drop(s, 1)) < 1e-10 * s.I
	end
	# optically and Faraday thin (ρV ≈ 10⁶ αI here): the polarization of the emission
	c = per_length(S.ThermalElectrons(1.0), atan(3), 230e9; B=norm(B0), ne=1e6)
	L = 1e-9 / c[4]
	@test c[8] * L < 1e-2
	s = S.render(ray(230e9), mkslab(L), S.Stokes())
	@test hypot(s.Q, s.U) / s.I ≈ c[2] / c[1] rtol=1e-4
	@test s.V / s.I ≈ c[3] / c[1] rtol=1e-4
end


@testitem "Stokes: electron populations and field structure with the full coefficients" setup=[FullStokes] begin
	import Synchray as S
	using .FullStokes: field_view

	k′ = S.photon_k(1e12, SVector(0.0, 0.0, 1.0))
	b = SVector(3.0, -1.0, 2.0)
	(pl, cold) = ((; ne=2.0, model=S.PowerLawElectrons(; p=2.5, γmin=10.0)), (; ne=50.0, model=S.ColdElectrons()))
	ordered(pops) = S.field_coefficients(S.Polarized(), pops, b, k′)
	# populations add, in one field view
	@test ordered((pl, cold)) ≈ ordered((pl,)) + ordered((cold,)) rtol=1e-14

	# FullyTangled: the direction average, unpolarized, no Faraday terms (the cold electrons add nothing)
	(c, axis) = S.synchrotron_coefficients(S.Polarized(), (pl, cold), S.FullyTangled(norm(b)), k′)
	@test axis === nothing
	@test c === S.field_coefficients(S.Unpolarized(), (pl,), S.FullyTangled(norm(b)), k′)
	# mixture: f·ordered + (1 − f)·tangled for all eight coefficients
	(c, axis) = S.synchrotron_coefficients(S.Polarized(), (pl, cold), S.TangledOrderedMixture(b; ordered_fraction=0.3), k′)
	@test axis === b
	t = S.field_coefficients(S.Unpolarized(), (pl,), S.FullyTangled(norm(b)), k′)
	o = ordered((pl, cold))
	@test collect(S._fields(c)) ≈ 0.3 * collect(S._fields(o)) + 0.7 * [t.j, 0, 0, t.α, 0, 0, 0, 0] rtol=1e-14
end


@testitem "Stokes() of physical power-law media: render" setup=[FullStokes] begin
	import Synchray as S
	using .FullStokes: ray, rest, slab
	using RectiGrids
	FD = S.ForwardDiff

	# Intensity and StokesLinear as before the full coefficients (values from the preceding version of the package)
	pl = S.Profiles.Constant(30.0) => S.PowerLawElectrons(; p=2.5, γmin=10.0, γmax=1e5)
	moving = slab(0.0..3e16, SVector(0.03, -0.05, 0.02), pl; u0=S.FourVelocity(SVector(0.2, -0.1, 0.4)))
	@test S.render(ray(15e9; nz=64), moving) ≈ 3.35918510831348e-8 rtol=1e-12
	@test S.render(ray(15e9; nz=64), moving, S.StokesLinear()) ≈ [3.3581019352944234e-8, 1.002867173522867e-8, 2.2145207861300377e-8] rtol=1e-12
	jet = S.EmissionRegion(;
		geometry = S.Geometries.Conical(; rotation_local_to_lab=RotY(0.3), φj=0.05, z=3e16..3e19),
		velocity = S.VelocitySpec(S.Directions.Axial(), S.gamma, S.Profiles.Constant(5.0)),
		emission = S.SynchrotronEmission(;
			B = S.BFieldSpec(S.Profiles.Axial(S.PowerLaw(-1; val0=0.5, s0=3e18)), S.Directions.HelicalAT(0.5), identity),
			electrons = S.Profiles.Axial(S.PowerLaw(-2; val0=10.0, s0=3e18)) => S.PowerLawElectrons(; p=2.5, γmin=10.0, γmax=1e5))) |> S.prepare_for_computations
	cam = S.CameraOrtho(; xys = grid(SVector, range(3e17, 2e18, 2), range(-1e16, 1e16, 2)), nz = 64, ν = 15e9, t = 0.0)
	@test vec(collect(S.render(cam, jet))) ≈ [9.83265309290863e-6, 8.612322968627267e-6, 9.557919935913437e-6, 9.085946024425435e-6] rtol=1e-12
	@test vec(collect(S.render(cam, jet, S.StokesLinear()))) ≈ [[1.0702360914809806e-5, 5.228568220518833e-7, -1.0010114145123615e-6], [8.390307772825643e-6, -2.352960045616933e-6, -5.947077675520676e-7],
		[1.0397598696496891e-5, 5.683904629084985e-7, -9.318930987683807e-7], [8.7951923896115e-6, -2.634414534236249e-6, -5.678863381421676e-7]] rtol=1e-12
	# Stokes(): its own (I, Q, U) differ through V and the Faraday terms
	img = S.render(cam, jet, S.Stokes())
	@test eltype(img) == S.StokesParams{Float64}
	@test all(s -> abs(s.V) > 1e-4 * s.I, img)

	# with negligible V and Faraday terms, the StokesLinear result: high γmin (ρ_V ∝ ln γmin/γmin²), low x = ν/(γmin²ν_B sinθ)
	# (ρ_Q/α_I grows with x, ≈ 2 at x = 30) and τ = 0.01: |V|/I ~ 3·10⁻⁵, Faraday depths 2·10⁻⁴ (ρ_V), 0.02 (ρ_Q)
	b = SVector(1e-2, 0.0, 1e-2)
	ν = 30 * 1e8 * 2.799249e4  # x = 30
	faint(L) = slab(0.0..L, b, S.Profiles.Constant(1.0) => S.PowerLawElectrons(; p=2.5, γmin=1e4, γmax=1e8))
	L = 0.01 / S.render(ray(ν), faint(1.0), S.OpticalDepth())
	s = S.render(ray(ν; nz=10), faint(L), S.Stokes())
	lin = S.render(ray(ν; nz=10), faint(L), S.StokesLinear())
	@test [s.I, s.Q, s.U] ≈ lin rtol=2e-4
	@test s.V ≈ 0 atol=1e-4 * s.I

	# a slab moving along the line of sight is δ³ times the slab at rest at ν/δ, with the comoving path length L/δ
	pops = (S.Profiles.Constant(1e3) => S.PowerLawElectrons(; p=2.5, γmin=10.0), S.Profiles.Constant(3.0) => S.ColdElectrons())
	B0 = SVector(0.3, 0.1, 0.2)
	@testset for β in (0.5, -0.5)
		u0 = S.FourVelocity(SVector(0.0, 0.0, β))
		δ = S.doppler_factor(u0, SVector(0.0, 0.0, 1.0))
		@test S.render(ray(5e9; nz=8), slab(0.0..1e15, B0, pops; u0), S.Stokes()) ≈ δ^3 * S.render(ray(5e9 / δ; nz=8), slab(0.0..1e15 / δ, B0, pops), S.Stokes()) rtol=1e-10
	end

	# Float32, type stability, ForwardDiff through the render with respect to n_e and the field strength
	thick = slab(0.0..1e15, B0, pops)
	s = @inferred S.render(ray(5e9; nz=8), thick, S.Stokes())
	@test all(x -> abs(x) > 1e-3 * s.I, s)
	s32 = S.render(S.to_float_type(Float32, ray(5e9; nz=8)), S.to_float_type(Float32, S.prepare_for_computations(thick)), S.Stokes())
	@test s32 isa S.StokesParams{Float32}
	@test s32 ≈ s rtol=1e-4
	at(ne, Bs) = S.render(ray(5e9; nz=8), slab(0.0..1e15, Bs * B0, (S.Profiles.Constant(ne) => S.PowerLawElectrons(; p=2.5, γmin=10.0), S.Profiles.Constant(3.0) => S.ColdElectrons())), S.Stokes())
	h = 1e-6
	@test FD.derivative(ne -> at(ne, 1.0), 1e3) ≈ (at(1e3 * (1 + h), 1.0) - at(1e3 * (1 - h), 1.0)) / (2e3h) rtol=1e-6
	@test FD.derivative(Bs -> at(1e3, Bs), 1.0) ≈ (at(1e3, 1 + h) - at(1e3, 1 - h)) / 2h rtol=1e-6

	# models without full coefficients: the missing method of `electron_coefficients`
	b = SVector(0.3, 0.0, 0.2)
	@testset for model in (S.PowerLawElectrons(; p=2.5, γmin=10.0, pitch=S.AnisotropicPitch(0.5)), S.PowerLawElectrons(; p=2.5, γmin=10.0, pitch=S.SinPowerPitch(2.0)),
			S.ScalingLawElectrons(; p=2.5, Cj=1.0, Ca=1.0), S.BrokenPowerLaw(S.PowerLawElectrons; p_low=2.0, p_high=3.0, γ_break=S.Profiles.Constant(1e3), γmin=10.0))
		err = @test_throws MethodError S.render(ray(5e9), slab(0.0..1e15, b, S.Profiles.Constant(1.0) => model), S.Stokes())
		@test err.value.f === S.electron_coefficients
		@test err.value.args[1] === S.Polarized()
	end
end


@testitem "Stokes: uniform power-law slab against an independent transfer solution" setup=[FullStokes] begin
	import Synchray as S
	using .FullStokes: ray, slab

	# p = 2.5, θ = 60°, B = 0.1 G toward the observer, τ = 1. Expected: the matrix exponential of the transfer equation of
	# `Stokes` with independently evaluated coefficients (comparison/rimphony/compare.jl): j_I, α_I, j_Q, α_Q of the linear
	# request, j_V, α_V from Dexter's integrals with the cutoffs, ρ_Q, ρ_V exact hard-edge (rimphony less the edge terms;
	# ρ_V from its high-frequency kernel for γmin = 100, where rimphony returns NaN). (m_L, EVPA rotation from the
	# StokesLinear result (rad), m_C); tolerances: the package's ρ_Q error at these x = ν/(γmin²ν_B sinθ) (+5%, +39%).
	cases = [
		(; γmin=10.0, ν=43e9, L=2.6734672524781694e22, expected=(0.0011649092347113454, deg2rad(64.48621353690457), 0.007960216095155423), tol=(0.1, deg2rad(2), 0.06)),   # x = 1770
		(; γmin=100.0, ν=43e9, L=8.454245508810972e20, expected=(0.5295229699429782, deg2rad(3.1647539485985994), 0.025229007835747285), tol=(0.002, deg2rad(0.5), 0.3)),  # x = 18
	]
	@testset for (; γmin, ν, L, expected, tol) in cases
		obj = slab(0.0..L, 0.1 * SVector(sin(π/3), 0.0, cos(π/3)), S.Profiles.Constant(1.0) => S.PowerLawElectrons(; p=2.5, γmin, γmax=1e7))
		@test S.render(ray(ν), obj, S.OpticalDepth()) ≈ 1 rtol=1e-12
		s = S.render(ray(ν), obj, S.Stokes())
		lin = S.render(ray(ν), obj, S.StokesLinear())
		@test hypot(s.Q, s.U) / s.I ≈ expected[1] rtol=tol[1]
		@test rem(S.evpa(s) - S.evpa(lin), π, RoundNearest) ≈ expected[2] atol=tol[2]
		@test s.V / s.I ≈ expected[3] rtol=tol[3]
	end
end
