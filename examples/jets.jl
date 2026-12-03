include("helpers.jl")


function bk_jet_image(; render_field, log_path, suffix="", is_cpu=true)
    log_section!(log_path, "bk_jet_image")

    φj = 4u"°"

    jet0 = S.EmissionRegion(
        geometry = Geometries.Conical(; rotation_local_to_lab=RotY(0.0), φj, z=1e-3 .. 50),
        velocity = S.VelocitySpec(Directions.Radial(), S.gamma, Profiles.Transverse(Profiles.LinearInterp(((0.3, 10.0), (0.8, 8.0))))),
        emission = S.SynchrotronEmission(
            B = S.BFieldSpec(Profiles.Axial(S.PowerLaw(-1; val0=1.0, s0=1.0)), Directions.Scalar(), b->S.FullyTangled(b)),
            electrons = Profiles.Axial(S.PowerLaw(-2; val0=1.0, s0=1.0)) => S.ScalingLawElectrons(; p=2.3, Cj=1.0, Ca=0.1),
        ),
    )

    views = (
        (name="inside cone", θ=0.5 * φj),
        (name="small angle", θ=3 * φj),
        (name="large angle", θ=45u"°"),
        (name="counter-jet-like", θ=180u"°" - 3 * φj),
    )
    whats = [
        (what=S.Intensity(), kwargs=p -> (;colormap=:magma, colorscale=SymLog(1e-4*p))),
        (what=S.SpectralIndex(), kwargs=p -> (;colormap=:balance, colorrange=(-3, 3))),
        (what=S.OpticalDepth(), kwargs=p -> (;colormap=:viridis, colorrange=(0, min(6, p)))),
    ]

    fig = Figure()
    for (I, (v, what)) in pairs(collect(Iterators.product(views, whats)))
        pos = fig[Tuple(I)...]
        Axis(pos[1,1]; title="$(v.name), $(what.what|>typeof|>nameof) (θ=$(v.θ))", aspect=DataAspect(), width=300, height=300)
        jet = S.prepare_for_computations(@set jet0.geometry.rotation_local_to_lab = RotY(v.θ))
        img = render_field(jet; extent=3, ν=1, what.what)
        plt = heatmap!(img; what.kwargs(maximum(img))...)
        Colorbar(pos[1,2], plt; tickformat=EngTicks(:symbol))
        hidespines!()
        hidedecorations!()
    end
    resize_to_layout!()
    save(joinpath(outdir, "bk_jet_thin$(suffix).png"), fig)

    # Thick jet with optional adaptive supersampling (CPU only)
    if is_cpu
        for adaptive_supersampling in (false, 4)
            fig = Figure()
            jet0 = @set jet0.emission.electrons.model = S.ScalingLawElectrons(; p=2.3, Cj=1.0, Ca=9.0)
            for (I, (v, what)) in pairs(collect(Iterators.product(views, whats)))
                pos = fig[Tuple(I)...]
                Axis(pos[1,1]; title="$(v.name), $(what.what|>typeof|>nameof) (θ=$(v.θ))", aspect=DataAspect(), width=300, height=300)
                jet = S.prepare_for_computations(@set jet0.geometry.rotation_local_to_lab = RotY(v.θ))
                img = render_field(jet; extent=3, ν=1, what.what, adaptive_supersampling)
                plt = heatmap!(img; what.kwargs(maximum(img))...)
                Colorbar(pos[1,2], plt; tickformat=EngTicks(:symbol))
                hidespines!()
                hidedecorations!()
            end
            resize_to_layout!()
            save(joinpath(outdir, adaptive_supersampling!==false ? "bk_jet_thick_ss$(suffix).png" : "bk_jet_thick$(suffix).png"), fig)
        end
    end
end

function bk_jet_thick_options_image(; render_field, log_path, suffix="")
    log_section!(log_path, "bk_jet_thick_options_image")

    φj = 2u"°"
    θ = 7u"°"
    rotation_local_to_lab = RotY(θ)

    Bscale = Profiles.Axial(S.PowerLaw(-1; val0=1, s0=1))
    Bconfigs = (
        (name="tangled", B=S.BFieldSpec(Bscale, Directions.Scalar(), b -> S.FullyTangled(b))),
        (name="poloidal", B=S.BFieldSpec(Bscale, Directions.Axial(), identity)),
        (name="toroidal", B=S.BFieldSpec(Bscale, Directions.Toroidal(), identity)),
        (name="helical ψ=5°", B=S.BFieldSpec(Bscale, Directions.HelicalAT(5u"°"), identity)),
        (name="helical ψ=85°", B=S.BFieldSpec(Bscale, Directions.HelicalAT(85u"°"), identity)),
        (name="mixture f=1/2", B=S.BFieldSpec(Bscale, Directions.Axial(), b -> S.TangledOrderedMixture(b; ordered_fraction=one(eltype(b)) / 2))),
    )

    models = (
        (name="isotropic", electrons=S.ScalingLawElectrons(; p=2.3, Cj=1, Ca=9)),
        (name="aniso η=1/100", electrons=S.ScalingLawElectrons(; p=2.3, pitch=S.AnisotropicPitch(0.01), Cj=1, Ca=9)),
        (name="aniso η=100", electrons=S.ScalingLawElectrons(; p=2.3, pitch=S.AnisotropicPitch(100), Cj=1, Ca=9)),
    )

    fig = Figure()
    for (r, m) in enumerate(models), (c, bc) in enumerate(Bconfigs)
        pos = fig[r, c]
        Axis(pos[1, 1]; title="$(m.name), $(bc.name)", aspect=DataAspect(), width=300, height=300)

        jet0 = S.EmissionRegion(;
            geometry = Geometries.Conical(; rotation_local_to_lab, φj, z=1e-3 .. 50),
            velocity = S.VelocitySpec(Directions.Radial(), S.beta, Profiles.Constant(0.995)),
            emission = S.SynchrotronEmission(;
                bc.B,
                electrons = Profiles.Axial(S.PowerLaw(-2; val0=1, s0=1)) => m.electrons,
            ),
        ) |> S.prepare_for_computations

        img = render_field(jet0; extent=3, ν=1, what=S.Intensity())
        plt = heatmap!(img; colormap=:magma, colorscale=SymLog(1e-4 * maximum(img)))
        Colorbar(pos[1, 2], plt; tickformat=EngTicks(:symbol))
        hidespines!()
        hidedecorations!()
    end
    resize_to_layout!()
    save(joinpath(outdir, "bk_jet_thick_options$(suffix).png"), fig)
    fig
end


function main(; render_field, log_path, suffix="", is_cpu=true)
    bk_jet_image(; render_field, log_path, suffix, is_cpu)
    bk_jet_thick_options_image(; render_field, log_path, suffix)
end

if abspath(PROGRAM_FILE) == @__FILE__
    logs = init_script(@__FILE__)
    main(; render_field=make_render_cpu(logs.log_cpu), log_path=logs.log_cpu)
    if HAS_METAL
        main(; render_field=make_render_metal(logs.log_metal), log_path=logs.log_metal, suffix="_metal", is_cpu=false)
    end
end
