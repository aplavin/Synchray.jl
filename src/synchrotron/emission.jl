"""
    ElectronPopulation(ne, model)

Electrons of the model `model` with the comoving density profile `ne`, callable as `ne(geom, x4) -> scalar`.
Model parameters may be profiles too (e.g. `ThermalElectrons` Θe, `BrokenPowerLaw` γ_break), resolved by `model_at`.
`SynchrotronEmission` builds it from `ne => model`.
"""
struct ElectronPopulation{Tne, Tm}
    ne::Tne
    model::Tm
end

"""
    model_at(model, geom, x4)

The electron model `model` with its profile-valued parameters evaluated at `(geom, x4)`: plain numbers, as
`electron_coefficients` takes them. Default: `model` itself, for models whose parameters are numbers.
"""
@inline model_at(model, geom, x4) = model

# The population at a point: its density and its model with plain-number parameters.
@inline population_at(pop::ElectronPopulation, geom, x4) = (; ne = pop.ne(geom, x4), model = model_at(pop.model, geom, x4))

@inline is_time_independent(pop::ElectronPopulation) = is_time_independent(pop.ne) && is_time_independent(pop.model)

@unstable to_code_units_own_fields(pop::ElectronPopulation) = @modify(ne -> _profile_to_code_units(ne; valu=UCTX.ne0), pop.ne)

_population(pop::ElectronPopulation) = pop
_population((ne, model)::Pair) = ElectronPopulation(ne, model)
_populations(pops::Tuple) = map(_population, pops)
_populations(pop) = _population(pop)

@inline _as_tuple(pops::Tuple) = pops
@inline _as_tuple(pop::ElectronPopulation) = (pop,)

# One population or a tuple of them: at a point, a tuple of `(; ne, model)`; their total density.
@inline _populations_at(pops, geom, x4) = unrolled_map(@inline(pop -> population_at(pop, geom, x4)), _as_tuple(pops))
@inline _total_density(pops, geom, x4) = unrolled_sum(pop -> pop.ne(geom, x4), _as_tuple(pops))


"""
    SynchrotronEmission(; B, electrons)

Synchrotron emission of electrons in a magnetic field.

All physical quantities are interpreted as **comoving-frame** (plasma rest frame) values. The radiative transfer code
handles the Lorentz transformation of the photon frequency and the Doppler boosting of the resulting intensity
automatically.

# Fields
- `B`: Comoving magnetic field specification (`BFieldSpec` or `BFieldSum`)
- `electrons`: one `ElectronPopulation` or a tuple of them, each given as `ne => model`: the comoving density
  profile `ne(geom, x4)` and the electron model (e.g. `PowerLawElectrons`). Populations add.

# Example
```julia
SynchrotronEmission(; B, electrons = ne => PowerLawElectrons(; p=2.5, γmin=10, γmax=1e5))
SynchrotronEmission(; B, electrons = (ne1 => model1, ne2 => model2))
# relativistic electrons and a cold (Faraday-rotating and converting) population in the same field
SynchrotronEmission(; B, electrons = (ne => PowerLawElectrons(; p=2.5, γmin=10), ne_cold => ColdElectrons()))
```
"""
struct SynchrotronEmission{TB, Te}
    B::TB
    electrons::Te
    SynchrotronEmission(B, electrons) = let pops = _populations(electrons)
        new{typeof(B), typeof(pops)}(B, pops)
    end
end
SynchrotronEmission(; B, electrons) = SynchrotronEmission(B, electrons)

# total over populations
@inline electron_density(em::SynchrotronEmission, geom, x4) = _total_density(em.electrons, geom, x4)

@inline magnetic_field(em::SynchrotronEmission, geom, x4) = magnetic_field(em.B, geom, x4)
@inline magnetic_field(B::BFieldSpec, geom, x4) = B.wrap(B.scale(geom, x4) * field_direction(B.dir, geom, x4))
@inline magnetic_field(B::BFieldSum, geom, x4) =
    B.wrap(unrolled_sum(@inline(((scale, dir),) -> scale(geom, x4) * field_direction(dir, geom, x4)), B.terms))

@inline coefficients(K, em::SynchrotronEmission, geom, x4, k′) =
    synchrotron_coefficients(K, _populations_at(em.electrons, geom, x4), magnetic_field(em, geom, x4), k′)

@inline is_time_independent(em::SynchrotronEmission) =
    is_time_independent(em.B) && unrolled_all(is_time_independent, _as_tuple(em.electrons))
