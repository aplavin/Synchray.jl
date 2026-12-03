"""Light propagation mode: controls the ray advancement direction through spacetime."""
abstract type AbstractLightMode end

"""Slow light: finite light speed (c = 1). Ray advances along the null direction `(1, n̂)`.
The time coordinate at depth s is `t = t_obs + s`. This is the default, physically correct mode."""
struct SlowLight <: AbstractLightMode end

"""Fast light: infinite light speed. Ray advances along the spatial direction `(0, n̂)`.
All events along the ray are at observer time `t = t_obs`."""
struct FastLight <: AbstractLightMode end

@inline _direction4(::SlowLight, n̂::SVector{3}) = FourPosition(one(eltype(n̂)), n̂)
@inline _direction4(::FastLight, n̂::SVector{3}) = FourPosition(zero(eltype(n̂)), n̂)


# Default camera pose: identity rotation in the float type of the pixel coordinates `xys`, and the origin
# in their coordinate type (which may have units).
_identity_rotation(xys) = one(RotMatrix3{typeof(one(float(eltype(eltype(xys)))))})
_zero_origin(xys) = zero(SVector{3, float(eltype(eltype(xys)))})

# a camera's samples stay inside their cells
_check_cell_offset(cell_offset) = @assert -1/2 ≤ cell_offset < 1/2 "cell_offset must be in [-1/2, 1/2)"

"""
	CameraOrtho(; xys, nz, ν, t, rotation_local_to_lab=identity, origin=zero, cell_offset=0, light=SlowLight(), mapfunc=map)

Parallel-ray camera in flat spacetime.

Camera coordinates `(u, v, s)` map to the lab as `r_lab = origin + rotation_local_to_lab * (u, v, s)`: the
camera-frame `x̂`, `ŷ` are the image axes `e1` (right; also the Stokes +Q reference) and `e2` (up), and `ẑ`
is the photon direction `photon_direction(cam)`, toward the observer. Each pixel `(u, v)` in `xys` is the
ray anchored at `origin + u·e1 + v·e2` and propagating along `photon_direction(cam)`; `s` is the depth along it.

# Fields
- `xys`: pixel coordinates `(u, v)`.
- `nz`: positive number of equal integration cells per intersected medium segment.
- `ν`: observing frequency.
- `t`: observer time — the time coordinate assigned to light arriving at the screen plane `s = 0`.
- `rotation_local_to_lab`: a `Rotation{3}`, e.g. `RotY(θ)`; the identity looks along the lab `ẑ`.
- `origin`: lab position of the pixel `(0, 0)` on the screen plane.
- `cell_offset`: sample position within each cell, as a fraction of the cell width from its centre, in `[-1/2, 1/2)`;
  positive is toward the observer. `0` is the midpoint rule. Commonly used for averaging images with jitter.
- `light`: light propagation mode (`SlowLight()` or `FastLight()`).
- `mapfunc`: mapping function applied over `xys` (default `map`; pass a GPU kernel for GPU rendering).
"""
@kwdef struct CameraOrtho{Txys, Tν, Tt, TR<:Rotation{3}, To<:SVector{3}, Tc, TL<:AbstractLightMode, Tf}
	xys::Txys
	nz::Int
	ν::Tν
	t::Tt
	rotation_local_to_lab::TR = _identity_rotation(xys)
	origin::To = _zero_origin(xys)
	cell_offset::Tc = 0
	light::TL = SlowLight()
	mapfunc::Tf = map
	function CameraOrtho(xys, nz, ν, t, rotation_local_to_lab, origin, cell_offset, light, mapfunc)
		_check_cell_offset(cell_offset)
		new{typeof(xys), typeof(ν), typeof(t), typeof(rotation_local_to_lab), typeof(origin), typeof(cell_offset), typeof(light), typeof(mapfunc)}(
			xys, nz, ν, t, rotation_local_to_lab, origin, cell_offset, light, mapfunc)
	end
end


"""
	CameraPerspective(; xys, nz, ν, t, rotation_local_to_lab=identity, origin=zero, cell_offset=0, light=SlowLight(), mapfunc=map)

Perspective (pinhole) camera in flat spacetime.

All rays pass through the pinhole at `origin`. The camera frame is as for `CameraOrtho`; pixel `(u, v)` in
`xys` receives the photon traveling along camera-frame `(−u, −v, 1)` (the pinhole inversion), so `xys` are
tangents of the angle from the optical axis `photon_direction(cam)`: `xys ∈ [-1, 1]` gives a 90° field of view.

# Fields
Same as `CameraOrtho`, but `origin` is the pinhole position and `xys` are angular-tangent pixel coordinates.
"""
@kwdef struct CameraPerspective{Txys, Tν, Tt, TR<:Rotation{3}, To<:SVector{3}, Tc, TL<:AbstractLightMode, Tf}
	xys::Txys
	nz::Int
	ν::Tν
	t::Tt
	rotation_local_to_lab::TR = _identity_rotation(xys)
	origin::To = _zero_origin(xys)
	cell_offset::Tc = 0
	light::TL = SlowLight()
	mapfunc::Tf = map
	function CameraPerspective(xys, nz, ν, t, rotation_local_to_lab, origin, cell_offset, light, mapfunc)
		_check_cell_offset(cell_offset)
		new{typeof(xys), typeof(ν), typeof(t), typeof(rotation_local_to_lab), typeof(origin), typeof(cell_offset), typeof(light), typeof(mapfunc)}(
			xys, nz, ν, t, rotation_local_to_lab, origin, cell_offset, light, mapfunc)
	end
end

"""Unit photon propagation direction of the camera's optical axis, toward the observer."""
@inline photon_direction(cam::Union{CameraOrtho, CameraPerspective}) = cam.rotation_local_to_lab[:, 3]


struct Ray{TX<:FourPosition, TK<:FourFrequency, TE<:SVector{3}, TC, TL<:AbstractLightMode, TS}
    x0::TX       # anchor 4-position on the ray
    k::TK        # 4-frequency: k = ν·(1, n̂)
    e1::TE       # polarization frame vector 1 (lab-frame spatial, ⊥ n̂)
    e2::TE       # polarization frame vector 2 (lab-frame spatial, ⊥ n̂, ⊥ e1)
    nz::Int
    cell_offset::TC  # as in CameraOrtho
    light::TL
    s_max::TS    # maximum valid ray parameter (nothing = unbounded, 0 = half-ray for perspective)
end

"""Construct a `Ray` with cells sampled at their centres, given light mode (default `SlowLight()`) and unbounded `s_max`."""
Ray(x0::FourPosition, k::FourFrequency, e1::SVector{3}, e2::SVector{3}, nz::Int, light::AbstractLightMode=SlowLight()) =
    Ray(x0, k, e1, e2, nz, 0, light, nothing)

"""
    RayState(k, e1, e2, ν_ref)

Photon state consumed by one radiative-transfer step: the local photon 4-frequency `k`, the
lab-frame polarization basis `e1`, `e2` (⊥ the photon direction), and the reference frequency
`ν_ref` that normalizes the invariant transfer quantities (the observer frequency).

Along a flat-space `Ray` the state is constant, `RayState(ray)`; curved-space integrators build
one per step, with a redshifted `k` and a transported basis, but the same `ν_ref`.
"""
struct RayState{TK<:FourFrequency, TE<:SVector{3}, Tν}
    k::TK
    e1::TE
    e2::TE
    ν_ref::Tν
end
@inline RayState(ray::Ray) = RayState(ray.k, ray.e1, ray.e2, frequency(ray.k))

"""Unit spatial direction of ray propagation."""
@inline direction3(ray::Ray) = direction3(ray.k)

"""
    direction4(ray::Ray) -> FourPosition

Ray path 4-direction: the spacetime advancement direction `d` such that `x(s) = x₀ + s·d`.

For `SlowLight`: `d = (1, n̂)` — null geodesic, same as `direction4(ray.k)`.
For `FastLight`: `d = (0, n̂)` — purely spatial, all events at observer time.
"""
@inline direction4(ray::Ray) = _direction4(ray.light, direction3(ray))

"""Convenience constructor for Z-direction rays (n̂ = ẑ, screen basis x̂/ŷ)."""
function RayZ(x0::FourPosition, k::FourFrequency, nz::Int; light=SlowLight())
	T = float(eltype(k))
	Ray(x0, k, SVector{3,T}(1, 0, 0), SVector{3,T}(0, 1, 0), nz, light)
end
RayZ(; x0, k, nz::Int, light=SlowLight()) = _ray_z(x0, k, nz, light)
_ray_z(x0::FourPosition, k::FourFrequency, nz::Int, light=SlowLight()) = RayZ(x0, k, nz; light)
_ray_z(x0::FourPosition, k::Number, nz::Int, light=SlowLight()) = RayZ(x0, photon_k(k, SVector(0, 0, 1)), nz; light)

@unstable to_code_units_own_fields(cam::CameraOrtho) = @p let
    cam
	@modify(_u_to_code(_, UCTX.L0), __.origin)
    @modify(_u_to_code(_, UCTX.L0), __.xys)
    @modify(_u_to_code(_, UCTX.ν0), __.ν)
    @modify(_u_to_code(_, UCTX.T0), __.t)
end

@unstable to_code_units_own_fields(cam::CameraPerspective) = @p let
    cam
	@modify(_u_to_code(_, UCTX.L0), __.origin)
    @modify(_u_to_code(_, UCTX.ν0), __.ν)
    @modify(_u_to_code(_, UCTX.T0), __.t)
end


"""Compute ray-geometry intersection clipped to the ray's valid parameter domain (`s ≤ ray.s_max`)."""
@inline z_interval_clipped(obj, ray::Ray) = _clip_z_interval(z_interval(obj, ray), ray.s_max)
@inline _clip_z_interval(seg, ::Nothing) = seg
@inline _clip_z_interval(seg, s_max) = leftendpoint(seg) .. min(rightendpoint(seg), s_max)

# Empty interval `0 .. -eps`, in the number type of `x` (a number or a number type).
@inline _empty_interval(x) = zero(x) .. -eps(oneunit(x))

frequency(ray::Ray) = frequency(ray.k)
Accessors.set(ray::Ray, ::typeof(frequency), ν) = @set frequency(ray.k) = ν


struct Intensity end
struct OpticalDepth end
struct SpectralIndex end

"""Render targets whose result is a Stokes vector in the camera basis (+Q along `e1`), of the components the target computes."""
abstract type AbstractStokesTarget end

"""
	StokesLinear()

Render target: the Stokes vector with linearly polarized emission and absorption (no Faraday rotation or conversion,
no circular polarization), a [`StokesIQU`](@ref). See [`AbstractStokesTarget`](@ref).
"""
struct StokesLinear <: AbstractStokesTarget end

"""
	Stokes()

Render target: the full Stokes vector, a `PolarizedTypes.StokesParams` (I, Q, U, V), with polarized emission and
absorption, Faraday rotation and conversion. See [`AbstractStokesTarget`](@ref).

Conventions. The screen basis `(e1, e2, n̂)` is right-handed, `n̂` the photon direction toward the observer: +Q is along
`e1`, +U at +45° from `e1` toward `e2`, and V > 0 is right-handed circular polarization (IAU/IEEE: the electric vector
rotates from `e1` toward `e2` as seen by the observer). In the field-aligned basis of [`PolarizedCoefficients`](@ref),
along the ray, with `S = (I, Q, U, V)` and `J = (jI, jQ, 0, jV)`:

	dS/ds = J − K·S,    K = [ αI   αQ    0    αV
	                          αQ   αI    ρV   0
	                          0   −ρV    αI   ρQ
	                          αV   0    −ρQ   αI ]

so `ρV > 0` rotates (Q, U) from +Q toward +U, the polarization angle growing by `ρV/2` per unit length, and `ρQ > 0`
turns +U into +V. Without the ρ and V terms this is the transfer of [`StokesLinear`](@ref).
"""
struct Stokes <: AbstractStokesTarget end

# The Stokes vector type that a Stokes target carries through transfer steps and returns.
_stokes_type(::StokesLinear) = StokesIQU
_stokes_type(::Stokes) = StokesParams

"""
	coefficient_kind(what)

The kind of transfer coefficients that steps for the render target `what` request: [`Unpolarized`](@ref) for the
scalar targets, [`LinearlyPolarized`](@ref) for `StokesLinear`, [`Polarized`](@ref) for `Stokes`. An unknown target is a
`MethodError`.
"""
coefficient_kind(::Intensity) = Unpolarized()
coefficient_kind(::OpticalDepth) = Unpolarized()
coefficient_kind(::SpectralIndex) = Unpolarized()
coefficient_kind(::StokesLinear) = LinearlyPolarized()
coefficient_kind(::Stokes) = Polarized()

"""
	needs_polarization_basis(what) -> Bool

Whether transfer steps for render target `what` (or a tuple of targets) read the photon
polarization basis (`RayState` `e1`, `e2`): whether their coefficients are polarized. Integrators that construct
the basis per step can skip it when `false`. An unknown target is a `MethodError`.
"""
needs_polarization_basis(what) = !(coefficient_kind(what) isa Unpolarized)
needs_polarization_basis(what::Tuple) = any(needs_polarization_basis, what)

render(ray::Ray, obj::AbstractMedium, what=Intensity()) = integrate_ray(obj, ray, what)

@inline _orthographic_ray_base(cam::CameraOrtho) = let R = cam.rotation_local_to_lab
	Ray(FourPosition(cam.t, cam.origin), photon_k(cam.ν, R[:, 3]), R[:, 1], R[:, 2], cam.nz, cam.cell_offset, cam.light, nothing)
end

@inline _camera_ray(cam::CameraOrtho, uv, ray_base::Ray) = begin
	offset = cam.rotation_local_to_lab * SVector(uv[1], uv[2], zero(uv[1]))
	@set ray_base.x0 += FourPosition(0, offset)
end

"""
	camera_ray(cam, uv) -> Ray

Construct the single camera ray for pixel coordinates `uv`.
"""
@inline camera_ray(cam::CameraOrtho, uv) = _camera_ray(cam, uv, _orthographic_ray_base(cam))

@inline camera_ray(cam::CameraPerspective, uv) = begin
	R = cam.rotation_local_to_lab
	e1 = R[:, 1]
	photon_unnorm = R * SVector(-uv[1], -uv[2], one(uv[1]))
	photon_dir = photon_unnorm / norm(photon_unnorm)
	# Per-ray polarization basis: project camera e1 perpendicular to photon direction
	e1_proj = e1 - dot(e1, photon_dir) * photon_dir
	e1_ray = e1_proj / norm(e1_proj)
	e2_ray = cross(photon_dir, e1_ray)
	k = photon_k(cam.ν, photon_dir)
	# s_max = 0: scene is at negative s, behind-camera is at positive s
	Ray(FourPosition(cam.t, cam.origin), k, e1_ray, e2_ray, cam.nz, cam.cell_offset, cam.light, zero(float(eltype(cam.origin))))
end

@unstable _boundary_mask(img) = begin
    inside = map(x -> iszero(x) || isnan(x), img) |> Matrix
    IXs = CartesianIndices(inside)
    map(IXs) do I
        @p let
            CartesianIndices((-1:1, -1:1))
            Iterators.map(I + _)
            Iterators.filter(∈(IXs))
            any(inside[_] != inside[I])
        end
    end
end

_mean_samples(samples) = mean(skip(isnan, samples))
_mean_samples(samples::AbstractArray{<:Tuple}) = ntuple(i -> mean(s -> s[i], samples), length(first(samples)))

@unstable render(cam::CameraOrtho, obj::AbstractMedium, what=Intensity(); adaptive_supersampling=false) = let
	ray_base = _orthographic_ray_base(cam)
	# strip xys so the closure captures only isbits fields (xys may be an array)
	cam_noxys = @set cam.xys = nothing
	img = cam.mapfunc(cam.xys) do uv
		ray = _camera_ray(cam_noxys, uv, ray_base)
		render(ray, obj, what)
	end

    adaptive_supersampling === false && return img
    n = adaptive_supersampling::Int
    @assert n ≥ 2

    steps = map(step, axiskeys(cam.xys))

    boundary = _boundary_mask(img)

    offs(n, d) = range(0 ± 0.7 * d, length=n)
    oxs, oys = offs.(n, steps)

    for I in findall(boundary)
        uv0 = cam.xys[I]
        samples = map(grid(SVector, oxs, oys)) do ouv
            uv = uv0 + ouv
            ray = _camera_ray(cam_noxys, uv, ray_base)
            render(ray, obj, what)
        end
        img[I] = _mean_samples(samples)
    end

    img
end

@unstable render(cam::CameraPerspective, obj::AbstractMedium, what=Intensity(); adaptive_supersampling=false) = let
	# strip xys so the closure captures only isbits fields (xys may be an array)
	cam_noxys = @set cam.xys = nothing
	img = cam.mapfunc(cam.xys) do uv
		render(camera_ray(cam_noxys, uv), obj, what)
	end

    adaptive_supersampling === false && return img
    n = adaptive_supersampling::Int
    @assert n ≥ 2

    steps = map(step, axiskeys(cam.xys))
    boundary = _boundary_mask(img)

    offs(n, d) = range(0 ± 0.7 * d, length=n)
    oxs, oys = offs.(n, steps)

    for I in findall(boundary)
        uv0 = cam.xys[I]
        samples = map(grid(SVector, oxs, oys)) do ouv
            uv = uv0 + ouv
            render(camera_ray(cam, uv), obj, what)
        end
        img[I] = _mean_samples(samples)
    end

    img
end

"""
    event_on_camera_ray(cam::CameraOrtho, r; t_obs=cam.t) -> FourPosition

Return the spacetime event on the camera ray that passes through spatial point
`r = (x, y, z)`, at observer time `t_obs`.

For `SlowLight`: `t = t_obs + s` where `s = dot(r - origin, n̂)` (null ray).
For `FastLight`: `t = t_obs` (all events simultaneous).
"""
@inline event_on_camera_ray(cam::CameraOrtho, r::SVector{3}; t_obs=cam.t) =
    _event_on_camera_ray(cam.light, cam, r, t_obs)

@inline _event_on_camera_ray(::SlowLight, cam, r, t_obs) = let
    s = dot(r - cam.origin, photon_direction(cam))
    FourPosition(t_obs + s, r)
end
@inline _event_on_camera_ray(::FastLight, cam, r, t_obs) = FourPosition(t_obs, r)

"""
    camera_ray_anchor(cam::CameraOrtho, x4) -> FourPosition

Convert a lab-frame event `x4` to the camera-ray anchor on the screen plane.

Returns the event with:
- spatial position projected onto the screen plane (perpendicular to n̂)
- camera time: `t_cam = t - s` for `SlowLight`, `t_cam = t` for `FastLight`
"""
@inline camera_ray_anchor(cam::CameraOrtho, x4::FourPosition) =
    _camera_ray_anchor(cam.light, cam, x4)

@inline _camera_ray_anchor(::SlowLight, cam, x4) = let
    r = @swiz x4.xyz
    n = photon_direction(cam)
    s = dot(r - cam.origin, n)
    r_screen = r - s * n
    FourPosition(x4.t - s, r_screen)
end
@inline _camera_ray_anchor(::FastLight, cam, x4) = let
    r = @swiz x4.xyz
    n = photon_direction(cam)
    s = dot(r - cam.origin, n)
    r_screen = r - s * n
    FourPosition(x4.t, r_screen)
end

"""
    image_coordinates(cam, r::SVector{3}) -> SVector{2}
    image_coordinates(cam, x4::FourPosition) -> SVector{2}

Project a spatial position (or spacetime event) onto the camera image plane,
returning `(u, v)` pixel coordinates.

For `CameraOrtho`: orthographic projection (drop depth component).
For `CameraPerspective`: pinhole projection (divide by depth along optical axis).
"""
@inline image_coordinates(cam::CameraOrtho, r::SVector{3}) =
    @swiz (cam.rotation_local_to_lab' * (r - cam.origin)).xy

@inline image_coordinates(cam::CameraPerspective, r::SVector{3}) = let
    d = cam.rotation_local_to_lab' * (r - cam.origin)
    -(@swiz d.xy) / d.z
end

@inline image_coordinates(cam, x4::FourPosition) = image_coordinates(cam, SVector(@swiz x4.xyz))
