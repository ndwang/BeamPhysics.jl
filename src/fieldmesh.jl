# ── Geometry helpers ──────────────────────────────────────────────────────

const AXIS_LABELS_FROM_GEOMETRY = Dict(
    "rectangular" => (:x, :y, :z),
    "cylindrical" => (:r, :theta, :z),
)

_native_components(::Val{:rectangular}) = (:Ex, :Ey, :Ez, :Bx, :By, :Bz)
_native_components(::Val{:cylindrical}) = (:Er, :Etheta, :Ez, :Br, :Btheta, :Bz)
_native_components(::Val{G}) where {G} = throw(ArgumentError("Unknown field geometry: $G"))
_geometry_name(::Val{:rectangular}) = "rectangular"
_geometry_name(::Val{:cylindrical}) = "cylindrical"

"""
    FieldMesh(filename::AbstractString)
    FieldMesh(group::HDF5.Group)
    FieldMesh(; geometry, grid_origin, grid_spacing, grid_size, components,
              ele_anchor_pt, harmonic, fundamental_frequency, field_scale=1.0,
              rf_phase=0.0, component_units=Dict(), metadata=Dict())

A rectangular (`x, y, z`) or cylindrical (`r, theta, z`) grid of physical
electric (V/m) and magnetic (T) field samples. The grid origin, spacing,
and size follow the native axis order. Spatial coordinates are in metres and
the azimuth is in radians. The harmonic and fundamental frequency (Hz) define
the operating frequency.

Access native components as properties, for example `fm.Bz` or `fm.Etheta`.
Physical-field views and raw_component(fm, :Bz) share the interpolation grid.
The latter edits unscaled samples, even when the field scale is zero.
Omitted components read as zero; include a component at construction to edit it.
Constructor arrays use SI units by default. Use `component_units` to specify
the units of stored samples.

```julia
fm = FieldMesh("solenoid.h5")
fm.Bz               # physical longitudinal magnetic field [T]
coord_vec(fm, :z)   # grid coordinates [m]
```
"""
mutable struct FieldMesh{N,T,W,I,G}
    const axis_labels::NTuple{3, Symbol}
    grid_origin::NTuple{3, Float64}
    grid_spacing::NTuple{3, Float64}
    const grid_size::NTuple{3, Int}
    ele_anchor_pt::String
    const harmonic::Int
    fundamental_frequency::Float64
    field_scale::Float64
    rf_phase::Float64
    const interpolator::I
    const component_names::NTuple{N,Symbol}
    const component_lanes::NTuple{6,Int}
    const component_units::Dict{Symbol, PMDUnit}
    const metadata::Dict{String, Any}

    function FieldMesh(; geometry, grid_origin, grid_spacing, grid_size, components,
                       ele_anchor_pt, harmonic, fundamental_frequency, metadata=Dict{String,Any}(),
                       field_scale=get(metadata, "fieldScale", 1.0), rf_phase=get(metadata, "RFphase", 0.0),
                       component_units=Dict{Symbol,PMDUnit}())
        axes = get(AXIS_LABELS_FROM_GEOMETRY, geometry, nothing)
        isnothing(axes) && throw(ArgumentError("Unknown field geometry: $geometry"))
        G = Symbol(geometry)
        native = _native_components(Val(G))
        _check_field_components(geometry, grid_size, components, component_units, native)
        all(>(0), grid_size) || throw(ArgumentError("Field grid sizes must be positive"))
        all(i -> grid_size[i] == 1 || grid_spacing[i] > 0, 1:3) ||
            throw(ArgumentError("Non-singleton field grid axes require positive spacing"))
        names = Tuple(name for name in native if haskey(components, name))
        lanes = map(name -> something(findfirst(==(name), names), 0), native)
        arrays = map(name -> components[name], names)
        T = isempty(arrays) ? Float64 : promote_type(map(a -> float(eltype(a)), arrays)...)
        T = iszero(harmonic) ? T : complex(T)
        W = real(T)
        N = length(names)
        samples = _pack_samples(T, arrays, grid_size)
        modes = map(n -> n == 1 ? Interpolations.NoInterp() :
                                 Interpolations.BSpline(Interpolations.Linear()), size(samples))
        itp = Interpolations.interpolate!(W, samples, modes)
        file_attrs = merge(Dict{String,Any}("gridLowerBound" => [0, 0, 0]), metadata)
        delete!(file_attrs, "fieldScale")
        delete!(file_attrs, "RFphase")
        return new{N,T,W,typeof(itp),G}(axes, grid_origin, grid_spacing,
                   grid_size, ele_anchor_pt, harmonic, fundamental_frequency, field_scale, rf_phase,
                   itp, names, lanes, Dict{Symbol,PMDUnit}(component_units), file_attrs)
    end
end

function _check_field_components(geometry, grid_size, components, component_units,
                                 native=_native_components(Val(Symbol(geometry))))
    for (name, data) in components
        name in native || throw(ArgumentError("$name is not a native $geometry field component"))
        size(data) == grid_size || throw(DimensionMismatch("$name has size $(size(data)); expected $grid_size"))
    end
    for (name, unit) in component_units
        name in native || throw(ArgumentError("$(repr(name)) is not a native $geometry field component"))
        unit.dims == pg_units(String(name)).dims ||
            throw(ArgumentError("$name has incompatible unitDimension $(unit.dims)"))
    end
end

# interpolate! keeps the packed samples as its coefficients for linear and
# singleton axes. Component views always access this same array.
function _pack_samples(::Type{T}, arrays::NTuple{N,Any}, dims) where {T,N}
    samples = Array{SVector{N,T},3}(undef, dims)
    for i in eachindex(samples)
        @inbounds samples[i] = SVector{N,T}(map(a -> a[i], arrays))
    end
    return samples
end

_field_samples(fm::FieldMesh) = Interpolations.coefficients(fm.interpolator)
_mesh_geometry(::FieldMesh{N,T,W,I,G}) where {N,T,W,I,G} = Val(G)
_native_components(fm::FieldMesh) = _native_components(_mesh_geometry(fm))
_sample_type(::FieldMesh{N,T}) where {N,T} = T
_weight_type(::FieldMesh{N,T,W}) where {N,T,W} = W

function _component_index(fm::FieldMesh, name::Symbol)
    i = findfirst(==(name), _native_components(fm))
    isnothing(i) && throw(ArgumentError("$name is not a native $(fm.geometry) field component"))
    return i
end

struct FieldComponentView{T,Raw,M} <: AbstractArray{T,3}
    mesh::M
    name::Symbol
    lane::Int
end

Base.size(v::FieldComponentView) = v.mesh.grid_size
Base.IndexStyle(::Type{<:FieldComponentView}) = IndexLinear()

function _field_gain(fm, name, ::Type{T}, phase) where {T}
    unit = get(fm.component_units, name, nothing)
    scale = real(T)(fm.field_scale * (isnothing(unit) ? 1 : unit.scale))
    return scale * phase
end

_map_phase(fm, ::Type{T}) where {T} =
    T <: Real ? T(cospi(2 * fm.rf_phase)) : T(cispi(-2 * fm.rf_phase))

@inline function Base.getindex(v::FieldComponentView{T,Raw}, i::Int) where {T,Raw}
    @boundscheck checkbounds(v, i)
    iszero(v.lane) && return zero(T)
    value = @inbounds _field_samples(v.mesh)[i][v.lane]
    Raw && return value
    profile = is_static(v.mesh) ? real(value) : value
    return _field_gain(v.mesh, v.name, T, _map_phase(v.mesh, T)) * profile
end

function Base.setindex!(v::FieldComponentView{T,Raw}, value, i::Int) where {T,Raw}
    @boundscheck checkbounds(v, i)
    if iszero(v.lane)
        iszero(value) && return value
        throw(ArgumentError("Include $(v.name) when constructing the FieldMesh to write it"))
    end
    samples = _field_samples(v.mesh)
    node = @inbounds samples[i]
    if Raw
        sample = value
    else
        gain = _field_gain(v.mesh, v.name, T, _map_phase(v.mesh, T))
        if iszero(gain)
            iszero(value) && return value
            throw(ArgumentError("Edit raw_component or restore a nonzero physical field scale"))
        end
        sample = value / gain
        if is_static(v.mesh)
            isreal(sample) || throw(InexactError(:setindex!, real(T), sample))
            old = node[v.lane]
            sample = old isa Real ? real(sample) : complex(real(sample), imag(old))
        end
    end
    @inbounds samples[i] = Base.setindex(node, convert(_sample_type(v.mesh), sample), v.lane)
    return value
end

"""
    raw_component(fm::FieldMesh, name::Symbol)

Writable view of a stored component before applying units, field scale or phase.
The component must be present in the mesh.
"""
function raw_component(fm::FieldMesh, name::Symbol)
    lane = fm.component_lanes[_component_index(fm, name)]
    iszero(lane) && throw(KeyError(name))
    return FieldComponentView{_sample_type(fm),true,typeof(fm)}(fm, name, lane)
end

function _field_component(fm::FieldMesh, name::Symbol)
    lane = fm.component_lanes[_component_index(fm, name)]
    W = _weight_type(fm)
    T = is_static(fm) && iszero(fm.rf_phase) ? W : Complex{W}
    return FieldComponentView{T,false,typeof(fm)}(fm, name, lane)
end

function Base.getproperty(fm::FieldMesh, name::Symbol)
    name === :geometry && return _geometry_name(_mesh_geometry(fm))
    hasfield(typeof(fm), name) && return getfield(fm, name)
    return _field_component(fm, name)
end

Base.propertynames(fm::FieldMesh, private::Bool=false) =
    (:geometry, fieldnames(typeof(fm))..., _native_components(fm)...)

# ── Constructors ──────────────────────────────────────────────────────────

"""
    FieldMesh(filename::AbstractString)

Load a FieldMesh from an openPMD-beamphysics HDF5 file.
"""
function FieldMesh(filename::AbstractString)
    h5open(filename, "r") do h5
        fp = field_paths(h5)
        isempty(fp) && error("No field paths found in $filename")
        length(fp) > 1 && error("Multiple field paths in $filename: $fp. Use FieldMesh(h5group) to select one.")
        return FieldMesh(h5[fp[1]])
    end
end

"""
    FieldMesh(h5::HDF5.Group)

Load a FieldMesh from an open HDF5 group.
"""
function FieldMesh(h5::HDF5.Group)
    a, metadata = load_field_attrs(attrs(h5))

    geometry = String(a["gridGeometry"])
    file_axes = NTuple{3, String}(String.(a["axisLabels"]))
    grid_origin = NTuple{3, Float64}(a["gridOriginOffset"])
    grid_spacing = NTuple{3, Float64}(a["gridSpacing"])
    grid_size = NTuple{3, Int}(a["gridSize"])
    ele_anchor_pt = String(a["eleAnchorPt"])
    harmonic = Int(a["harmonic"])
    fundamental_frequency = Float64(a["fundamentalFrequency"])
    component_units = Dict{Symbol, PMDUnit}()
    components = Dict{Symbol, Array{<:Number, 3}}()
    for (component, path) in FIELD_RECORD_FROM_COMPONENT
        haskey(h5, path) || continue
        node = h5[path]
        component_units[component] = read_unit_h5(node)
        components[component] = _component_samples(node, :, file_axes)
    end

    for key in ("gridLowerBound", "name", "gridCurvatureRadius", "masterParameter")
        if haskey(a, key)
            metadata[key] = a[key]
        end
    end
    return FieldMesh(; geometry, grid_origin, grid_spacing, grid_size, ele_anchor_pt,
                     harmonic, fundamental_frequency, field_scale=a["fieldScale"],
                     rf_phase=a["RFphase"], components, component_units, metadata)
end

# ── Grid accessors ────────────────────────────────────────────────────────

"""
    axis_index(fm::FieldMesh, key::Symbol) -> Int

Return the axis index (1-based) for a named axis label.
"""
function axis_index(fm::FieldMesh, key::Symbol)
    for i in 1:3
        fm.axis_labels[i] == key && return i
    end
    throw(ArgumentError("Axis not found: $key. Available: $(fm.axis_labels)"))
end

function _axis_range(fm::FieldMesh, i::Int)
    return range(fm.grid_origin[i]; step=fm.grid_spacing[i], length=fm.grid_size[i])
end

"""
    mins(fm::FieldMesh) -> NTuple{3, Float64}

Grid minimum coordinates.
"""
mins(fm::FieldMesh) = ntuple(i -> first(_axis_range(fm, i)), 3)

"""
    deltas(fm::FieldMesh) -> NTuple{3, Float64}

Grid spacing.
"""
deltas(fm::FieldMesh) = fm.grid_spacing

"""
    maxs(fm::FieldMesh) -> NTuple{3, Float64}

Grid maximum coordinates.
"""
maxs(fm::FieldMesh) = ntuple(i -> last(_axis_range(fm, i)), 3)

"""
    coord_vec(fm::FieldMesh, label::Symbol) -> Vector{Float64}

Coordinate vector along the named axis.
"""
function coord_vec(fm::FieldMesh, label::Symbol)
    return collect(_axis_range(fm, axis_index(fm, label)))
end

"""
    coord_vecs(fm::FieldMesh) -> Tuple of Vector{Float64}

Coordinate vectors for all three axes.
"""
coord_vecs(fm::FieldMesh) = Tuple(coord_vec(fm, l) for l in fm.axis_labels)

# Named shortcuts select from the same grid quantities as the general accessors.
for axis in (:x, :y, :z, :r, :theta)
    for (name, accessor, description) in (
        (Symbol(:d, axis), :deltas, "spacing"),
        (Symbol(axis, :min), :mins, "minimum"),
        (Symbol(axis, :max), :maxs, "maximum"),
    )
        doc = "    $name(fm::FieldMesh)\n\nGrid $description along the $axis axis."
        @eval @doc $doc $name(fm::FieldMesh) = $accessor(fm)[axis_index(fm, $(QuoteNode(axis)))]
    end
end

# ── Min/Max setters ───────────────────────────────────────────────────────

"""
    set_min!(fm::FieldMesh, label::Symbol, val::Real)

Set the grid minimum along `label` by shifting the grid origin.
"""
function set_min!(fm::FieldMesh, label::Symbol, val::Real)
    i = axis_index(fm, label)
    origin = collect(fm.grid_origin)
    origin[i] = Float64(val)
    fm.grid_origin = NTuple{3, Float64}(origin)
    return fm
end

"""
    set_max!(fm::FieldMesh, label::Symbol, val::Real)

Set the grid maximum along `label` by shifting the grid origin.
"""
function set_max!(fm::FieldMesh, label::Symbol, val::Real)
    i = axis_index(fm, label)
    current_max = maxs(fm)[i]
    origin = collect(fm.grid_origin)
    origin[i] += Float64(val) - current_max
    fm.grid_origin = NTuple{3, Float64}(origin)
    return fm
end

"""
    frequency(fm::FieldMesh) -> Float64

Oscillation frequency in Hz. Returns 0 for static fields.
"""
frequency(fm::FieldMesh) = is_static(fm) ? 0.0 : fm.harmonic * fm.fundamental_frequency

# ── Boolean queries ───────────────────────────────────────────────────────

"""
    is_static(fm::FieldMesh) -> Bool

True if the field is static (harmonic == 0).
"""
is_static(fm::FieldMesh) = fm.harmonic == 0

"""
    is_pure_electric(fm::FieldMesh) -> Bool

True if there are no non-zero magnetic field components.
"""
function is_pure_electric(fm::FieldMesh)
    return all(k -> !startswith(string(k), "B") || all(iszero, _field_component(fm, k)), fm.component_names)
end

"""
    is_pure_magnetic(fm::FieldMesh) -> Bool

True if there are no non-zero electric field components.
"""
function is_pure_magnetic(fm::FieldMesh)
    return all(k -> !startswith(string(k), "E") || all(iszero, _field_component(fm, k)), fm.component_names)
end

"""
    field_magnitude(fm, field)

Pointwise magnitude of the physical electric (`:E`, V/m) or magnetic (`:B`, T)
field in the native basis. Complex RF components contribute their squared moduli.
"""
function field_magnitude(fm::FieldMesh, field::Symbol)
    field in (:E, :B) || throw(ArgumentError("Expected :E or :B, got $field"))
    a, b, c = map(axis -> _field_component(fm, Symbol(field, axis)), fm.axis_labels)
    return hypot.(a, b, c)
end

# Numerical data for sampling. Adapt moves only the interpolator's storage.
struct _FieldMeshData{G,I,W,P}
    interpolator::I
    grid_origin::NTuple{3,Float64}
    grid_spacing::NTuple{3,Float64}
    grid_size::NTuple{3,Int}
    grid_max::NTuple{3,Float64}
    component_lanes::NTuple{6,Int}
    component_scale::NTuple{6,W}
    frequency::Float64
    map_phase::P
    static::Bool
end

function _field_mesh_data(fm::FieldMesh{N,T,W,I,G}) where {N,T,W,I,G}
    static = is_static(fm)
    phase = static && iszero(fm.rf_phase) ? one(W) : _map_phase(fm, Complex{W})
    names = _native_components(fm)
    scale = map(name -> _field_gain(fm, name, W, one(W)), names)
    return _FieldMeshData{G,I,W,typeof(phase)}(
        fm.interpolator, fm.grid_origin, fm.grid_spacing, fm.grid_size, maxs(fm),
        fm.component_lanes, scale, frequency(fm), phase, static)
end

Adapt.adapt_structure(to, fm::FieldMesh) = Adapt.adapt(to, _field_mesh_data(fm))

function Adapt.adapt_structure(to, m::_FieldMeshData{G,I,W,P}) where {G,I,W,P}
    itp = Adapt.adapt(to, m.interpolator)
    return _FieldMeshData{G,typeof(itp),W,P}(
        itp, m.grid_origin, m.grid_spacing, m.grid_size, m.grid_max,
        m.component_lanes, m.component_scale, m.frequency, m.map_phase, m.static)
end

# Check physical bounds before rounding indices to the interpolator's weight type.
@inline function _grid_index(m::_FieldMeshData{G,I,W}, x, i, zero_outside) where {G,I,W}
    lo = m.grid_origin[i]
    hi = m.grid_max[i]
    if !(lo <= x <= hi)
        zero_outside && return zero(W)
        throw(BoundsError())
    end
    n = m.grid_size[i]
    n == 1 && return one(W)
    return x == hi ? W(n) : W(1 + (x - lo) / m.grid_spacing[i])
end

@inline function _sample_grid(m::_FieldMeshData, position, zero_outside)
    indices = ntuple(i -> _grid_index(m, position[i], i, zero_outside), Val(3))
    zero_outside && any(iszero, indices) && return zero(eltype(m.interpolator))
    return @inbounds m.interpolator(indices...)
end
"""
    field_at(fm::FieldMesh, position::NTuple{3,Real}; time=nothing, phase=nothing, zero_outside::Bool=false)

Linearly sample all six field components in native E-then-B order, in physical
units with the map's stored phase applied. With neither keyword, return the
sampled values, including complex amplitudes for RF maps. With `time` (seconds
relative to the map's reference time) or `phase` (phase advance in cycles
from that reference), return the instantaneous real field. Static fields do not
vary with time or phase. Specify at most one keyword.

Missing components are zero. Queries outside the grid throw `BoundsError` by default; pass `zero_outside=true` to return six zeros instead.
"""
function field_at(fm::FieldMesh{N,T,W}, position::NTuple{3,Real};
                  time=nothing, phase=nothing, zero_outside::Bool=false) where {N,T,W}
    values = field_at(_field_mesh_data(fm), position; time, phase, zero_outside)
    return isnothing(time) && isnothing(phase) ? values : values::NTuple{6,W}
end

@inline function field_at(m::_FieldMeshData{G,I,W}, position::NTuple{3,Real};
                          time=nothing, phase=nothing, zero_outside::Bool=false) where {G,I,W}
    isnothing(time) || isnothing(phase) ||
        throw(ArgumentError("Specify time or phase, not both"))
    if isnothing(time) && isnothing(phase)
        return _interpolate_field(m, position, m.map_phase, zero_outside)
    end
    m.static && return _interpolate_field(m, position, real(m.map_phase), zero_outside)

    advance = isnothing(time) ? phase : m.frequency * time
    rotation = m.map_phase * Complex{W}(cispi(-2 * advance))
    return map(real, _interpolate_field(m, position, rotation, zero_outside))
end
"""
    field_at_cartesian(fm::FieldMesh, position; time=nothing, phase=nothing, zero_outside::Bool=false)

Sample a map-local Cartesian position `(x, y, z)` and return components in
Cartesian E-then-B order. Timing keywords and units match [`field_at`](@ref).
A single angular plane represents all azimuths. On the axis of an axisymmetric
map, the transverse components are zero. For a multi-plane map an on-axis
query uses the first plane as the basis convention. No element placement or
anchor shift is applied. Out-of-grid behavior matches [`field_at`](@ref).
"""
field_at_cartesian(fm::FieldMesh, position::NTuple{3,Real}; time=nothing, phase=nothing, zero_outside::Bool=false) =
    field_at_cartesian(_field_mesh_data(fm), position; time, phase, zero_outside)

field_at_cartesian(fm::_FieldMeshData{:rectangular}, position::NTuple{3,Real};
                   time=nothing, phase=nothing, zero_outside::Bool=false) =
    field_at(fm, position; time, phase, zero_outside)

function field_at_cartesian(fm::_FieldMeshData{:cylindrical,I,W}, position::NTuple{3,Real};
                            time=nothing, phase=nothing, zero_outside::Bool=false) where {I,W}
    x, y, z = position
    r = hypot(x, y)
    theta0 = fm.grid_origin[2]
    if fm.grid_size[2] == 1
        f = field_at(fm, (r, theta0, z); time, phase, zero_outside)
        if iszero(r)
            q = zero(f[3])
            return (q, q, f[3], q, q, f[6])
        end
        c, s = W(x/r), W(y/r)
    else
        theta = iszero(r) ? theta0 : oftype(theta0, atan(y, x))
        sampled_theta = theta0 <= theta <= fm.grid_max[2] ?
                        theta : theta0 + mod(theta - theta0, 2pi)
        f = field_at(fm, (r, sampled_theta, z); time, phase, zero_outside)
        s, c = map(W, sincos(theta))
    end
    return (_rotate_cylindrical(f[1], f[2], f[3], c, s)...,
            _rotate_cylindrical(f[4], f[5], f[6], c, s)...)
end

@inline function _interpolate_field(m::_FieldMeshData, position, rotation::T, zero_outside) where {T}
    values = _sample_grid(m, position, zero_outside)
    return ntuple(Val(6)) do i
        lane = m.component_lanes[i]
        iszero(lane) && return zero(T)
        value = @inbounds values[lane]
        profile = m.static ? real(value) : value
        return T((m.component_scale[i] * rotation) * profile)
    end
end
# ── I/O ───────────────────────────────────────────────────────────────────

function _field_write_data(fm::FieldMesh)
    attrs = merge(fm.metadata, Dict{String, Any}(
        "gridGeometry" => fm.geometry,
        "axisLabels" => String.(collect(fm.axis_labels)),
        "gridOriginOffset" => collect(fm.grid_origin),
        "gridSpacing" => collect(fm.grid_spacing),
        "gridSize" => collect(fm.grid_size),
        "gridLowerBound" => get(fm.metadata, "gridLowerBound", [0, 0, 0]),
        "eleAnchorPt" => fm.ele_anchor_pt,
        "harmonic" => fm.harmonic,
        "fundamentalFrequency" => fm.fundamental_frequency,
        "RFphase" => fm.rf_phase,
        "fieldScale" => fm.field_scale,
    ))
    components = Dict(name => collect(raw_component(fm, name)) for name in fm.component_names)
    return _field_write_data(attrs, components, fm.component_units)
end

"""
    write_fieldmesh(filename::AbstractString, fm::FieldMesh)

Write a FieldMesh to a new openPMD-beamphysics HDF5 file.
"""
function write_fieldmesh(filename::AbstractString, fm::FieldMesh)
    data = _field_write_data(fm)
    h5open(filename, "w") do h5
        pmd_field_init(h5)
        _write_pmd_field(h5, data, "ExternalFieldPath/1")
    end
end

"""
    write_fieldmesh(h5, fm::FieldMesh; name=nothing)

Write a FieldMesh to an open HDF5 group.
"""
function write_fieldmesh(h5, fm::FieldMesh; name=nothing)
    _write_pmd_field(h5, _field_write_data(fm), name)
end

# ── Base overloads ────────────────────────────────────────────────────────

function Base.show(io::IO, fm::FieldMesh)
    print(io, "FieldMesh($(fm.geometry), $(fm.grid_size))")
end

function Base.:(==)(a::FieldMesh, b::FieldMesh)
    a.geometry == b.geometry || return false
    a.axis_labels == b.axis_labels || return false
    a.grid_origin == b.grid_origin || return false
    a.grid_spacing == b.grid_spacing || return false
    a.grid_size == b.grid_size || return false
    a.ele_anchor_pt == b.ele_anchor_pt || return false
    a.harmonic == b.harmonic || return false
    a.fundamental_frequency == b.fundamental_frequency || return false
    a.field_scale == b.field_scale && a.rf_phase == b.rf_phase || return false
    a.metadata == b.metadata || return false
    for name in _native_components(a)
        default_unit = pg_units(String(name))
        get(a.component_units, name, default_unit) == get(b.component_units, name, default_unit) || return false
        x = name in a.component_names ? raw_component(a, name) : nothing
        y = name in b.component_names ? raw_component(b, name) : nothing
        x === y && continue
        if isnothing(x) || isnothing(y)
            all(iszero, something(x, y)) || return false
        elseif x != y
            return false
        end
    end
    return true
end

Base.copy(fm::FieldMesh) = FieldMesh(;
    fm.geometry, fm.grid_origin, fm.grid_spacing, fm.grid_size, fm.ele_anchor_pt,
    fm.harmonic, fm.fundamental_frequency,
    components=Dict(name => raw_component(fm, name) for name in fm.component_names),
    fm.field_scale, fm.rf_phase, component_units=copy(fm.component_units), metadata=deepcopy(fm.metadata),
)
