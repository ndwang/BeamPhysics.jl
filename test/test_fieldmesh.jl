using BeamPhysics
using Test
import Plots

const FIELDMESH_FILE = joinpath(@__DIR__, "lcls2_solenoid_fieldmesh.h5")

@testset "FieldMesh" begin

    @testset "Linear interpolation" begin
        fm = FieldMesh(FIELDMESH_FILE)
        itp(r, θ, z) = field_at(fm, (r, θ, z))[6]
        r, theta, z = coord_vecs(fm)
        bz = fm.Bz
        @test itp(0, theta[1], z[end]) ≈ bz[1, 1, end]
        @test itp((r[2] + r[3]) / 2, theta[1], (z[200] + z[201]) / 2) ≈
            sum(bz[2:3, 1, 200:201]) / 4
        @test_throws BoundsError itp(r[1], theta[1] + 0.1, z[1])
        @test_throws BoundsError itp(r[1], theta[1], z[1] - 0.001)

        ex = [x + 2y + 3z + im * (x - z)
              for x in (0, 1), y in (0, 2, 4), z in (-2, 0, 2, 4)]
        rf = FieldMesh(; geometry="rectangular", grid_origin=(0.0, 0.0, -2.0),
                       grid_spacing=(1.0, 2.0, 2.0), grid_size=size(ex), ele_anchor_pt="center",
                       harmonic=1, fundamental_frequency=1.3e9, components=Dict(:Ex => ex),
                       field_scale=2.0, rf_phase=0.25)
        @test field_at(rf, (0.25, 3, 1.5))[1] ≈ -2.5 - 21.5im
    end

    @testset "Retained views follow component units" begin
        fm = FieldMesh(; geometry="rectangular", grid_origin=(0, 0, 0),
                       grid_spacing=(1, 1, 1), grid_size=(1, 1, 1), ele_anchor_pt="center",
                       harmonic=0, fundamental_frequency=0, components=Dict(:Bz => fill(2.0, 1, 1, 1)),
                       component_units=Dict(:Bz => PMDUnit("mT", 1e-3, "magnetic_field")))
        bz = fm.Bz
        @test bz[1] == 0.002
        fm.component_units[:Bz] = PMDUnit("T")
        @test bz[1] == fm.Bz[1] == 2
        bz[1] = 3
        @test raw_component(fm, :Bz)[1] == fm.Bz[1] == 3
    end

    @testset "Construction from HDF5 file" begin
        fm = FieldMesh(FIELDMESH_FILE)
        @test fm isa FieldMesh
        @test fm.geometry == "cylindrical"
        @test fm.axis_labels == (:r, :theta, :z)
        @test fm.grid_size == (31, 1, 481)
        @test fm.ele_anchor_pt == "center"
        @test fm.harmonic == 0
        @test fm.Bz[1, 1, 241] ≈ 0.06
    end

    @testset "Rectangular slice plots" begin
        x, y, z = 0:2, -1:2, 0:1
        bz = [xi + 10zi for xi in x, yi in y, zi in z]
        fm = FieldMesh(; geometry="rectangular", grid_origin=(0.0, -1.0, 0.0),
                       grid_spacing=(1.0, 1.0, 1.0), grid_size=size(bz), ele_anchor_pt="center",
                       harmonic=0, fundamental_frequency=0.0, components=Dict(:Bz => bz))

        xy = fieldmesh_plot(fm; component=:Bz, z=0.4)
        @test xy.series_list[1][:z].surf ≈ [xi + 4 for yi in y, xi in x]

        yz = fieldmesh_plot(fm; component=:Bz, x=0.25)
        @test yz.series_list[1][:z].surf ≈ [0.25 + 10zi for yi in y, zi in z]
    end

    @testset "Grid accessors" begin
        rf = FieldMesh(joinpath(@__DIR__, "fixtures", "openpmd_python_rf.h5"))
        @test mins(rf) == map(first, coord_vecs(rf))
        @test maxs(rf) == map(last, coord_vecs(rf))
        @test field_at(rf, maxs(rf))[1] ≈ rf.Ex[end, end, end]

        fm = FieldMesh(FIELDMESH_FILE)

        # mins, maxs, deltas
        m = mins(fm)
        @test m == (0.0, 0.0, -0.24)
        d = deltas(fm)
        @test d == (0.001, 0.0, 0.001)
        mx = maxs(fm)
        @test mx[1] ≈ 0.03
        @test mx[3] ≈ 0.24

        # axis_index
        @test axis_index(fm, :r) == 1
        @test axis_index(fm, :theta) == 2
        @test axis_index(fm, :z) == 3
        @test_throws ArgumentError axis_index(fm, :x)

        # coord_vec
        r = coord_vec(fm, :r)
        @test length(r) == 31
        @test r[1] ≈ 0.0
        @test r[end] ≈ 0.03

        z = coord_vec(fm, :z)
        @test length(z) == 481
        @test z[1] ≈ -0.24
        @test z[end] ≈ 0.24

        # coord_vecs
        vecs = coord_vecs(fm)
        @test length(vecs) == 3
        @test length(vecs[1]) == 31
        @test length(vecs[3]) == 481

        # Per-axis accessors
        @test dr(fm) == 0.001
        @test dz(fm) == 0.001
        @test rmin(fm) == 0.0
        @test rmax(fm) ≈ 0.03
        @test zmin(fm) == -0.24
        @test zmax(fm) ≈ 0.24
    end

    @testset "Boolean queries" begin
        fm = FieldMesh(FIELDMESH_FILE)

        @test is_static(fm)
        @test frequency(fm) == 0.0
        @test is_pure_magnetic(fm)
        @test !is_pure_electric(fm)
    end

    @testset "Native physical components" begin
        fm = FieldMesh(FIELDMESH_FILE)
        @test hasproperty(fm, :Br) && hasproperty(fm, :Ez)
        @test !hasproperty(fm, :Bx)
        @test_throws ArgumentError fm.Bx
        @test_throws ArgumentError fm.weight
        @test size(fm.Bz) == fm.grid_size
        @test raw_component(fm, :Bz)[1, 1, 241] ≈ 1.0
        @test fm.Bz[1, 1, 241] ≈ 0.06
        @test field_magnitude(fm, :B) ≈ sqrt.(abs2.(fm.Br) .+ abs2.(fm.Btheta) .+ abs2.(fm.Bz))
        @test all(iszero, field_magnitude(fm, :E))
        @test :Ez ∉ fm.component_names
        untouched = copy(fm)
        @test all(iszero, fm.Ez)
        fm.Ez[1] = 0
        @test fm == untouched
        @test_throws ArgumentError (fm.Ez[1] = 9.0)
        @test_throws ArgumentError field_magnitude(fm, :Q)

        grid = (; geometry="rectangular", grid_origin=(0, 0, 0), grid_spacing=(1, 1, 1),
                  grid_size=(2, 2, 2), ele_anchor_pt="center", harmonic=1, fundamental_frequency=10.0)
        mesh = FieldMesh(; grid..., components=Dict(:Ex => fill(4im, grid.grid_size), :By => zeros(grid.grid_size)))
        @test is_pure_electric(mesh)
        @test frequency(mesh) == 10.0
        @test all(==(4), field_magnitude(mesh, :E))
        mesh.By[1] = im
        @test mesh.By[1] == im
        @test_throws DimensionMismatch FieldMesh(; grid..., components=Dict(:Ex => zeros(1, 1, 1)))
        @test_throws ArgumentError FieldMesh(; grid..., components=Dict(:Er => zeros(2, 2, 2)))
    end

    @testset "Changing the solenoid scale" begin
        fm = FieldMesh(FIELDMESH_FILE)
        bz = fm.Bz
        axis_profile = @view bz[1, 1, :]
        snapshot = copy(bz)
        center = CartesianIndex(1, 1, 241)
        @test fm.field_scale ≈ 0.06
        @test snapshot[center] ≈ 0.06

        fm.field_scale = 0.12
        @test bz[center] ≈ 0.12
        @test axis_profile[241] ≈ 0.12
        @test snapshot[center] ≈ 0.06
        @test field_at(fm, (0, 0, 0))[6] ≈ 0.12
        @test field_magnitude(fm, :B)[center] ≈ 0.12

        bz[center] = 0.24
        @test raw_component(fm, :Bz)[center] ≈ 2.0
        fm.field_scale = 0
        @test size(bz) == fm.grid_size
        @test all(iszero, bz)
        @test all(iszero, field_magnitude(fm, :B))
        bz[center] = 0
        @test_throws ArgumentError (bz[center] = 1.0)
        fm.field_scale = 0.06
        @test bz[center] ≈ 0.12

        fm.rf_phase = 0.25
        @test eltype(bz) === Float64
        @test iszero(axis_profile[241])
        @test eltype(fm.Bz) === ComplexF64
        @test collect(fm.Bz)[center] ≈ -0.12im
        @test only(fieldmesh_plot_onaxis(fm).series_list)[:y][241] ≈ -0.12
        @test field_at(fm, (0, 0, 0))[6] ≈ -0.12im
    end

    @testset "Setters" begin
        fm = FieldMesh(FIELDMESH_FILE)
        orig_zmin = zmin(fm)

        # Shift z origin
        set_min!(fm, :z, -0.5)
        @test zmin(fm) == -0.5
        @test zmax(fm) ≈ -0.5 + 0.001 * 480

        # Shift z max
        fm2 = FieldMesh(FIELDMESH_FILE)
        set_max!(fm2, :z, 1.0)
        @test zmax(fm2) ≈ 1.0

    end

    @testset "show and copy" begin
        fm = FieldMesh(FIELDMESH_FILE)
        s = sprint(show, fm)
        @test occursin("cylindrical", s)
        @test occursin("(31, 1, 481)", s)

        fm2 = copy(fm)
        @test fm == fm2
        fm2.Bz[1] = 99.0
        @test fm.Bz[1] != fm2.Bz[1]
    end

    @testset "HDF5 round-trip" begin
        fm = FieldMesh(FIELDMESH_FILE)

        tmpfile = tempname() * ".h5"
        try
            write_fieldmesh(tmpfile, fm)
            fm2 = FieldMesh(tmpfile)
            @test fm2.geometry == fm.geometry
            @test fm2.axis_labels == fm.axis_labels
            @test fm2.grid_origin == fm.grid_origin
            @test fm2.grid_spacing == fm.grid_spacing
            @test fm2.grid_size == fm.grid_size
            @test fm2.ele_anchor_pt == fm.ele_anchor_pt
            @test fm2.harmonic == fm.harmonic
            @test fm2.field_scale == fm.field_scale
            @test fm2.rf_phase == fm.rf_phase
            @test fm2.metadata == fm.metadata
            @test fm2 == fm
            @test fm2.component_names == fm.component_names
        finally
            isfile(tmpfile) && rm(tmpfile)
        end
    end
end

@testset "On-axis profiles and RF quadratures" begin
    x, y, z = (-1, 1), (-1, 1), 0:2
    field = [10 + 3xi + 2yi + zi for xi in x, yi in y, zi in z]
    fm = FieldMesh(; geometry="rectangular", grid_origin=(-1., -1., 0.), grid_spacing=(2., 2., 1.),
                   grid_size=size(field), ele_anchor_pt="center", harmonic=1, fundamental_frequency=1e9,
                   components=Dict(:Ex => im .* field, :Bz => (1+2im) .* field))
    profile = fieldmesh_plot_onaxis(fm)
    @test length(profile.series_list) == 3
    ex_im, bz_re, bz_im = profile.series_list
    @test ex_im[:y] ≈ 10 .+ z
    @test bz_re[:y] ≈ 10 .+ z
    @test bz_im[:y] ≈ 2 .* (10 .+ z)
    @test startswith(ex_im[:label], "Im ") && occursin("V/m", ex_im[:label])
    @test startswith(bz_re[:label], "Re ") && startswith(bz_im[:label], "Im ")

    @test fm.field_scale == 1 && fm.rf_phase == 0
    for op in (real, imag, abs)
        cut = fieldmesh_plot(fm; component=:Bz, transform=op, z=1)
        @test cut.series_list[1][:z].surf ≈ [op((1+2im)*(11 + 3xi + 2yi)) for yi in y, xi in x]
    end

    bz = fm.Bz
    fm.field_scale = 2
    fm.rf_phase = 0.25      # one quarter turn, multiplier -2im
    @test bz ≈ (4-2im) .* field
    @test field_magnitude(fm, :B) ≈ abs.(bz)
    @test field_at(fm, (0, 0, 1))[6] ≈ 11 * (4-2im)
    rf_cut = fieldmesh_plot(fm; component=:Bz, transform=imag, z=1)
    @test rf_cut.series_list[1][:z].surf ≈ [-2*(11 + 3xi + 2yi) for yi in y, xi in x]
    ex_re, bz_re, bz_im = fieldmesh_plot_onaxis(fm).series_list
    @test ex_re[:y] ≈ 2 .* (10 .+ z)
    @test bz_re[:y] ≈ 4 .* (10 .+ z)
    @test bz_im[:y] ≈ -2 .* (10 .+ z)
    bz[1] = 6 - 8im
    @test raw_component(fm, :Bz)[1] ≈ 4 + 3im

    # Opposite phases at neighboring samples have the same magnitude.
    fm.Ex[1, :, :] .= -im
    fm.Ex[2, :, :] .= im
    magnitude = fieldmesh_plot(fm; component=:Ex, transform=abs, x=0)
    @test magnitude.series_list[1][:z].surf == zeros(length(y), length(z))

    cylindrical = FieldMesh(; geometry="cylindrical", grid_origin=(0., 0., 0.), grid_spacing=(1., 0., 1.),
                            grid_size=(2, 1, 3), ele_anchor_pt="center", harmonic=1, fundamental_frequency=1e9,
                            components=Dict(:Ez => [im*(1+r+zi) for r in 0:1, t in 1:1, zi in z],
                                            :Br => zeros(2, 1, length(z))))
    cylindrical.Bz  # inspecting an omitted component should not add a trace
    cyl_series = only(fieldmesh_plot_onaxis(cylindrical).series_list)
    @test cyl_series[:y] ≈ 1 .+ z
    @test startswith(cyl_series[:label], "Im ")
    @test fieldmesh_plot(cylindrical; component=:Ez, transform=imag).series_list[1][:z].surf ≈
          [1+r+zi for r in 0:1, zi in z]
    @test fieldmesh_plot(cylindrical).series_list[1][:z].surf ≈
          [1+r+zi for r in 0:1, zi in z]

    cylindrical.Br[2, 1, :] .= im .* (1 .+ z)
    radial = fieldmesh_plot(cylindrical; component=:Br, transform=imag, mirror=true)
    @test radial.series_list[1][:z].surf[1, :] ≈ -(1 .+ z)
    radial_abs = fieldmesh_plot(cylindrical; component=:Br, transform=abs, mirror=true)
    @test radial_abs.series_list[1][:z].surf[1, :] ≈ 1 .+ z
end

@testset "Packed samples, component edits and RF phase" begin
    grid = (; geometry="rectangular", grid_origin=(0, 0, 0),
             grid_spacing=(1, 1, 1), grid_size=(2, 2, 2), ele_anchor_pt="center")
    position = (0.5, 0.5, 0.5)
    seed = reshape(Float32.(0:7), grid.grid_size)
    static = FieldMesh(; grid..., harmonic=0, fundamental_frequency=0,
                       components=Dict(:Ex => seed, :Bz => 2 .* seed))
    @test @inferred(field_at(static, position; time=0)) === (3.5f0, 0f0, 0f0, 0f0, 0f0, 7f0)
    itp = static.interpolator
    raw_component(static, :Ex)[1] = 8
    static.Bz[1] = 16
    @test field_at(static, position; time=0) === (4.5f0, 0f0, 0f0, 0f0, 0f0, 9f0)
    set_min!(static, :z, -1)
    @test static.interpolator === itp
    @test field_at(static, (0.5, 0.5, -0.5)) === (4.5f0, 0f0, 0f0, 0f0, 0f0, 9f0)
    @test_throws BoundsError field_at(static, position; time=0)

    rf = FieldMesh(; grid..., harmonic=2, fundamental_frequency=1f8, rf_phase=0.25,
                    components=Dict(:Bz => fill(ComplexF32(3, 4), grid.grid_size)))
    @test is_pure_magnetic(rf) && !is_static(rf)
    @test field_at(rf, position)[6] === ComplexF32(4, -3)
    @test @inferred(field_at(rf, position; time=0)) === (0f0, 0f0, 0f0, 0f0, 0f0, 4f0)
    t = 1.25e-9
    @test field_at(rf, position; time=t) ===
          field_at(rf, position; phase=0.25f0) ===
          (0f0, 0f0, 0f0, 0f0, 0f0, -3f0)
    @test field_at(static, (0.5, 0.5, -0.5); phase=0.25f0) ===
          (4.5f0, 0f0, 0f0, 0f0, 0f0, 9f0)
    @test_throws ArgumentError field_at(rf, position; time=t, phase=0.25f0)
end

@testset "Cartesian field sampling" begin
    xyz = (-0.3, 0.4, 0.2)
    r, theta, z = cartesian_to_cylindrical(xyz)
    @test r == 0.5
    @test all(isapprox.(cylindrical_to_cartesian((r, theta, z)), xyz))
    vector = (1.0 + 2im, 3.0 - im, 4.0im)
    cylindrical_vector = cartesian_to_cylindrical_vector(vector, theta)
    @test all(isapprox.(cylindrical_to_cartesian_vector(cylindrical_vector, theta), vector))

    solenoid = FieldMesh(FIELDMESH_FILE)
    native = field_at(solenoid, (0.01, 0.0, -0.04))
    cartesian = field_at_cartesian(solenoid, (0.0, 0.01, -0.04))
    @test cartesian == (-native[2], native[1], native[3], -native[5], native[4], native[6])
    axis = field_at_cartesian(solenoid, (0.0, 0.0, -0.04))
    @test axis == (0, 0, 0, 0, 0, field_at(solenoid, (0.0, 0.0, -0.04))[6])

    grid = (; grid_size=(2, 2, 2), ele_anchor_pt="center", harmonic=1,
             fundamental_frequency=1e8, rf_phase=0.125)
    values = [ComplexF32(j, 1) for i in 1:2, j in 1:2, k in 1:2]
    rf = FieldMesh(; grid..., geometry="cylindrical", grid_origin=(0, 3pi/2, 0),
                    grid_spacing=(1, pi/2, 1), components=Dict(:Er => values, :Bz => values))
    p = (0.5, -0.5, 0.5)
    theta = -pi/4
    from_native = field_at(rf, (hypot(p[1], p[2]), 7pi/4, p[3]))
    evaluated = field_at_cartesian(rf, p)
    @test evaluated isa NTuple{6,ComplexF32}
    expected = (cylindrical_to_cartesian_vector(from_native[1:3], theta)...,
                cylindrical_to_cartesian_vector(from_native[4:6], theta)...)
    @test all(isapprox.(evaluated, expected; rtol=1e-6))
    @test field_at_cartesian(rf, p; time=2.5e-9) === field_at_cartesian(rf, p; phase=0.25)
    @test_throws BoundsError field_at_cartesian(rf, (0.5, 0.5, 0.5))

    rectangular = FieldMesh(; grid..., geometry="rectangular", grid_origin=(0, 0, 0),
                             grid_spacing=(1, 1, 1), components=Dict(:Ex => values))
    @test field_at_cartesian(rectangular, (0.5, 0.5, 0.5); phase=0.25) ===
          field_at(rectangular, (0.5, 0.5, 0.5); phase=0.25)
end
