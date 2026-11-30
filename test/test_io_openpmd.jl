using HDF5
using AtomicAndPhysicalConstants: C_LIGHT, E_CHARGE
import BeamPhysics:
    pmd_init, pmd_field_init,
    write_component_data, write_pmd_bunch, write_pmd_field,
    particle_data_dict, write_particle_group,
    particle_paths, field_paths,
    particle_array, component_data,
    is_constant_component, constant_component_value,
    all_components, component_str, offset_component_name,
    load_field_attrs,
    COMPONENT_FROM_ALIAS,
    write_unit_h5, read_unit_h5

const _PARTICLE_FILE = joinpath(@__DIR__, "initial_particles.h5")
const _FIELD_FILE    = joinpath(@__DIR__, "lcls2_solenoid_fieldmesh.h5")

@testset "I/O (openPMD)" begin

    @testset "Bmad one-element scalar attributes" begin
        mktempdir() do dir
            file = joinpath(dir, "particles.h5")
            pg = single_particle(pz=1e6, status=Int32(1), weight=2e-12)
            write_particle_group(file, pg)
            h5open(file, "r+") do h5
                g = h5["data/1/electron"]
                for (node, keys) in ((h5, ("basePath", "particlesPath")),
                                     (g, ("speciesType", "numParticles", "totalCharge", "chargeUnitSI")),
                                     (g["weight"], ("value", "unitSI", "unitSymbol")),
                                     (g["particleStatus"], ("value",)))
                    for key in keys
                        value = attrs(node)[key]
                        HDF5.delete_attribute(node, key)
                        attrs(node)[key] = [value]
                    end
                end
                @test constant_component_value(g["particleStatus"]) === Int32(1)
                @test particle_array(g, "status"; slice=1) === Int32(1)
                @test read_unit_h5(g["weight"]).symbol == "C"
            end
            restored = ParticleGroup(file)
            @test restored.status isa Vector{Int32}
            @test restored.status == pg.status
            @test restored.weight == pg.weight
        end
    end

    # External fixtures from Python openPMD-beamphysics (3110930). h5py writes
    # the particle IDs as UInt64, including one above the signed 64-bit range.
    @testset "Python openPMD files" begin
        fixture(name) = joinpath(@__DIR__, "fixtures", name)
        fm = FieldMesh(fixture("openpmd_python_rf.h5"))
        ex = [100i + 10j + k + im*(1+i-2k) for i in 0:1, j in 0:2, k in 0:3]
        @test fm.Ex ≈ ex .* (-2im)
        @test fm.Bz ≈ fill((3 + 2im) * (-2im), size(ex))
        @test raw_component(fm, :Ex) == ex
        @test raw_component(fm, :Bz) == fill(3 + 2im, size(ex))
        @test fm.field_scale == 2
        @test fm.rf_phase == 0.25
        @test fm.metadata["gridLowerBound"] == [-1, 2, 3]
        @test fm.metadata["customParameter"] == 42
        h5open(fixture("openpmd_python_rf.h5")) do h5
            g = h5[only(field_paths(h5))]
            axes = Tuple(attrs(g)["axisLabels"])
            cut = (2, 2:3, 2:4)
            @test component_data(g["electricField/x"]; axis_labels=axes, slice=cut) == ex[cut...]
            @test component_data(g["magneticField/z"]; axis_labels=axes, slice=cut) == fill(3 + 2im, 2, 3)
        end

        path = fixture("openpmd_python_particles.h5")
        pg = ParticleGroup(path)
        ids = UInt64[101, 207, (UInt64(1) << 63) + 5]
        @test pg.id == ids
        @test pg.t ≈ [3, 7, 11] .* 1e-9
        @test pg.extra[:spin_x] ≈ [1, 0, 0]
        @test pg.extra[:p0c] ≈ fill(2e6, 3)
        @test view(pg, 2:3).extra[:ix_ele] == [0, 2]

        mktempdir() do dir
            file = joinpath(dir, "particles.h5")
            raw = ParticleGroup(path; include_time_offset=false)
            @test raw.t ≈ [0, 1, 2] .* 1e-9
            write_particle_group(file, raw; t_offset=[3, 6, 9] .* 1e-9)
            @test isapprox(ParticleGroup(file), pg)
            @test ParticleGroup(file).id == ids

            for rows in (1:2:3, [3, 1])
                write_particle_group(file, view(pg, rows))
                restored = ParticleGroup(file)
                @test isapprox(restored, pg[rows])
                @test restored.id == ids[rows]
            end

            file = joinpath(dir, "field.h5")
            fm.Ex[2, 1, 1] = 8 - 6im
            ex[2, 1, 1] = 3 + 4im   # stored value before multiplication by -2im
            write_fieldmesh(file, fm)
            h5open(file) do h5
                g = h5[only(field_paths(h5))]
                @test attrs(g)["fieldScale"] == 2
                @test attrs(g)["RFphase"] == 0.25
                @test read(g["electricField/x"]) == permutedims(ex, (3, 2, 1))
                @test attrs(g["magneticField/z"])["shape"] == collect(size(ex))
            end
            @test FieldMesh(file) == fm
        end
    end


    @testset "saving a disabled RF map preserves the profile" begin
        mktempdir() do dir
            file = joinpath(dir, "zero-scale.h5")
            cp(joinpath(@__DIR__, "fixtures", "openpmd_python_rf.h5"), file)
            h5open(file, "r+") do h5
                g = h5[only(field_paths(h5))]
                HDF5.delete_attribute(g, "fieldScale")
                attrs(g)["fieldScale"] = 0.0
            end
            fm = FieldMesh(file)
            expected = copy(raw_component(fm, :Ex))
            expected[1, 1, 2] *= 0.98
            raw_component(fm, :Ex)[1, 1, 2] *= 0.98
            @test any(!iszero, expected)
            @test all(iszero, fm.Ex)
            @test_throws ArgumentError fm.Ex[1, 1, 1] = 1 + 2im
            fm.Ex[1, 1, 1] = 0
            write_fieldmesh(file, fm)
            restored = FieldMesh(file)
            @test restored.field_scale == 0.0
            @test raw_component(restored, :Ex) == expected
            @test all(iszero, restored.Ex)
            restored.field_scale = 2.0
            @test restored.Ex ≈ -2im .* expected
        end
    end

    @testset "static field profile and component unit round trip" begin
        samples = reshape(ComplexF32[1.2345 + 3im, -3.51 - 2im], 2, 1, 1)
        millitesla = PMDUnit("mT", 1e-3, "magnetic_field")
        fm = FieldMesh(; geometry="rectangular", grid_origin=(0, 0, 0),
                       grid_spacing=(0.1, 0.1, 0.1), grid_size=size(samples),
                       ele_anchor_pt="center", harmonic=0, fundamental_frequency=0,
                       field_scale=0.37, components=Dict(:Bz => samples),
                       component_units=Dict(:Bz => millitesla))
        mktempdir() do dir
            file = joinpath(dir, "field.h5")
            write_fieldmesh(file, fm)
            restored = FieldMesh(file)
            @test raw_component(restored, :Bz) == samples
            @test eltype(raw_component(restored, :Bz)) === ComplexF32
            @test restored.Bz ≈ real.(samples) .* (0.37 * 1e-3)
            @test restored.component_units[:Bz].symbol == "mT"
            @test restored.component_units[:Bz].scale == 1e-3
            restored.field_scale = 1.6
            write_fieldmesh(file, restored)
            h5open(file) do h5
                g = h5[only(field_paths(h5))]
                bz = g["magneticField/z"]
                @test attrs(g)["fieldScale"] == 1.6
                @test attrs(bz)["unitSI"] == 1e-3
                @test attrs(bz)["unitSymbol"] == "mT"
                @test attrs(bz)["unitDimension"] == collect(millitesla.dims)
                @test read(bz) == permutedims(samples, (3, 2, 1))
            end
        end
    end

    # ── pmd_init / pmd_field_init ──────────────────────────────────────────

    @testset "pmd_init / pmd_field_init" begin
        @testset "pmd_init sets required attributes" begin
            tmpfile = tempname() * ".h5"
            try
                h5open(tmpfile, "w") do h5
                    pmd_init(h5)
                end
                h5open(tmpfile, "r") do h5
                    a = attrs(h5)
                    @test a["basePath"]         == "/data/%T/"
                    @test a["dataType"]         == "openPMD"
                    @test a["openPMD"]          == "2.0.0"
                    @test a["openPMDextension"] == "BeamPhysics;SpeciesType"
                    @test a["particlesPath"]    == "./"
                end
            finally
                rm(tmpfile; force=true)
            end
        end

        @testset "pmd_init custom basePath" begin
            tmpfile = tempname() * ".h5"
            try
                h5open(tmpfile, "w") do h5
                    pmd_init(h5; basePath="/custom/%T/", particlesPath="particles/")
                end
                h5open(tmpfile, "r") do h5
                    @test attrs(h5)["basePath"]      == "/custom/%T/"
                    @test attrs(h5)["particlesPath"]  == "particles/"
                end
            finally
                rm(tmpfile; force=true)
            end
        end

        @testset "pmd_field_init sets required attributes" begin
            tmpfile = tempname() * ".h5"
            try
                h5open(tmpfile, "w") do h5
                    pmd_field_init(h5)
                end
                h5open(tmpfile, "r") do h5
                    a = attrs(h5)
                    @test a["dataType"]           == "openPMD"
                    @test a["openPMD"]            == "2.0.0"
                    @test a["openPMDextension"]   == "BeamPhysics"
                    @test a["externalFieldPath"]  == "/ExternalFieldPath/%T/"
                end
            finally
                rm(tmpfile; force=true)
            end
        end
    end

    # ── write_particle_group + ParticleGroup round-trip ────────────────────

    @testset "ParticleGroup write/read round-trip" begin
        @testset "single particle" begin
            pg = single_particle(x=1e-3, px=1e6, y=2e-3, py=-5e5,
                                 z=0.01, pz=1e9, t=1e-12, weight=1e-15)
            tmpfile = tempname() * ".h5"
            try
                write_particle_group(tmpfile, pg)
                pg2 = ParticleGroup(SubString(tmpfile, 1))
                @test length(pg2) == 1
                @test pg2.x  ≈ pg.x   rtol=1e-12
                @test pg2.px ≈ pg.px  rtol=1e-12
                @test pg2.y  ≈ pg.y   rtol=1e-12
                @test pg2.py ≈ pg.py  rtol=1e-12
                @test pg2.z  ≈ pg.z   rtol=1e-12
                @test pg2.pz ≈ pg.pz  rtol=1e-12
                @test pg2.t  ≈ pg.t   rtol=1e-12
                @test pg2.weight ≈ pg.weight rtol=1e-12
            finally
                rm(tmpfile; force=true)
            end
        end

        @testset "real beam from initial_particles.h5" begin
            pg = ParticleGroup(_PARTICLE_FILE)
            tmpfile = tempname() * ".h5"
            try
                write_particle_group(tmpfile, pg)
                pg2 = ParticleGroup(tmpfile)
                @test length(pg2) == length(pg)
                @test isapprox(pg, pg2; rtol=1e-12)
            finally
                rm(tmpfile; force=true)
            end
        end
    end

    # ── particle_paths / field_paths ───────────────────────────────────────

    @testset "particle_paths" begin
        @testset "written file with %%T pattern" begin
            tmpfile = tempname() * ".h5"
            try
                pg = single_particle(pz=1e9)
                write_particle_group(tmpfile, pg)
                h5open(tmpfile, "r") do h5
                    pp = particle_paths(h5)
                    @test length(pp) == 1
                    @test occursin("data", pp[1])
                    # The resolved path should contain a group with species
                    g = h5[pp[1]]
                    @test haskey(g, "electron")
                end
            finally
                rm(tmpfile; force=true)
            end
        end

        @testset "initial_particles.h5" begin
            h5open(_PARTICLE_FILE, "r") do h5
                pp = particle_paths(h5)
                @test length(pp) == 1
                g = h5[pp[1]]
                @test haskey(g, "position") || length(keys(g)) >= 1
            end
        end
    end

    @testset "field_paths" begin
        @testset "file without externalFieldPath returns empty" begin
            tmpfile = tempname() * ".h5"
            try
                h5open(tmpfile, "w") do h5
                    pmd_init(h5)
                end
                h5open(tmpfile, "r") do h5
                    @test field_paths(h5) == String[]
                end
            finally
                rm(tmpfile; force=true)
            end
        end

        if isfile(_FIELD_FILE)
            @testset "solenoid field mesh" begin
                h5open(_FIELD_FILE, "r") do h5
                    fp = field_paths(h5)
                    @test length(fp) >= 1
                    @test occursin("ExternalFieldMesh", fp[1])
                end
            end
        end
    end

    # ── particle_array ─────────────────────────────────────────────────────

    @testset "particle_array" begin
        @testset "reads position, momentum, time, weight, status" begin
            h5open(_PARTICLE_FILE, "r") do h5
                pp = particle_paths(h5)
                pg_h5 = h5[pp[1]]
                # Navigate to species subgroup if needed
                if !haskey(pg_h5, "position")
                    pg_h5 = pg_h5[first(keys(pg_h5))]
                end

                x  = particle_array(pg_h5, "x")
                px = particle_array(pg_h5, "px")
                t  = particle_array(pg_h5, "t")
                @test length(x) > 0
                @test length(px) == length(x)
                @test length(t)  == length(x)
            end
        end

        @testset "aliases resolve correctly" begin
            # Check that alias mapping exists
            @test COMPONENT_FROM_ALIAS["x"]  == "position/x"
            @test COMPONENT_FROM_ALIAS["px"] == "momentum/x"
            @test COMPONENT_FROM_ALIAS["t"]  == "time"
            @test COMPONENT_FROM_ALIAS["status"] == "particleStatus"
            @test COMPONENT_FROM_ALIAS["weight"] == "weight"
        end

        @testset "momentum converted to eV/c" begin
            # Write known momentum, read back, verify unit conversion
            pg = single_particle(px=1e6, pz=1e9)
            tmpfile = tempname() * ".h5"
            try
                write_particle_group(tmpfile, pg)
                h5open(tmpfile, "r") do h5
                    pp = particle_paths(h5)
                    sg = h5[pp[1]]
                    if !haskey(sg, "position")
                        sg = sg[first(keys(sg))]
                    end
                    px_read = particle_array(sg, "px")
                    @test px_read[1] ≈ 1e6 rtol=1e-10
                end
            finally
                rm(tmpfile; force=true)
            end
        end

        @testset "include_offset=false" begin
            h5open(_PARTICLE_FILE, "r") do h5
                pp = particle_paths(h5)
                pg_h5 = h5[pp[1]]
                if !haskey(pg_h5, "position")
                    pg_h5 = pg_h5[first(keys(pg_h5))]
                end
                x_with    = particle_array(pg_h5, "x"; include_offset=true)
                x_without = particle_array(pg_h5, "x"; include_offset=false)
                # If no offset group exists, they should be equal
                if !haskey(pg_h5, "positionOffset")
                    @test x_with == x_without
                else
                    @test length(x_with) == length(x_without)
                end
            end
        end
    end

    # ── component_data / is_constant / constant_component_value ────────────

    @testset "component_data and constant components" begin
        @testset "array vs constant components in initial_particles.h5" begin
            h5open(_PARTICLE_FILE, "r") do h5
                pp = particle_paths(h5)
                pg_h5 = h5[pp[1]]
                if !haskey(pg_h5, "position")
                    pg_h5 = pg_h5[first(keys(pg_h5))]
                end

                # position/x should be a dataset (not constant)
                pos_x = pg_h5["position/x"]
                @test !is_constant_component(pos_x)
                dat = component_data(pos_x)
                @test length(dat) > 0

                # position/z should be constant (all zeros)
                pos_z = pg_h5["position/z"]
                @test is_constant_component(pos_z)
                val = constant_component_value(pos_z)
                @test val == 0.0
            end
        end

        @testset "write_component_data constant path" begin
            tmpfile = tempname() * ".h5"
            try
                u = PMDUnit("m", 1.0, "length")
                h5open(tmpfile, "w") do h5
                    # All-same values → should write as constant
                    write_component_data(h5, "const_test", fill(42.0, 10); unit=u)
                end
                h5open(tmpfile, "r") do h5
                    g = h5["const_test"]
                    @test is_constant_component(g)
                    @test constant_component_value(g) == 42.0
                end
            finally
                rm(tmpfile; force=true)
            end
        end

        @testset "write_component_data array path" begin
            tmpfile = tempname() * ".h5"
            try
                data = [1.0, 2.0, 3.0]
                h5open(tmpfile, "w") do h5
                    write_component_data(h5, "arr_test", data)
                end
                h5open(tmpfile, "r") do h5
                    ds = h5["arr_test"]
                    @test !is_constant_component(ds)
                    dat = component_data(ds)
                    @test dat ≈ data
                end
            finally
                rm(tmpfile; force=true)
            end
        end

        @testset "component_data with unit_factor" begin
            tmpfile = tempname() * ".h5"
            try
                data = [1.0, 2.0, 3.0]
                u = PMDUnit("m", 1.0, "length")
                h5open(tmpfile, "w") do h5
                    write_component_data(h5, "scaled", data; unit=u)
                end
                h5open(tmpfile, "r") do h5
                    # unit_factor=2 should multiply data by 2
                    dat = component_data(h5["scaled"]; unit_factor=2)
                    @test dat ≈ data .* 2
                end
            finally
                rm(tmpfile; force=true)
            end
        end
    end

    # ── all_components / component_str / offset_component_name ─────────────

    @testset "all_components" begin
        h5open(_PARTICLE_FILE, "r") do h5
            pp = particle_paths(h5)
            pg_h5 = h5[pp[1]]
            if !haskey(pg_h5, "position")
                pg_h5 = pg_h5[first(keys(pg_h5))]
            end
            comps = all_components(pg_h5)
            @test "position/x" in comps
            @test "position/y" in comps
            @test "position/z" in comps
            @test "momentum/x" in comps
            @test "momentum/y" in comps
            @test "momentum/z" in comps
            @test "time"        in comps
            @test "weight"      in comps
        end
    end

    @testset "component_str" begin
        h5open(_PARTICLE_FILE, "r") do h5
            pp = particle_paths(h5)
            pg_h5 = h5[pp[1]]
            if !haskey(pg_h5, "position")
                pg_h5 = pg_h5[first(keys(pg_h5))]
            end
            s = component_str(pg_h5, "position/x")
            @test occursin("position/x", s)
            @test occursin("length", s)

            s_const = component_str(pg_h5, "position/z")
            @test occursin("constant", s_const)
        end
    end

    @testset "offset_component_name" begin
        @test offset_component_name("position/x")  == "positionOffset/x"
        @test offset_component_name("momentum/z")  == "momentumOffset/z"
        @test offset_component_name("time")         == "timeOffset"
        @test offset_component_name("weight")       == "weightOffset"
    end

    # ── write_pmd_bunch / particle_data_dict ───────────────────────────────

    @testset "particle_data_dict" begin
        pg = single_particle(x=1e-3, px=5e5, pz=1e9, weight=1e-15)
        d = particle_data_dict(pg)

        @test d["x"]  == pg.x
        @test d["px"] == pg.px
        @test d["y"]  == pg.y
        @test d["py"] == pg.py
        @test d["z"]  == pg.z
        @test d["pz"] == pg.pz
        @test d["t"]  == pg.t
        @test d["status"]    == pg.status
        @test d["weight"]    == pg.weight
        @test d["id"]        == pg.id
        @test d["species"]   == "electron"
        @test d["n_particle"] == 1
        @test d["charge"]    == charge(pg)
    end

    @testset "validate time offsets before writing" begin
        pg = ParticleGroup(joinpath(@__DIR__, "fixtures", "openpmd_python_particles.h5"))
        mktempdir() do dir
            file = joinpath(dir, "particles.h5")
            write_particle_group(file, pg[1])
            original = read(file)
            for offsets in ([1e-9, 2e-9], zeros(2))
                @test_throws DimensionMismatch write_particle_group(file, pg; t_offset=offsets)
                @test read(file) == original
            end
            h5open(file, "r+") do h5
                @test_throws DimensionMismatch write_pmd_bunch(h5, particle_data_dict(pg);
                                                              name="new_bunch", t_offset=zeros(2))
                @test !haskey(h5, "new_bunch")
            end
            write_particle_group(file, pg; t_offset=1e-9)
            @test ParticleGroup(file).t ≈ pg.t .+ 1e-9
        end
    end

    @testset "write_pmd_bunch round-trip" begin
        pg = single_particle(x=2e-3, px=3e5, pz=2e9, weight=5e-16)
        tmpfile = tempname() * ".h5"
        try
            h5open(tmpfile, "w") do h5
                pmd_init(h5)
                g = create_group(h5, "data/1")
                write_pmd_bunch(g, particle_data_dict(pg))
            end
            pg2 = ParticleGroup(tmpfile)
            @test isapprox(pg, pg2; rtol=1e-12)
        finally
            rm(tmpfile; force=true)
        end
    end

    # ── write_pmd_field ────────────────────────────────────────────────────

    @testset "write_pmd_field" begin
        tmpfile = tempname() * ".h5"
        try
            field_data = Dict{String, Any}(
                "attrs" => Dict{String, Any}(
                    "eleAnchorPt"       => "center",
                    "gridGeometry"      => "rectangular",
                    "axisLabels"        => ["x", "y", "z"],
                    "gridLowerBound"    => [0, 0, 0],
                    "gridOriginOffset"  => [0.0, 0.0, 0.0],
                    "gridSpacing"       => [0.001, 0.001, 0.001],
                    "gridSize"          => [10, 10, 10],
                    "harmonic"          => [0],
                ),
                "components" => Dict(:Ex => fill(2.0, 10, 10, 10), :Bz => zeros(10, 10, 10)),
                "component_units" => Dict(:Ex => PMDUnit("MV/m", 1e6, "electric_field")),
            )
            h5open(tmpfile, "w") do h5
                pmd_field_init(h5)
                for invalid in (
                    Dict("components" => Dict("electricField/x" => zeros(10, 10, 10))),
                    Dict("component_units" => Dict("Ex" => PMDUnit("V/m"))),
                    Dict("component_units" => Dict(:Ey => PMDUnit("V/m"))),
                    Dict("component_units" => Dict(:Ex => PMDUnit("T"))),
                )
                    @test_throws ArgumentError write_pmd_field(h5, merge(field_data, invalid); name="invalid")
                    @test !haskey(h5, "invalid")
                end
                g = create_group(h5, "ExternalFieldPath/1")
                write_pmd_field(g, field_data)
            end
            h5open(tmpfile, "r") do h5
                fp = field_paths(h5)
                @test length(fp) == 1
                g = h5[fp[1]]
                a, _ = load_field_attrs(attrs(g))
                @test a["gridGeometry"] == "rectangular"
                @test a["eleAnchorPt"]  == "center"
                @test a["gridSize"]     == [10, 10, 10]
                @test attrs(g["electricField/x"])["unitSI"] == 1e6
                @test attrs(g["magneticField/z"])["unitSI"] == 1
                @test FieldMesh(g).Ex[1] == 2e6
            end
            fm = FieldMesh(tmpfile)
            fm.component_units[:Ex] = PMDUnit("T")
            @test_throws ArgumentError write_fieldmesh(tmpfile, fm)
            @test FieldMesh(tmpfile).Ex[1] == 2e6
        finally
            rm(tmpfile; force=true)
        end
    end

    # ── load_field_attrs with solenoid file ────────────────────────────────

    if isfile(_FIELD_FILE)
        @testset "load_field_attrs on solenoid" begin
            h5open(_FIELD_FILE, "r") do h5
                fp = field_paths(h5)
                g = h5[fp[1]]
                a, other = load_field_attrs(attrs(g))

                @test a["gridGeometry"]    == "cylindrical"
                @test a["eleAnchorPt"]     == "center"
                @test a["axisLabels"]      == ["r", "theta", "z"]
                @test length(a["gridSize"]) == 3
                @test a["gridSize"][1] > 0
                @test haskey(a, "gridSpacing")
                @test haskey(a, "gridOriginOffset")
                @test haskey(a, "gridLowerBound")
                @test haskey(a, "harmonic")

                # Field group should have magneticField
                @test haskey(g, "magneticField")
                mg = g["magneticField"]
                @test "r" in keys(mg)
                @test "z" in keys(mg)
            end
        end
    end

end  # I/O (openPMD)
