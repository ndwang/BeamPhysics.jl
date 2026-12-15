using BeamPhysics
using Test
import Beamlines

@testset "Beamlines EM field callback" begin
    fm = FieldMesh(joinpath(@__DIR__, "lcls2_solenoid_fieldmesh.h5"))
    sol = Beamlines.Solenoid(L=0.5, em_field=fm)
    @test sol.em_field === fm
    @test isnothing(sol.em_field_params)
    position = (0.012, 0.016, -0.04)
    expected = field_at_cartesian(fm, position; time=0.0)
    @test !iszero(expected[6])
    @test sol.em_field(position..., 0.0, sol.em_field_params) == expected
    sol.em_field.field_scale *= 2
    @test sol.em_field(position..., 0.0) == 2 .* expected
    @test sol.em_field(0.0, 0.0, maxs(fm)[3] + 1, 0.0) == ntuple(_ -> 0.0, 6)
    @test_throws MethodError sol.em_field(position..., 0.0, (1.0,))

    rf = FieldMesh(; geometry="rectangular", grid_origin=(0, 0, 0),
                   grid_spacing=(1, 1, 1), grid_size=(1, 1, 1), ele_anchor_pt="beginning",
                   harmonic=1, fundamental_frequency=1.0e6, components=Dict(:Ex => fill(2.0im, 1, 1, 1)))
    quarter_period = 0.25 / frequency(rf)
    @test rf(0, 0, 0, quarter_period, nothing)[1] ≈ 2.0
    rf.rf_phase = 0.25
    @test rf(0, 0, 0, 0.0)[1] ≈ 2.0
end
