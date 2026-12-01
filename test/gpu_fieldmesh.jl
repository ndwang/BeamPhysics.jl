using BeamPhysics, CUDA, Test
CUDA.functional(true) || error("CUDA is not functional")
println("GPU: ", CUDA.name(CUDA.device()))
function kernel(out, mesh, points, sample, timing)
    i = Int(threadIdx().x)
    if i <= length(points)
        @inbounds out[i] = sample(mesh, points[i]; timing...)::eltype(out)
    end
    return nothing
end
@testset "BeamPhysics field sampling in CUDA kernels" begin
    for T in (Float32, Float64), kind in (:rectangular, :cylindrical, :axisymmetric), harmonic in (0, 1)
        @testset "$T $kind harmonic=$harmonic" begin
            ax = kind === :axisymmetric
            rect = kind === :rectangular
            dims = (2, ax ? 1 : 2, 2)
            realdata = reshape(T.(1:prod(dims)), dims)
            data = harmonic == 0 ? realdata : complex.(realdata, reverse(realdata))
            mesh = FieldMesh(; grid_size=dims, geometry=rect ? "rectangular" : "cylindrical",
                grid_origin=(0,0,0), grid_spacing=(1,ax ? 0 : pi/2,1),
                ele_anchor_pt="center", harmonic, fundamental_frequency=1e8, rf_phase=0.125,
                field_scale=2, components=Dict((rect ? :Ex : :Er) => data, :Bz => data))
            gpumesh = CUDA.Adapt.adapt(CuArray, mesh)
            @test isbitstype(typeof(CUDA.cudaconvert(gpumesh)))
            for api in (field_at, field_at_cartesian)
                y0 = ax && api === field_at ? zero(T) : T(0.25)
                points = [(T(0.25), y0, T(0.5)), (zero(T), zero(T), one(T))]
                gpu_points = CuArray(points)
                for kw in ((;time=T(1.25e-9)),(;phase=T(0.125)),NamedTuple())
                    expected = [api(mesh,p; kw...) for p in points]
                    S = isempty(kw) ? Complex{T} : T
                    @test eltype(expected) === NTuple{6,S}
                    out = CuArray{NTuple{6,S}}(undef,length(points))
                    CUDA.@sync @cuda threads=length(points) kernel(out, gpumesh, gpu_points, api, kw)
                    @test all(isapprox(a,b; rtol=32eps(T),atol=32eps(T)) for (u,v) in zip(Array(out),expected) for (a,b) in zip(u,v))
                end
            end
        end
    end
end
