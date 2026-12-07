#=
Tests of the GeometryOpsGPU submodule against GeometryOps, which accepts `ArrayPolygon`s as
GeoInterface polygons. With Float64 polygons the results must be the same, bit for bit; with
Float32 polygons they may differ by round-off.
=#
@testset "GeometryOpsGPU" begin
    GOG = Subzero.GeometryOpsGPU
    CT = Subzero.CoordinateTransformations
    # The points of a GeoInterface polygon's exterior ring, as tuples
    gi_points(p) = [(GI.x(q), GI.y(q)) for q in GI.getpoint(GI.getexterior(p))]

    @testset "ArrayPolygon" begin
        coords = zeros(2, 4, 2)
        coords[2, 1:4, 1] .= [0, 1, 1, 0]
        coords[2, 1:4, 2] .= [0, 0, 1, 0]
        p = GOG.ArrayPolygon(coords, 2, 4)
        @test GOG.npoint(p) == 4
        @test [GOG.getpoint(p, j) for j in 1:4] == [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 0.0)]
        # row 1 is left alone
        GOG.transform!(GOG.Translate(1.0, 2.0), p)
        @test [GOG.getpoint(p, j) for j in 1:4] == [(1.0, 2.0), (2.0, 2.0), (2.0, 3.0), (1.0, 2.0)]
        @test all(iszero, coords[1, :, :])
        # it's a GeoInterface polygon without holes, which GeometryOps accepts
        @test GI.testgeometry(p)
        @test GI.nhole(p) == 0
        @test gi_points(p) == [GOG.getpoint(p, j) for j in 1:4]
        @test GO.area(p) == 0.5
    end

    #= transform! changes the polygon in place, as GO.transform with CoordinateTransformations'
    types, and leaves the padding after its points alone =#
    @testset "transform! with $FT" for FT in (Float64, Float32)
        floes = _make_timestep_test_floes(FT, FloeSettings(FT))
        n = length(floes)
        original = Subzero.FixedWidthFloes(floes)
        Δx, Δy, Δα = FT(-2e4), FT(1234.5), FT(0.7)
        cs = [floes.centroid[i] for i in 1:n]
        transforms = (
            translate = (i -> GOG.Translate(Δx, Δy), i -> CT.Translation(Δx, Δy)),
            # the centre as a tuple, as in _move_poly: with a Vector, StaticArrays multiplies
            # with muladd, which may or may not be fused, depending on the CPU
            rotate_translate = (i -> GOG.RotateTranslate(Δα, cs[i]..., Δx, Δy),
                i -> CT.Translation(Δx, Δy) ∘
                    CT.recenter(CT.LinearMap(Subzero.Rotations.Angle2d(Δα)), Tuple(cs[i]))),
        )
        @testset "$name" for (name, (gog, ct)) in pairs(transforms)
            fwf = Subzero.FixedWidthFloes(floes)
            foreach(i -> GOG.transform!(gog(i), Subzero._floe_poly(fwf, i)), 1:n)
            expected = [gi_points(GO.transform(ct(i), Subzero._floe_poly(original, i))) for i in 1:n]
            # bit for bit in Float64, to round-off in Float32
            rtol = FT == Float64 ? 0.0 : 10eps(FT)
            @test isempty(_not_approx([reinterpret(FT, _fwf_points(fwf, i)) for i in 1:n],
                [reinterpret(FT, FT.(collect(Iterators.flatten(e)))) for e in expected]; rtol))
            @test isempty(_failing(i -> _fwf_padding_is_zero(fwf, i), 1:n))
        end
    end
end
