# SPDX-License-Identifier: GPL-2.0-only
# Wave 5, cluster jl-matrix (lane jl-matrix-helpers-r2). R metafor 5.3-4 answers obtained by running R.
# Run (repository root): OPENBLAS_NUM_THREADS=1 JULIA_NUM_THREADS=4 julia --project=. test/port/runtests_w5_jl_matrix.jl
using Test, Logging
using Metafor
const MP = Metafor
const RS = MP.Reshape

@testset "w5 jl-matrix" begin
    @testset "se / se_rma on rma_glmm are named (R: intrcpt)" begin
        d = (ai=[4, 6, 3, 62, 33, 180, 8, 505, 29, 17, 186, 5, 27], bi=[119, 300, 228, 13536, 5036, 1361, 2537, 87886, 7470, 1699, 50448, 2493, 16886],
             ci=[11, 29, 11, 248, 47, 372, 10, 499, 45, 65, 141, 3, 29], di=[128, 274, 209, 12619, 5761, 1079, 619, 87892, 7232, 1600, 27197, 2338, 17825])
        g = with_logger(() -> rma_glmm(; measure="OR", d...), NullLogger())
        for s in (MP.se(g), MP.se_rma(g))
            @test s isa MP.NamedVec
            @test s.names == ["intrcpt"]
            @test isapprox(s.values[1], 0.1755651; rtol=1e-4)   # R: 0.1755651
        end
    end
    @testset "vec2mat numeric dimnames (R: 1.5 2 3)" begin
        @test vec2mat([0.3, 0.2, 0.1]; dimnames=[1.5, 2.0, 3.0]).dimnames[1] == ["1.5", "2", "3"]
        @test vec2mat([0.3, 0.2, 0.1]; dimnames=[1.5, 2.0, 3.0]).dimnames[2] == ["1.5", "2", "3"]
        @test vec2mat([0.3]; dimnames=["a", "b"]).dimnames[1] == ["a", "b"]
    end
    @testset "make.names(unique = TRUE) / contrmat column names (R: a.b.1 a.b)" begin
        @test RS._make_names(["a b", "a.b"]; unique=true) == ["a.b.1", "a.b"]
        @test RS._make_names(["a", "a"]; unique=true) == ["a", "a.1"]
        r = contrmat(RS.RFrame(["t1", "t2"], Any[Union{Missing,String}["a b", "a.b"], Union{Missing,String}["a.b", "z"]]);
                     grp1="t1", grp2="t2", append=false)
        @test r.dimnames[2] == ["a.b.1", "z", "a.b"]   # R: a.b.1 z a.b
    end
    @testset "cmicalc(method = NA) (R: 1 1 1 1)" begin
        @test cmicalc([5.0, 20.0, NaN, 1.0]; method=missing) == [1.0, 1.0, 1.0, 1.0]
        @test cmicalc([5.0, 20.0]; method=false) == [1.0, 1.0]
        @test_throws ArgumentError cmicalc([5.0]; method="zzz")
    end
    @testset "getmfopt on a non-list option state (R: subscript out of bounds)" begin
        try
            set_mfopt_raw(5)
            e = try getmfopt("space"); nothing catch err err end
            @test e isa ErrorException && e.msg == "subscript out of bounds"
            e = try getmfopt("space"; default=3); nothing catch err err end
            @test e isa ErrorException && e.msg == "subscript out of bounds"
            @test getmfopt() == 5
        finally
            reset_mfopt()
        end
        @test getmfopt("space") === nothing   # R: options(metafor = NULL); NULL[["space"]] is NULL
        reset_mfopt()
    end
end
