# SPDX-License-Identifier: GPL-2.0-only
# j29: printing the result of fmtt() (and fmtp/fmtp2/fmtx). R prints a noquote character vector as `[1] z = 2.5000, p-val = 0.0120`
# (quoted: `[1] "z = ..."`), with index labels, width-80 wrapping, names above the values and matrix layout; the port printed
# `noquote ["z = 2.5000, p-val = 0.0120"]`. fmtx() is `noquote(right = TRUE)`: right-aligned cells.
# Oracle: oracle_j29/oracle-j29-fmtt-show.json (metafor 5.3-4, R 4.6.0; made by oracle_j29/make_j29_fmtt_show.R).
# Run: JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 julia --project=. test/port/runtests_j29_fmtt_show.jl   (from the repository root)
using Test
push!(LOAD_PATH, @__DIR__)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor
oracle = JSON.parsefile(joinpath(@__DIR__, "oracle_j29", "oracle-j29-fmtt-show.json"))
shown(x) = sprint(show, MIME("text/plain"), x)
# R's lines (trailing blanks kept) joined as the port prints them (no final newline)
want(case) = join(String.(oracle[case]), "\n")
nm(x, names) = MP.NamedVec(names, x)
FC = MP.FmtChar
m(v, r, c) = MP.HMatrix(v; rownames=r, colnames=c)

@testset "j29 print of fmt* results" begin
    @testset "fmtt" begin   # the argsweep case: print(fmtt(2.5, "z", pval = 0.012))
        @test shown(MP.fmtt(2.5, "z"; pval=0.012)) == want("fmtt_base")
        @test shown(MP.fmtt(2.5, "z"; pval=0.012, quote_=true)) == want("fmtt_quote")
        @test shown(MP.fmtt(2.5, "t"; df=12, pval=0.012)) == want("fmtt_df")
        @test shown(MP.fmtt(2.5, "F"; df1=2, df2=10, pval=0.012, digits=2, pname="p")) == want("fmtt_F")
        @test shown(MP.fmtt(123456.789, "a rather long test statistic name that goes on and on"; df=12, pval=1e-8, digits=3, sep=false)) == want("fmtt_long")
        # print() of the value is still the compact repr used elsewhere (only the text/plain display changed)
        @test occursin("noquote", sprint(show, MP.fmtt(2.5, "z"; pval=0.012)))
    end
    @testset "fmtp / fmtp2 vectors" begin
        p5 = [0.5, 0.0123, 0.00001, NaN, 0.9999]
        @test shown(MP.fmtp(p5)) == want("fmtp_vec")
        @test shown(MP.fmtp(p5; quote_=true)) == want("fmtp_vec_quote")
        @test shown(MP.fmtp(range(0.001, 0.999, length=31); pname="p", equal=true, sep=true)) == want("fmtp_long")
        @test shown(MP.fmtp(range(0.001, 0.999, length=12))) == want("fmtp_long12")
        @test shown(MP.fmtp2([0.5, 0.0123, 0.00001])) == want("fmtp2_vec")
    end
    @testset "named vectors" begin
        p3 = [0.5, 0.0123, 0.00001]
        @test shown(MP.fmtp(nm(p3, ["a", "bb", "ccc"]))) == want("fmtp_named")
        @test shown(MP.fmtp(nm(p3, ["a", "bb", "ccc"]); quote_=true)) == want("fmtp_named_quote")
        @test shown(MP.fmtp(nm(collect(range(0.01, 0.99, length=25)), ["study$i" for i in 1:25]))) == want("fmtp_named_long")
    end
    @testset "matrices" begin
        M = [0.5 0.7; 0.0123 NaN; 0.00001 0.2]
        @test shown(MP.fmtp(m(M, ["r1", "row2", "r3"], ["A", "colB"]))) == want("fmtp_matrix")
        @test shown(MP.fmtp(m(M, ["r1", "row2", "r3"], ["A", "colB"]); quote_=true)) == want("fmtp_matrix_quote")
        @test shown(MP.fmtp(m([0.5 0.7; 0.0123 0.3; 0.00001 0.2], nothing, nothing))) == want("fmtp_matrix_nodimnames")
        W = reshape(collect(range(0.001, 0.999, length=60)), 3, 20)
        @test shown(MP.fmtp(m(W, nothing, ["column$j" for j in 1:20]))) == want("fmtp_matrix_wide")
    end
    @testset "matrices without dimnames: [i,] / [,j] labels" begin
        X9 = reshape(collect(range(0.01, 0.9, length=18)), 9, 2)
        X12 = reshape(collect(range(0.01, 0.9, length=24)), 12, 2)
        @test shown(MP.fmtp(m(X9, nothing, nothing))) == want("fmtp_matrix_9")
        @test shown(MP.fmtp(m(X12, nothing, nothing))) == want("fmtp_matrix_12")
        @test shown(MP.fmtx(m(X9, nothing, nothing); digits=2)) == want("fmtx_matrix_9")
        @test shown(MP.fmtx(m(X12, nothing, nothing); digits=2)) == want("fmtx_matrix_12")
        @test shown(MP.fmtx(m([1.5 3.0; 2.25 4.0], ["a", "bbbbbb"], nothing); digits=2)) == want("fmtx_matrix_rn_nocn")
        @test shown(MP.fmtp(m([0.5 0.00001; 0.0123 0.7], nothing, nothing); quote_=true)) == want("fmtp_matrix_nocn_quote")
        @test shown(MP.fmtx(m(reshape(collect(1:12) .+ 0.5, 1, 12), nothing, nothing); digits=1)) == want("fmtx_matrix_12cols")
        @test shown(MP.fmtp(m(reshape(collect(range(0.1, 0.9, length=12)), 1, 12), nothing, nothing))) == want("fmtp_matrix_12cols")
    end
    @testset "fmtx is right-aligned" begin
        @test shown(MP.fmtx([1.0002, 2.0001, 3.0])) == want("fmtx_vec")
        @test shown(MP.fmtx([-1.0, 1.0]; flag=" ")) == want("fmtx_vec_neg")
        @test shown(MP.fmtx([10.5, 2.0, NaN, 333.25]; digits=1)) == want("fmtx_right_vec")
        @test shown(MP.fmtx(nm([1.0, 22.5], ["a", "bb"]))) == want("fmtx_right_named")
        @test shown(MP.fmtx(m([1.5 3.0; 2.25 4.0], nothing, ["x", "y"]); digits=2)) == want("fmtx_matrix")
        @test shown(MP.fmtx(m([10.5 3.0; 2.0 444.25], ["r1", "row2"], ["x", "yy"]); digits=1)) == want("fmtx_right_matrix")
        @test shown(MP.fmtx([10.5, 2.0]; digits=1, quote_=true)) == want("fmtx_quote")
    end
    @testset "layout edge cases" begin
        @test shown(FC(fill("0123456789", 8))) == want("vec_boundary")            # a vector line may be exactly 80 wide
        @test shown(FC(fill("x"^18, 1, 4), nothing, nothing, nothing, true)) == want("mat_boundary")   # a matrix block must be < 80
        @test shown(FC(fill("x"^18, 1, 4), nothing, nothing, nothing, true, true)) == want("mat_boundary_right")
        @test shown(FC(String[])) == want("empty")
        @test shown(FC(String[], String[])) == want("empty_named")
        @test shown(FC(Matrix{String}(undef, 0, 2), nothing, nothing, ["x", "y"], true)) == want("empty_matrix_cn")
        @test shown(FC(Matrix{String}(undef, 0, 2), nothing, nothing, nothing, true)) == want("empty_matrix")
        @test shown(FC(["a\"b", "c\\d"]; noquote=false)) == want("quote_escape")
        @test shown(FC(["w"^100])) == want("single_wide")
    end
end
