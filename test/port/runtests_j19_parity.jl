# SPDX-License-Identifier: GPL-2.0-only
# 9 December 2026 (j19): small parity faults found by comparing the port with metafor 5.3-4 (R values typed in below,
# obtained from R 4.6.0 + metafor 5.3-4 on 9 Dec 2026).
#   formula(rma.glmm(mods = ~ ablat)) -> "~ablat";  format(c(1.5, NaN, 2)) -> "1.5" "NaN" "2.0" (NA stays "NA");
#   llplot("OR", addyi = FALSE) on a table with zero cells stops with "missing value where TRUE/FALSE needed".
# Run: julia --project=. test/port/runtests_j19_parity.jl   (from the repository root)
using Test, Logging
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor

@testset "j19 parity" begin
    @testset "formula of an rma.glmm fit is deparsed" begin
        t = (ai=[4.,6,3,62,33,180,8,505,29,17,186,5,27], bi=[119.,300,228,13536,5036,1361,2537,87886,7470,1699,50448,2493,16886],
             ci=[11.,29,11,248,47,372,10,499,45,65,141,3,29], di=[128.,274,209,12619,5761,1079,619,87892,7232,1600,27197,2338,17825])
        ablat = [44.,55,42,52,13,44,19,13,27,42,18,33,33]
        fit = with_logger(NullLogger()) do
            MP.rma_glmm(; measure="OR", t..., mods="~ ablat", data=(ablat=ablat,), model="UM.FS")
        end
        @test MP.formula(fit) == "~ablat"
    end
    @testset "format_real: NaN is NaN, missing is NA" begin
        @test MP.format_real([1.5, NaN, 2.0]) == ["1.5", "NaN", "2.0"]
        @test MP.format_real([1.5, missing, 2.0]) == ["1.5", " NA", "2.0"]
    end
    @testset "fmtx(numeric(0)) is an empty list, as in R (sapply artefact)" begin
        r = MP.fmtx(Float64[])
        @test r isa MP.RList && length(r) == 0
        @test MP.fmtx([1.0, 2.5]).values == ["1.0000", "2.5000"]
    end
    @testset "plot of a location-scale permutest result (R: class permutest.rma.ls, permutest.rma.uni)" begin
        yi = [-0.8893, -1.5854, -1.3481, -1.4416, -0.2175, -0.7861]; vi = [0.3256, 0.1946, 0.4154, 0.0200, 0.0512, 0.0069]
        d6 = (ablat=[44., 55, 42, 52, 13, 44],)
        with_logger(NullLogger()) do
            fit = MP.rma_uni(yi, vi; scale="~ ablat", data=d6)
            pt = MP.permutest(fit; exact=true, progbar=false)
            @test pt["class"] == ["permutest.rma.ls", "permutest.rma.uni"]
            r = MP.plot_permutest(pt; draw=false, QS=true)
            @test count(c -> c.fn == "hist", r.trace) >= 3
            fit2 = MP.rma_uni(vcat(yi, [-1.62, 0.01]), vcat(vi, [.2, .05]); mods="~ ablat", scale="~ ablat", data=(ablat=[44., 55, 42, 52, 13, 44, 19, 13],))
            r2 = MP.plot_permutest(MP.permutest(fit2; iter=50, seed=1); draw=false, QS=true, QM=true)
            @test [c.args["main"] for c in r2.trace if c.fn == "hist"] ==
                  ["Omnibus Test of Location Coefficients", "Location Coefficient: ablat", "Omnibus Test of Scale Coefficients", "Scale Coefficient: ablat"]
        end
    end
    @testset "fmtx keeps HEAD/R behaviour for empty matrices and thresh" begin
        r = MP.fmtx(MP.HMatrix(zeros(0, 2), nothing, nothing))
        @test r isa MP.FmtChar && size(r.values) == (0, 2)
        @test_throws Exception MP.fmtx(Float64[]; thresh=1)
        err = try; MP.fmtx(Float64[]; thresh=1); catch e; e; end
        @test occursin("Can only use 'thresh' when 'x' is a scalar", sprint(showerror, err))
    end
    @testset "llplot GEN error texts as R" begin
        ll(vi) = try; with_logger(NullLogger()) do; MP.llplot("GEN"; yi=[0., 0, 0], vi=vi, xvals=10, draw=false); end; nothing; catch e; e; end
        for vi in ([.1, Inf, .1], [Inf, Inf, Inf])
            e = ll(vi); @test e isa ErrorException && e.msg == "'from' must be a finite number"
        end
        e = ll([.1, -.1, .1]); @test e isa ErrorException && e.msg == "missing value where TRUE/FALSE needed"
    end
    @testset "llplot with an undefined interval stops as R does" begin
        t = (ai=[12.,0,5,30,0,7,3,20], bi=[88.,40,0,70,25,93,47,80], ci=[8.,3,0,20,0,0,6,25], di=[92.,47,55,80,30,100,44,75])
        for kw in ((onlyo1=true,), (addyi=false,), (addvi=false,))
            err = try; with_logger(NullLogger()) do; MP.llplot("OR"; draw=false, t..., xvals=100, kw...); end; nothing; catch e; e; end
            @test err isa ErrorException && err.msg == "missing value where TRUE/FALSE needed"
        end
    end
end
