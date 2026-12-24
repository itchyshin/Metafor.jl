# SPDX-License-Identifier: GPL-2.0-only
# Lane jl-fit-prints-sel-r2: rtext_* on an object of the wrong class, and plot_permutest panel titles.
# R 4.6.0 / metafor 5.3-4: print.rma.uni(1), print.rma.mv(1), print.permutest.rma.uni(1), print.profile.rma(1) stop with
#   Argument 'x' must be an object of class "<class>".
# plot.permutest.rma.uni titles each panel "Coefficient: <name>" with the model's coefficient names (intrcpt, ablat).
# Run: julia --project=<env> test/port/runtests_w5_jl_fit_prints.jl   (from the worktree root)
using Test, Logging
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor
msg(f) = try f(); "" catch e; e isa ArgumentError ? e.msg : "WRONG " * string(typeof(e)) end
cls(c) = "Argument 'x' must be an object of class \"$c\"."

b = load_dataset("dat.bcg"); dat = escalc("RR"; ai=b.tpos, bi=b.tneg, ci=b.cpos, di=b.cneg)
@testset "rtext_* wrong class" begin
    @test msg(() -> MP.rtext(1.0)) == cls("rma.uni")
    @test msg(() -> MP.rtext_mv(rma_uni(dat.yi, dat.vi))) == cls("rma.mv")
    @test msg(() -> MP.rtext_permutest(1.0)) == cls("permutest.rma.uni")
    @test msg(() -> MP.rtext_profile(1.0)) == cls("profile.rma")
    @test msg(() -> MP.rtext_selmodel(1.0)) == cls("rma.uni")
    @test startswith(MP.rtext(rma_uni(dat.yi, dat.vi)), "\nRandom-Effects Model")
end
@testset "plot_permutest titles use coefficient names" begin
    yi = dat.yi[1:6]; vi = dat.vi[1:6]; d6 = (ablat=Float64.(b.ablat[1:6]),)
    p = with_logger(NullLogger()) do
        permutest(rma_uni(yi, vi; mods="~ ablat", data=d6, method="DL"); exact=true)
    end
    tr = MP.plot_permutest(p; beta=[1, 2], draw=false).trace
    @test [c.args["main"] for c in tr if c.fn == "hist" && haskey(c.args, "main")] == ["Coefficient: intrcpt", "Coefficient: ablat"]
end
