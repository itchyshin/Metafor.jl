# SPDX-License-Identifier: GPL-2.0-only
# Regression tests (R-oracle values from metafor 5.3-4, simulated data, k = 24):
#  1. predict() for rma.mv with a single string level on an intercept-only fit is one level (not its characters),
#  2. cooks_distance / dfbetas / rstandard (rma.mv) and leave1out (rma.uni) with `subset`: R requires `cluster` at the
#     length of the data before subsetting and rejects the subset length.
# Run: julia --project=. test/port/runtests_rma_mv_diag_fix1.jl

using Test, Logging
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const IF = Metafor.InfluenceFamily
quiet(f) = with_logger(f, NullLogger())

yi = [-0.695, 0.4214, -0.5601, -0.3077, 0.3112, -0.3812, 0.0531, -0.3518, 0.1281, 0.1506, 0.5626, -0.3197, 0.4343, 0.0878, 0.4726, 0.0252, -0.0974, -0.7034, 0.8955, 0.086, 0.318, 0.6558, 0.9791, 0.4451]
vi = [0.0856, 0.0743, 0.0569, 0.0696, 0.0945, 0.0983, 0.0953, 0.0567, 0.0479, 0.048, 0.0438, 0.0395, 0.0737, 0.0422, 0.0907, 0.0993, 0.0991, 0.0924, 0.0922, 0.041, 0.0951, 0.0879, 0.0881, 0.0802]
x1 = [-0.841, 1.384, -1.255, 0.07, 1.711, -0.603, -0.472, -0.635, -0.286, 0.138, 1.228, -0.802, -1.08, -0.158, -1.072, -0.139, -0.597, -2.184, 0.241, -0.259, 0.901, 0.942, 1.468, 0.707]
study = repeat(1:8, inner=3); out = repeat(["o1", "o2", "o3"], 8); cl = repeat(["a", "b", "c", "d"], inner=6)
sub = trues(24); sub[6] = false; sub[10] = false
dat = (yi=yi, vi=vi, x1=x1, study=study, out=out, cl=cl)
rel(a, b) = maximum(abs.(a .- b) ./ max.(abs.(b), 1e-10))

@testset "predict rma.mv: single string level" begin
    f = quiet(() -> rma_mv(:yi, :vi; random="~ out | study", struct_="HCS", data=dat, tau2=[0.02, 0.03, 0.04], rho=0.3))
    p = predict(f; tau2_levels="o2", newvi=0.1)
    @test length(p.pred) == 1
    got = [p.pred[1], p.se[1], p.pi_lb[1], p.pi_ub[1]]
    @test rel(got, [0.102705179255517, 0.0699038441110793, -0.617128910924519, 0.822539269435554]) < 1e-7
    p2 = predict(f; tau2_levels=["o2"], newvi=0.1)
    @test p2.pred == p.pred && p2.pi_lb == p.pi_lb
end

@testset "influence with subset: cluster at the full length" begin
    f = quiet(() -> rma_mv(:yi, :vi; mods="~ x1", random=["~ 1 | study", "~ 1 | out"], data=dat, subset=sub, sigma2=[0.03, 0.02]))
    r = quiet(() -> IF.cooks_distance(f; cluster=cl, reestimate=false))
    @test rel(collect(r), [1.01592110407307, 0.309234961007737, 1.41804682694685, 0.45877810006153]) < 1e-7
    @test_throws ArgumentError IF.cooks_distance(f; cluster=cl[sub], reestimate=false)
    d = quiet(() -> IF.dfbetas(f; cluster=cl, reestimate=false))
    exp_ = Dict("intrcpt" => [-1.00197929273057, -0.0984156392325041, 0.691185536235824, 0.60368333526672],
                "x1" => [0.0476469209526497, 0.540238166895276, -0.925441566749406, 0.343630935928769])
    for (k, v) in exp_
        @test rel(collect(d[k]), v) < 1e-7
    end
    r0 = quiet(() -> IF.cooks_distance(f; reestimate=false))
    @test length(r0) == 22
    @test rel(collect(r0)[1:4], [0.107190821348494, 0.000555687866174584, 0.0117370610195708, 0.069150398291366]) < 1e-7
    s = quiet(() -> IF.rstandard(f; cluster=cl))
    @test rel(collect(s["cluster"]["X2"]), [6.33526843361868, 1.84684426630739, 9.24358145228087, 5.4923301873314]) < 1e-7
    @test_throws ArgumentError IF.rstandard(f; cluster=cl[sub])
end

@testset "leave1out rma.uni with subset" begin
    fu = quiet(() -> rma_uni(:yi, :vi; data=dat, subset=sub, method="DL"))
    l = quiet(() -> IF.leave1out(fu; cluster=cl))
    @test rel(collect(l["estimate"]), [0.204040526169493, 0.155271955378544, 0.148509894145175, -0.0321186712217731]) < 1e-7
    @test_throws ArgumentError IF.leave1out(fu; cluster=cl[sub])
end

@testset "predict docstrings are attached" begin
    # a docstring of the method for rma.mv fits exists (it used to sit inside an `if` block, where Julia drops it)
    md = Base.Docs.meta(Metafor)[Base.Docs.Binding(Metafor, :predict)]
    sigs = collect(keys(md.docs))
    @test any(s -> s == Tuple{Metafor.RmaMv}, sigs)
    txt = string(md.docs[Tuple{Metafor.RmaMv}].text...)
    @test occursin("tau2_levels", txt) && occursin("gamma2_levels", txt) && occursin("hetvar", txt) && occursin("newvi", txt)
    txtu = string(md.docs[Tuple{Metafor.Rma}].text...)
    @test occursin("hetvar", txtu) && occursin("gamma2_levels", txtu)
end
