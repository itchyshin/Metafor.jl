# Axis labels and column headers of the plots equal R's .setlab() (metafor 5.3-4) for every measure; text labels of a
# plot keep their decimals; the rug is drawn; addpred given as text for a model with moderators; other small arguments.
using Test, Metafor
const MX = Metafor
const PM = Dict("\"Fisher's \" * z[phi]" => "Fisher's z[phi]", "\"Fisher's \" * z[r]" => "Fisher's z[r]", "R^2" => "R²",
                "z[R^2]" => "z[R²]", "arcsin(sqrt(p))" => "arcsin(sqrt(p))", "\"Alpha\"[HW]" => "Alpha[HW]", "\"Alpha\"[B]" => "Alpha[B]")
@testset "labels equal R" begin
    lines = readlines(joinpath(@__DIR__, "oracle_setlab_23dec", "setlab_r534.tsv"))[2:end]
    @test length(lines) == 7254
    bad = String[]
    for ln in lines
        m, fn, way, sh, want = split(ln, '\t')
        f = fn == "none" ? nothing : fn == "exp" ? exp : fn == "tanh" ? tanh : fn == "sqrt" ? sqrt : getfield(MX, Symbol(fn))
        short = sh == "true"
        got = MX._setlab(m, way == "transf" ? f : nothing, way == "atransf" ? f : nothing, short ? 3 : 1; short=short)
        want = startswith(want, "EXPR:") ? get(PM, want[6:end], "Phi^-1(p)") : want
        got == want || push!(bad, ln * " -> " * got)
    end
    @test isempty(bad)
end
trace_of(p) = hasproperty(p, :trace) ? p.trace : p["trace"]
labels_of(p) = [string(t) for c in trace_of(p) if haskey(c.args, "labels") for t in vcat(c.args["labels"])]
@testset "header of a standardized mean change" begin
    d = escalc("SMCR"; m1i=[30.6, 23.5, 0.5, 53.4], m2i=[38.5, 26.8, 0.7, 75.9], sd1i=[15.0, 3.1, 0.1, 14.5], ni=[20, 50, 9, 10], ri=[0.47, 0.64, 0.77, 0.89])
    @test any(occursin("SMC [95% CI]", t) for t in labels_of(forest(rma(:yi, :vi; data=d); draw=false)))
    @test any(occursin("SMC [95% CI]", t) for t in labels_of(forest(rma(d.yi, d.vi); draw=false)))
end
@testset "text labels keep their decimals, numbers do not get one" begin
    @test MX._plot_textlab(["6.0", "0.80"]) == ["6.0", "0.80"]
    @test MX._plot_textlab([6.0, 2.5]) == ["6", "2.5"]
end
@testset "small arguments" begin
    b = load_dataset("dat.bcg"); d = escalc("RR"; ai=:tpos, bi=:tneg, ci=:cpos, di=:cneg, data=b)
    s = rma(:yi, :vi; data=d)
    @test rstandard(s; progbar=false).z[1:2] ≈ [-0.2244251, -1.2629026] atol = 1e-6
    @test selmodel(s; type="beta", verbose=2).beta ≈ selmodel(s; type="beta").beta
    k = load_dataset("dat.berkey1998"); V = vcalc(:vi; cluster=:author, rvars=[:v1i, :v2i], data=k)
    m = rma_mv(:yi, V; mods="~ outcome - 1", random="~ outcome | trial", struct_="UN", data=k)
    @test length(trace_of(forest(m; addpred="AL", draw=false))) == length(trace_of(forest(m; draw=false)))
    @test_throws Exception forest(s; addpred="AL", draw=false)
end
if get(ENV, "METAFOR_DRAW_TEST", "") == "1"
    @eval using CairoMakie
    s = rma([-0.9, -1.6, -1.3, -1.4, 0.2, -0.4], [0.3, 0.2, 0.4, 0.02, 0.1, 0.05])
    plot_selmodel(selmodel(s; type="beta"); rug=true, file=joinpath(ENV["METAFOR_DRAW_DIR"], "rug.png"))
end
