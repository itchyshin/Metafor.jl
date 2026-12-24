# transf / atransf with targs: the built-in transformations take targs as a keyword, a user function as its second
# argument; both work in every plot and method. Expected values: metafor 5.3-4 on dat.pritz1997.
using Test, Metafor
d = escalc("PFT"; xi=:xi, ni=:ni, data=load_dataset("dat.pritz1997")); r = rma(:yi, :vi; data=d)
q = rma(:yi, :vi; data=escalc("PLO"; xi=:xi, ni=:ni, data=load_dataset("dat.pritz1997")))
mv = rma_mv(:yi, :vi; random="~ 1 | study", data=d)
H = transf_ipft_hm; T = (ni=Float64.(d.ni),)
an(p) = [string(t) for c in p.trace if c.fn == "text" && haskey(c.args, "labels") for t in vcat(c.args["labels"]) if occursin("[", string(t))]
const WANT = Dict(
    "forest.hm" => ["0.60 [0.28, 0.88]", "0.87 [0.77, 0.95]", "0.79 [0.59, 0.94]", "0.81 [0.42, 1.00]", "0.77 [0.34, 1.00]", "0.54 [0.38, 0.70]", "1.00 [0.86, 1.00]", "0.93 [0.72, 1.00]", "0.60 [0.44, 0.75]", "1.00 [0.83, 1.00]", "0.76 [0.63, 0.87]", "0.50 [0.17, 0.83]", "0.83 [0.56, 1.00]", "0.95 [0.77, 1.00]", "0.80 [0.70, 0.89]", "Proportion [95% CI]"],
    "forest.atransf.hm" => ["0.60 [0.28, 0.88]", "0.87 [0.77, 0.95]", "0.79 [0.59, 0.94]", "0.81 [0.42, 1.00]", "0.77 [0.34, 1.00]", "0.54 [0.38, 0.70]", "1.00 [0.86, 1.00]", "0.93 [0.72, 1.00]", "0.60 [0.44, 0.75]", "1.00 [0.83, 1.00]", "0.76 [0.63, 0.87]", "0.50 [0.17, 0.83]", "0.83 [0.56, 1.00]", "0.95 [0.77, 1.00]", "0.80 [0.70, 0.89]", "Proportion [95% CI]"],
    "forest.int" => ["0.59 [0.31, 0.83]", "0.84 [0.73, 0.91]", "0.77 [0.57, 0.89]", "0.82 [0.38, 0.97]", "0.78 [0.32, 0.97]", "0.53 [0.39, 0.67]", "0.96 [0.59, 1.00]", "0.92 [0.62, 0.99]", "0.59 [0.45, 0.72]", "0.95 [0.55, 1.00]", "0.73 [0.61, 0.82]", "0.50 [0.22, 0.78]", "0.82 [0.52, 0.95]", "0.93 [0.67, 0.99]", "0.74 [0.65, 0.82]", "Proportion [95% CI]"],
    "forest.default.hm" => ["0.60 [0.28, 0.88]", "0.87 [0.77, 0.95]", "0.79 [0.59, 0.94]", "0.81 [0.42, 1.00]", "0.77 [0.34, 1.00]", "0.54 [0.38, 0.70]", "1.00 [0.86, 1.00]", "0.93 [0.72, 1.00]", "0.60 [0.44, 0.75]", "1.00 [0.83, 1.00]", "0.76 [0.63, 0.87]", "0.50 [0.17, 0.83]", "0.83 [0.56, 1.00]", "0.95 [0.77, 1.00]", "Proportion [95% CI]"],
    "forest.cumul.hm" => ["0.80 [0.70, 0.89]", "0.81 [0.71, 0.90]", "0.81 [0.69, 0.91]", "0.81 [0.68, 0.92]", "0.81 [0.67, 0.92]", "0.82 [0.67, 0.93]", "0.85 [0.71, 0.96]", "0.82 [0.67, 0.93]", "0.80 [0.63, 0.93]", "0.84 [0.67, 0.96]", "0.79 [0.63, 0.92]", "0.80 [0.52, 0.98]", "0.91 [0.76, 0.99]", "0.95 [0.77, 1.00]", "Proportion [95% CI]"])
@testset "forest" begin
    @test an(forest(r; transf=H, targs=T, header=true, draw=false)) == WANT["forest.hm"]
    @test an(forest(r; atransf=H, targs=T, draw=false)) == WANT["forest.atransf.hm"]
    @test an(forest(q; transf=transf_ilogit_int, targs=(tau2=q.tau2,), draw=false)) == WANT["forest.int"]
    @test an(forest(d.yi, d.vi; transf=H, targs=T, draw=false)) == WANT["forest.default.hm"]
    @test an(forest(cumul(r); transf=H, targs=T, draw=false)) == WANT["forest.cumul.hm"]
    @test_throws ArgumentError forest(q; transf=transf_ilogit_int, draw=false)
end
@testset "numbers" begin
    w = [0.802899891, 0.702205630, 0.889346796]
    @test vec(collect(confint(mv; fixed=true, transf=H, targs=T).fixed)) ≈ w atol = 1e-8
    @test predict(mv; transf=H, targs=T).pred[1] ≈ w[1] atol = 1e-8
    @test predict(r; transf=(x, t) -> x * t.a, targs=(a=2,)).pred[1] ≈ 2.16935836 atol = 1e-7
    p = regplot(rma(:yi, :vi; mods="~ ni", data=d); mod="ni", transf=H, targs=T, draw=false)
    @test p.yi[1:3] ≈ [0.947989657, 0.832272391, 0.5] atol = 1e-8
    @test_throws ArgumentError regplot(rma(:yi, :vi; mods="~ ni", data=d); mod="ni", transf=x -> x, targs=T, draw=false)
end
