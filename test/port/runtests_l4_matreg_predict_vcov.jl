# SPDX-License-Identifier: GPL-2.0-only
# L4 fault 3 (16 Dec 2026): predict(<matreg>; vcov = true) against live R 5.3-4 (oracle_l4/make_matreg_predict_vcov.R).
# R returns list(pred = <predict.matreg>, vcov = <vcovmat>) and prints it as a list; the port returned a NamedTuple
# (pred, vcov, vcov_names) that printed as a Julia NamedTuple. Compared: element names, the numbers (rtol 1e-8, atol 1e-13, as
# runtests_tr_matreg_methods.jl), the row and column names of vcov, and the printed text exactly (trailing blank lines stripped).
# Run: OPENBLAS_NUM_THREADS=1 julia --project=test/port test/port/runtests_l4_matreg_predict_vcov.jl   (from the repository root)
using Test, Logging, JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor
const O = JSON.parsefile(joinpath(@__DIR__, "oracle_l4", "matreg_predict_vcov.json"))
L(v) = v isa AbstractVector ? v : [v]
num(v) = Float64[(e === nothing || e == "NA") ? NaN : Float64(e) for e in L(v)]
mat(rows) = Matrix(reduce(hcat, [num(r) for r in L(rows)])')
close(a, b) = isapprox(Float64.(vec(a)), vec(num(b)); rtol=1e-8, atol=1e-13, nans=true)
shown(x) = rstrip(sprint(show, MIME"text/plain"(), x), '\n')
const CM = mat(O["inputs"]["cmat"]); const VC = mat(O["inputs"]["Vc"])
const NAMES = ["y", "x1", "x2"]
function fit(name)
    name == "cor_n"  && return MP.matreg(1, 2:3; R=CM, n=50)
    name == "cor_nn" && return MP.matreg(1, 2:3; R=(mat=CM, names=NAMES), n=50)
    return MP.matreg(1, 2:3; R=CM, V=VC)
end
@testset "L4: predict.matreg(vcov = TRUE)" begin
    for (cs, o) in zip(O["cases"], O["out"])
        @testset "$(cs["id"])" begin
            nm = cs["newmods"] isa AbstractVector && !(cs["newmods"][1] isa AbstractVector) ? num(cs["newmods"]) : mat(cs["newmods"])
            kw = Dict{Symbol,Any}(Symbol(k) => v for (k, v) in cs["kw"])
            haskey(kw, :transf) && (kw[:transf] = exp)
            haskey(kw, :rownames) && (kw[:rownames] = String.(L(kw[:rownames])))
            p = MP.predict(fit(cs["fit"]), nm; vcov=true, kw...)
            if o["is_list"]
                @test collect(string.(keys(p))) == String.(L(o["names"]))
                @test collect(string.(propertynames(p)))[1:2] == String.(L(o["names"]))
                @test p.pred isa MP.MatregPredict
                pr = p.pred
                @test isapprox(p.vcov, mat(o["vcov"]); rtol=1e-8, atol=1e-13)
                @test p.vcov_names == String.(L(o["vcov_names"]))
            else
                pr = p
                @test pr isa MP.MatregPredict
            end
            @test close(pr.pred, o["pred"]) && close(pr.se, o["se"]) && close(pr.ci_lb, o["ci_lb"]) && close(pr.ci_ub, o["ci_ub"])
            @test shown(p) == rstrip(o["print"], '\n')
        end
    end
end
