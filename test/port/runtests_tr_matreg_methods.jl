# SPDX-License-Identifier: GPL-2.0-only
# Oracle tests for src/port/tr_matreg_methods.jl against test/port/oracle_tr/matreg_methods.json
# (metafor 5.3-4; generator make_matreg_methods.R; simulated data only). rtol 1e-8 (atol 1e-13); text compared exactly.
# Run: julia --project=test/port test/port/runtests_tr_matreg_methods.jl   (from the repository root)
using Test, Logging
push!(LOAD_PATH, @__DIR__)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor
isdefined(MP, :matreg_predict) || Base.include(MP, joinpath(@__DIR__, "..", "..", "src", "port", "tr_matreg_methods.jl"))

const G = JSON.parsefile(joinpath(@__DIR__, "oracle_tr", "matreg_methods.json"))
const I = G["inputs"]
L(v) = v isa AbstractVector ? v : [v]
num(v) = Float64[e === nothing ? NaN : Float64(e) for e in L(v)]
mat(rows) = Matrix(reduce(hcat, [num(r) for r in L(rows)])')
close(a, b) = isapprox(Float64.(vec(a)), num(b) |> vec; rtol=1e-8, atol=1e-13, nans=true)
txt(x; kw...) = (io = IOBuffer(); MP.matreg_print(io, x; kw...); s = String(take!(io)); s[1:end-1])
const NM3 = [0.5 -1 1; 0 0 0; 1 2 -0.5]
const NM2 = [5 -2; 6 -1.5]

function fit(case)
    f = G["cases"][case]["fit"]
    Rm = mat(I[get(f, "R", f["cov"] ? "S" : "R")])
    kw = Dict{Symbol,Any}(:cov => f["cov"])
    get(f, "means", false) && (kw[:means] = num(I[get(f, "means_in", "means")]))
    haskey(f, "n") ? (kw[:n] = f["n"]) : (kw[:V] = mat(I[f["V"]]))
    haskey(f, "level") && (kw[:level] = f["level"])
    x = MP.matreg(f["y"], Int.(L(f["x"])); R=(mat=Rm, names=String.(I["names"][1:size(Rm, 1)])), kw...)
    haskey(f, "digits") && (x.d[:digits] = f["digits"])   # R: matreg(..., digits=) stores x$digits
    x
end

@testset "matreg methods vs R 5.3-4" begin
    for case in keys(G["cases"])
        o = G["cases"][case]["out"]; x = fit(case)
        @testset "$case print/summary/confint" begin
            @test txt(x) == o["print"]
            @test txt(x; digits=2) == o["print_d2"]
            @test txt(x; signif_stars=false) == o["print_nostars"]
            @test txt(MP.matreg_summary(x)) == o["summary"]
            @test txt(MP.matreg_summary(x; digits=3)) == o["summary_d3"]
            for (key, kw) in (("confint", (;)), ("confint_90", (level=90,)), ("confint_d2", (digits=2,)))
                ci = MP.matreg_confint(x; kw...)
                @test close(ci.tab[:, 1], o[key]["estimate"]) && close(ci.tab[:, 2], o[key]["ci_lb"]) && close(ci.tab[:, 3], o[key]["ci_ub"])
                @test ci.rownames == L(o[key]["rownames"])
                @test txt(ci) == o[key]["print"]
            end
        end
    end
    PRED = [
        ("cor_n", "pred_mat", (NM3,), (;)), ("cor_n", "pred_vec", ([0.5, -1, 1],), (;)),
        ("cor_n", "pred_adj", (NM3,), (adjust=true, level=90)), ("cor_n", "pred_vcov", (NM3,), (vcov=true,)),
        ("cor_n", "pred_transf", (NM3,), (transf=exp,)), ("cor_n", "pred_d2", (NM3,), (digits=2,)),
        ("cor_n", "pred_named", (NM3[:, [3, 1, 2]],), (colnames=["x3", "x1", "x2"], rownames=["a", "b", "c"], addx=true)),
        ("cov_means", "pred_mat", (NM2,), (;)), ("cov_means", "pred_noint", (NM2,), (intercept=false, addx=true)),
        ("cov_means", "pred_pcols", (hcat(ones(2), NM2),), (intercept=false,)),
        ("cov_nomeans", "pred_mat", (NM2,), (;)), ("cov_nomeans", "pred_noint", (NM2,), (intercept=false,)),
        ("single", "pred_vec", ([-1, 0, 1.5],), (names=["a", "b", "c"],)), ("single", "pred_one", (2,), (;)),
        ("cor_V", "pred_mat", (NM3,), (;)), ("cor_V", "pred_vcov", (NM3,), (vcov=true,)), ("cor_V", "pred_adj", (NM3,), (adjust=true,)),
        ("cov_V", "pred_mat", (NM2,), (;)), ("level90_d3", "pred_mat", (NM3,), (;))]
    for (case, key, a, kw) in PRED
        @testset "$case $key" begin
            o = G["cases"][case]["out"][key]
            pr = if haskey(o, "warnings")
                @test_logs (:warn, L(o["warnings"])[1]) MP.matreg_predict(fit(case), a...; kw...)
            else
                MP.matreg_predict(fit(case), a...; kw...)
            end
            if haskey(o, "vcov")
                @test close(permutedims(pr.vcov), vcat(L(o["vcov"])...))
                @test pr.vcov_names == L(o["vcov_names"])
                pr = pr.pred
            end
            @test close(pr.pred, o["pred"]) && close(pr.se, o["se"]) && close(pr.ci_lb, o["ci_lb"]) && close(pr.ci_ub, o["ci_ub"])
            @test pr.slab == String.(L(o["slab"])) && pr.transf == o["transf"]
            @test pr.ddf == (get(o, "ddf", nothing) === nothing ? nothing : Float64(o["ddf"]))
            if haskey(o, "X")
                @test close(permutedims(pr.X), vcat(L(o["X"])...)) && pr.X_colnames == L(o["X_colnames"])
            end
            if startswith(o["print"], "ERROR: ")
                @test_throws ArgumentError(o["print"][8:end]) txt(pr)
            else
                @test txt(pr) == o["print"]
            end
        end
    end
    @testset "predict errors" begin
        o = G["cases"]["cor_n"]["out"]; x = fit("cor_n")
        @test_throws ArgumentError(o["err_nonewmods"]) MP.matreg_predict(x)
        @test_throws ArgumentError(o["err_dims"]) MP.matreg_predict(x, [1.0 2.0])
    end
end
