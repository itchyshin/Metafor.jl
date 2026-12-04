# SPDX-License-Identifier: GPL-2.0-only
# formula.rma / model.matrix.rma / update.rma / simulate.rma against metafor 5.3-4
# (oracle_tr/make_rma_model_object_utilities_formula_model_matrix_update_simulate_.R; simulated data).
# src/port/tr_rma_model_object_utilities_formula_model_matrix_update_simulate_.jl (wrapper) is not yet included by Metafor.jl, so it is loaded into the module here.
# Run: JULIA_NUM_THREADS=4 julia --project=test/port test/port/runtests_tr_rma_model_object_utilities_formula_model_matrix_update_simulate_.jl
using Test, Logging, LinearAlgebra
push!(LOAD_PATH, @__DIR__)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MF = Metafor
isdefined(MF, :update_rma) || Base.include(MF, joinpath(@__DIR__, "..", "..", "src", "port", "tr_rma_model_object_utilities_formula_model_matrix_update_simulate_.jl"))

const G = JSON.parsefile(joinpath(@__DIR__, "oracle_tr", "rma_model_object_utilities_formula_model_matrix_update_simulate_.json"))
const TOL = 1e-8     # iterative fits (REML/ML): variance components at 1e-6, draws at 1e-7 (stated in the cases)

num(v) = v === nothing ? NaN : Float64(v)
vecn(v) = v isa AbstractVector ? Float64[num(e) for e in v] : [num(v)]
matn(m) = permutedims(reduce(hcat, [vecn(r) for r in m["values"]]))
close_(a, b; tol=TOL) = isapprox(vec(Float64.(a)), vec(Float64.(b)); rtol=tol, atol=tol * 1e-2, nans=true)

const D0 = G["data"]
const D = Dict{Symbol,Any}(Symbol(k) => (k in ("g", "slab") ? String.(v) : vecn(v)) for (k, v) in D0)
D[:x2] = Union{Missing,Float64}[isnan(z) ? missing : z for z in D[:x2]]

quiet(f) = with_logger(NullLogger()) do; f(); end

F = quiet() do
    f = Dict{String,Any}()
    f["null"] = MF.fit_call(MF.rma_uni, D[:yi], D[:vi]; data=D)
    f["mod"] = MF.fit_call(MF.rma_uni, D[:yi], D[:vi]; mods="~ x1 + x2", data=D, slab=D[:slab])
    f["fac"] = MF.fit_call(MF.rma_uni, D[:yi], D[:vi]; mods="~ x1 * g", data=D)
    f["matx"] = MF.fit_call(MF.rma_uni, D[:yi], D[:vi]; mods=reshape(D[:x1], :, 1), data=D)
    f["ls"] = MF.fit_call(MF.rma_uni, D[:yi], D[:vi]; mods="~ x1", scale="~ x2", data=D)
    f["mv"] = MF.fit_call(MF.rma_mv, D[:yi], D[:vi]; mods="~ x1 + x2", random="~ 1 | cl/id", data=D, slab=D[:slab])
    f["mh"] = MF.fit_call(MF.rma_mh; ai=D[:ai], n1i=D[:n1i], ci=D[:ci], n2i=D[:n2i])
    f["peto"] = MF.fit_call(MF.rma_peto; ai=D[:ai], n1i=D[:n1i], ci=D[:ci], n2i=D[:n2i])
    f["sel"] = MF.fit_call(MF.selmodel, f["null"]; type="logistic")
    f
end

errmsg(f) = try f(); nothing catch e; e isa UndefVarError ? "object '$(e.var)' not found" : sprint(showerror, e) end
has(s, sub) = s !== nothing && occursin(sub, s)

@testset "formula.rma" begin
    for (key, m, typ) in [("null_mods", "null", "mods"), ("mod_mods", "mod", "mods"), ("fac_mods", "fac", "mods"),
                          ("mod_yi", "mod", "yi"), ("matx_mods", "matx", "mods"), ("ls_mods", "ls", "mods"),
                          ("ls_scale", "ls", "scale"), ("mv_mods", "mv", "mods"), ("mh_mods", "mh", "mods"),
                          ("sel_mods", "sel", "mods")]
        got = MF.formula_rma(F[m]; type=typ); exp = G["formula"][key]
        @test (got === nothing) == (exp === nothing)
        exp === nothing || @test MF.deparse_formula(got) == exp
    end
    @test has(errmsg(() -> MF.formula_rma(F["mod"]; type="scale")), G["formula"]["err_scale_uni"])
    @test has(errmsg(() -> MF.formula_rma(F["mod"]; type="foo")), G["formula"]["err_type"])
end

@testset "model.matrix.rma" begin
    for (key, m, act, asdf) in [("mod_omit", "mod", "na.omit", false), ("mod_exclude", "mod", "na.exclude", false),
                                ("mod_pass", "mod", "na.pass", false), ("mod_df", "mod", "na.omit", true),
                                ("fac_omit", "fac", "na.omit", false), ("mv_omit", "mv", "na.omit", false),
                                ("mv_exclude", "mv", "na.exclude", false), ("mh_omit", "mh", "na.omit", false),
                                ("peto_omit", "peto", "na.omit", false), ("sel_omit", "sel", "na.omit", false)]
        exp = G["model_matrix"][key]
        got = MF.model_matrix_rma(F[m]; asdf=asdf, na_action=act)
        if asdf
            @test got.names == exp["m"]["colnames"]
            got = reduce(hcat, got.columns)
        end
        @test close_(got, matn(exp["m"]))
    end
    for (key, act) in [("ls_omit", "na.omit"), ("ls_exclude", "na.exclude")]
        got = MF.model_matrix_rma(F["ls"]; na_action=act)
        @test close_(got.location, matn(G["model_matrix"][key]["location"]))
        @test close_(got.scale, matn(G["model_matrix"][key]["scale"]))
    end
    for (key, m, act) in [("mod_fail", "mod", "na.fail"), ("null_fail", "null", "na.fail"), ("ls_fail", "ls", "na.fail"),
                          ("err_naact", "mod", "na.foo")]
        @test has(errmsg(() -> MF.model_matrix_rma(F[m]; na_action=act)), G["model_matrix"][key]["error"])
    end
end

@testset "update.formula" begin
    # expected: R 4.6.0 deparse(update.formula(old, new))
    for (o, n, e) in [("~x", "~.-x", "~1"), ("~x-1", "~.-x", "~1 - 1"), ("~0+x", "~.", "~x - 1"),
                      ("~x1+g:x1", "~.", "~x1 + x1:g"), ("~g:x1+x1", "~.", "~x1 + g:x1"),
                      ("~x1*g", "~.+x2", "~x1 + g + x2 + x1:g"), ("yi~x1", "~.+I(x1^2)", "yi ~ x1 + I(x1^2)"),
                      ("~x1", "~ . + I(x2 *  3) + log(x2+1) + poly(x1,2,raw=TRUE)",
                       "~x1 + I(x2 * 3) + log(x2 + 1) + poly(x1, 2, raw = TRUE)"),
                      ("~(a+b+c)^2", "~.", "~a + b + c + a:b + a:c + b:c"), ("~a/b", "~.", "~a + a:b"), ("~a", "~.+b-a", "~b"),
                      ("y~a", "z~.", "z ~ a"), ("y~a", "log(.)~.", "log(y) ~ a"), ("~x1+x2", "~.:x3", "~x1:x3 + x2:x3"),
                      ("~a+b", "~.-1+0", "~a + b - 1"), ("~a+b", "~ -1 + .", "~a + b - 1"), ("~a", "~ . + I(-a)", "~a + I(-a)"),
                      ("~b+a+a:b", "~.", "~b + a + b:a"), ("~a:b + c", "~ .", "~c + a:b")]
        @test MF.update_formula(o, n) == e
    end
end

function cmpfit(got, exp)
    @test close_(vec([got.beta;]), vecn(exp["beta"]))
    @test close_(vec([got.se;]), vecn(exp["se"]))
    for a in ("tau2", "sigma2", "delta")
        exp[a] === nothing && continue
        hasproperty(got, Symbol(a)) || continue
        @test close_(vec([getproperty(got, Symbol(a));]), vecn(exp[a]); tol=1e-6)
    end
    if exp["coefnames"] !== nothing && hasproperty(got, :coefnames)
        @test got.coefnames == (exp["coefnames"] isa String ? [exp["coefnames"]] : exp["coefnames"])
    end
    f = MF.formula_rma(got)
    @test (f === nothing) == (exp["formula_mods"] === nothing)
    f === nothing || @test MF.deparse_formula(f) == exp["formula_mods"]
end

@testset "update.rma" begin
    for (key, m, f, kw) in [("uni_add", "mod", "~ . + g", ()), ("uni_drop", "mod", "~ . - x2", ()),
                            ("uni_null_add", "null", "~ x1", ()), ("uni_null_dot", "null", "~ . + x1 + x2", ()),
                            ("uni_inter", "mod", "~ . + x1:x2", ()), ("uni_noint", "mod", "~ . - 1", ()),
                            ("uni_fac_drop", "fac", "~ . - x1:g", ()), ("uni_method", "mod", nothing, (method="DL",)),
                            ("uni_extra", "mod", nothing, (test="knha", level=90)), ("uni_both", "null", "~ x1", (method="ML",)),
                            ("ls_add", "ls", "~ . + g", ()), ("ls_method", "ls", nothing, (method="ML",)),
                            ("mv_add", "mv", "~ . - x2", ()), ("mv_method", "mv", nothing, (method="ML",)),
                            ("mh_measure", "mh", nothing, (measure="RR",)), ("mh_formula", "mh", "~ x1", ()),
                            ("peto_level", "peto", nothing, (level=90,)), ("sel_type", "sel", nothing, (type="power",))]
        @testset "$key" begin
            got = quiet(() -> MF.update_rma(F[m], f; kw...))
            cmpfit(got, G["update"][key])
        end
    end
    @test has(errmsg(() -> MF.update_rma(F["matx"], "~ . + x2")), G["update"]["err_matx"])
    # every fit records its call (R: x$call), so update() works without fit_call()
    @test quiet(() -> MF.update_rma(quiet(() -> MF.rma_uni(D[:yi], D[:vi])); method="DL")).tau2 ==
          quiet(() -> MF.rma_uni(D[:yi], D[:vi]; method="DL")).tau2
    c = MF.update_rma(F["mod"], "~ . + g"; evaluate=false, method="DL")
    e = G["update"]["call_uni"]
    @test [p.first for p in c.args] == Symbol.(e["argnames"])
    @test c[:mods] == e["args"]["mods"] && c[:method] == "DL"
    c = MF.update_rma(F["null"], "~ x1"; evaluate=false)
    @test [p.first for p in c.args] == Symbol.(G["update"]["call_null"]["argnames"])
    @test c[:mods] == G["update"]["call_null"]["args"]["mods"]
end

@testset "simulate.rma" begin
    for (key, m, act, kw) in [("uni_1", "mod", "na.omit", (nsim=1, seed=1234)), ("uni_3", "mod", "na.omit", (nsim=3, seed=42)),
                              ("uni_exclude", "mod", "na.exclude", (nsim=2, seed=42)),
                              ("uni_round", "mod", "na.omit", (nsim=2.4, seed=42)),
                              ("uni_withvb", "mod", "na.omit", (nsim=2, seed=7, withvb=true)),
                              ("uni_olim", "mod", "na.omit", (nsim=4, seed=99, olim=[0.5, -0.2])),
                              ("null_2", "null", "na.omit", (nsim=2, seed=5)), ("ls_2", "ls", "na.omit", (nsim=2, seed=11)),
                              ("mv_2", "mv", "na.omit", (nsim=2, seed=3)),
                              ("mv_withvb", "mv", "na.omit", (nsim=2, seed=3, withvb=true)),
                              ("mv_exclude", "mv", "na.exclude", (nsim=1, seed=3))]
        @testset "$key" begin
            exp = G["simulate"][key]
            got = MF.simulate_rma(F[m]; na_action=act, kw...)
            @test got.colnames == (exp["colnames"] isa String ? [exp["colnames"]] : exp["colnames"])
            @test got.rownames == exp["rownames"]
            @test close_(got.values, matn(exp); tol=1e-7)
            @test got.seed == kw.seed
        end
    end
    for (key, m, kw) in [("err_mh", "mh", ()), ("err_peto", "peto", ()), ("err_sel", "sel", ()),
                         ("err_nsim", "mod", (nsim=0,)), ("err_olim", "mod", (olim=[1.0],)), ("err_naact", "mod", (na_action="na.foo",))]
        @test has(errmsg(() -> MF.simulate_rma(F[m]; seed=1, kw...)), G["simulate"][key]["error"])
    end
    MF.RRngCore.set_seed(2024); a1 = MF.RRngCore.unif_rand(); MF.simulate_rma(F["mod"]; seed=9); a2 = MF.RRngCore.unif_rand()
    MF.RRngCore.set_seed(2024); @test [a1, a2] == [MF.RRngCore.unif_rand(), MF.RRngCore.unif_rand()]
    MF.RRngCore.set_seed(77); g1 = MF.simulate_rma(F["mod"]; nsim=2)
    @test g1.values == MF.simulate_rma(F["mod"]; nsim=2, seed=77).values
    @test close_(F["mod"].X * F["mod"].beta, vecn(G["simulate"]["inputs"]["uni_pred"]))
end
