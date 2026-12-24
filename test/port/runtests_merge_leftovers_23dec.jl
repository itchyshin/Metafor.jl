# SPDX-License-Identifier: GPL-2.0-only
# Points left open when the repairs of chained calls were merged. Expected values and messages: live R 4.6.0 with metafor
# 5.3-4 (and clubSandwich) on macOS arm64, 23 December 2026.
using Test, Logging, DataFrames
isdefined(Main, :Metafor) || @eval using Metafor
using Metafor

const MX = Metafor
quiet(f) = with_logger(f, NullLogger())
msg(f) = try
    quiet(f); ""
catch e
    sprint(showerror, e)
end
txt(x) = sprint(show, MIME"text/plain"(), x)

const B = MX.load_dataset("dat.bcg")
const E = MX.escalc("RR"; ai=:tpos, bi=:tneg, ci=:cpos, di=:cneg, data=B, slab=:author)
const F = MX.rma(:yi, :vi; data=E)

@testset "nrow and ncol are the functions of DataFrames" begin
    @test MX.nrow === DataFrames.nrow && MX.ncol === DataFrames.ncol
    @test (DataFrames.nrow(E), DataFrames.ncol(E)) == (13, 11)
end

@testset "spatial structure with station names" begin
    st = ["oslo", "bern", "lima", "cairo", "perth", "quito"]
    d = (st=repeat(st, 3), trial=repeat(1:3, inner=6),
         yi=[-0.036, 0.854, -0.202, 0.328, 0.985, 0.059, 0.111, 0.046, 0.186, 0.355, 0.791, -0.021, -0.132, 0.237, -0.129, 0.244, 0.061, -0.574],
         vi=[0.068, 0.068, 0.052, 0.052, 0.085, 0.039, 0.086, 0.063, 0.094, 0.064, 0.081, 0.025, 0.083, 0.071, 0.051, 0.065, 0.094, 0.098])
    xy = [0 0; 1 2; 3 1; 4 5; 6 3; 7 6]
    D = [sqrt(sum(abs2, xy[i, :] - xy[j, :])) for i in 1:6, j in 1:6]
    fit(; kw...) = MX.rma_mv(:yi, :vi; random="~ st | trial", data=d, struct_="SPEXP", kw...)
    res(r) = Float64[vcat(r.beta, r.se, r.tau2, r.rho);]
    want = [0.1673165353, 0.08520060069, 0.06494454345, 0.1038233273]
    @test res(fit(dist=(st, D))) ≈ want rtol = 1e-6
    I_ = [3, 1, 2, 6, 5, 4]                                     # the rows of the matrix in another order
    @test res(fit(dist=(st[I_], D[I_, I_]))) ≈ want rtol = 1e-6
    @test res(fit()) ≈ [0.1650081586, 0.09791364594, 0.0685116667, 0.6459116367] rtol = 1e-6
    @test res(fit(dist="manhattan")) ≈ [0.1650081587, 0.09791364594, 0.06851166671, 0.9134569964] rtol = 1e-6
    for bad in ((st[1:5], D[1:5, 1:5]), D)
        @test occursin("There are levels in 'st' for which there are no matching rows/columns in the corresponding 'dist' matrix.", msg(() -> fit(dist=bad)))
    end
end

@testset "selmodel(prec=) reads the sample sizes of the fit" begin
    for (pr, ty, want) in (("ninv", "negexp", [-0.711231865290039, 0.185999515312105, 0.000961879643054, 0.280029675618807]),
                           ("ninv", "halfnorm", [-0.711185503528093, 0.186823425746374, 0.000750727567976, 0.280016589409506]),
                           ("sqrtninv", "negexp", [-0.711211665787257, 0.203481706056252, 0.000875165574423, 0.280008512826667]),
                           ("sqrtninv", "halfnorm", [-0.711184052866992, 0.204567435817371, 0.000573950277819, 0.280028442875827]))
        s = quiet(() -> MX.selmodel(F; type=ty, prec=pr))
        @test [s.beta[1], s.se[1], s.delta[1], s.tau2] ≈ want rtol = Sys.isapple() ? 1e-4 : 1e-3     # numerical Hessian: se differs 6e-4 on x86-64 Linux
    end
end

@testset "ni and slab stay when values are edited" begin
    at = MX.EscalcMethods.attributes
    d = copy(E); y = d.yi; y[2] = 5.0; d.yi = y
    @test haskey(at(d.yi), "ni") && haskey(at(d.yi), "slab") && d.yi[2] == 5.0
    d.yi .*= 2
    @test haskey(at(d.yi), "slab")
    for reorder! in (sort!, reverse!)
        z = copy(E).yi; reorder!(z)
        @test !haskey(at(z), "ni") && !haskey(at(z), "slab")
    end
end

@testset "refusals" begin
    @test occursin("Function does not have a 'subset' argument.", msg(() -> MX.forest(F; subset=1:3, draw=false)))
    g = MX.rma(E.yi, E.vi; mods=(ablat=B.ablat,))
    @test occursin("Argument 'newmods' should only contain numeric variables.", msg(() -> MX.predict(g; newmods="a")))
    @test occursin("Argument 'newmods' should only contain numeric variables.", msg(() -> MX.predict(g; newmods=fill("a", 1, 1))))
    @test occursin("Argument 'newmods' should be a vector or matrix, but is of class 'list'.", msg(() -> MX.predict(g; newmods=(1, 2))))
    mv = MX.rma_mv(E.yi, E.vi; random="~ 1 | trial", data=B)
    @test occursin("Method not available for objects of class \"robust.rma\".", msg(() -> MX.qqnorm(MX.robust(mv; cluster=B.alloc))))
    @test occursin("Method not available for objects of class \"rma.mv\".", msg(() -> MX.qqnorm(mv)))
end

@testset "printed digits" begin
    h = MX.rma(E.yi, E.vi; mods=(ablat=B.ablat,), digits=(est=2, se=3, test=1))
    MX.set_seed(1)
    x = quiet(() -> MX.permutest(h; exact=false, iter=200, progbar=false))
    out = MX.rtext_permutest(x)
    @test occursin("QM(df = 1) = 16.4, p-val = 0.0100", out)
    @test occursin("intrcpt      0.25  0.249   1.0  0.6900   -0.2368   0.7397", out)
    two = MX.rtext_permutest(x; digits=(2, 3))                 # R: c(2,3) acts as 2; p = 0.01 is not below .01
    @test occursin("QM(df = 1) = 16.36, p-val = 0.01\n", two)
    @test occursin("ablat       -0.03  0.01  -4.04  0.01   -0.04  -0.01  **", two)
    r = MX.regtest(MX.rma([.1, .2, .3, .3, .2, .1], fill(.02, 6)); model="lm", ret_fit=true, predictor="ni", ni=1:6 |> collect)
    @test occursin("F-statistic:    12 on 2 and 4 DF,  p-value: 0.02041", txt(r))
    c = MX.cumul(F; order=[1 / 7, 1e6 + 1 / 3, pi, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13], collapse=true)
    @test c["slab"][[1, 2, 13]] == ["0.142857142857143", "3.14159265358979", "1000000.33333333"]
    s = summary(F)
    @test txt(summary(s)) == txt(s)
    @test txt(summary(summary(F; digits=2))) == txt(summary(F; digits=2))
end

@testset "logLik() has df, nobs and nall" begin
    l = MX.logLik(F)
    @test Float64(l) ≈ -12.20237 atol = 1e-5
    @test (l.df, l.nall, l.nobs) == (2, 13, 12)
    @test MX.nobs(l) == 12
    @test l + 1 ≈ -11.20237 atol = 1e-5
    @test txt(l) == "'log Lik.' -12.20237 (df=2)"
    for (fit, val, rest) in ((MX.rma(E.yi, E.vi; mods=(ablat=B.ablat,), method="ML"), -7.685666, (3, 13, 13)),
                             (MX.rma_mh(ai=B.tpos, bi=B.tneg, ci=B.cpos, di=B.cneg, measure="OR"), -76.41781, (1, 13, 13)),
                             (MX.rma_peto(ai=B.tpos, bi=B.tneg, ci=B.cpos, di=B.cneg), -77.43692, (1, 13, 13)),
                             (MX.rma_glmm(measure="OR", ai=B.tpos, bi=B.tneg, ci=B.cpos, di=B.cneg), -70.96763, (15, 26, 26)))
        w = MX.logLik(fit)
        @test Float64(w) ≈ val atol = 1e-4
        @test (w.df, w.nall, w.nobs) == rest
    end
end

@testset "results do not share arrays with the fit" begin
    f = MX.rma(E.yi, E.vi; mods=(ablat=B.ablat,))
    before = (copy(f.beta), copy(f.vb), copy(f.coefnames), copy(f.fit_stats.ML), copy(f.btt))
    MX.vcov(f)[1, 1] = -1
    MX.confint(f; fixed=true).fixed_names[1] = "changed"
    MX.fitstats(f).ML[1] = -1
    MX.anova(f).btt[1] = 99
    p = quiet(() -> MX.permutest(f; iter=20, progbar=false))
    p.beta[1] = -1; p.btt[1] = 99
    s = quiet(() -> MX.selmodel(MX.rma(E.yi, E.vi; mods=(ablat=B.ablat,), method="ML"); type="halfnorm"))
    @test (f.beta, f.vb, f.coefnames, f.fit_stats.ML, f.btt) == before
    ls = MX.rma(E.yi, E.vi; mods=(ablat=B.ablat,), scale=hcat(ones(13), B.ablat))
    lsb = (copy(ls.beta), copy(ls.alpha), copy(ls.coefnames))
    q = quiet(() -> MX.permutest(ls; iter=20, progbar=false))
    q["beta"][1] = -1; q["alpha"][1] = -1; q["coefnames"][1] = "changed"
    @test (ls.beta, ls.alpha, ls.coefnames) == lsb
    ml = MX.rma(E.yi, E.vi; method="ML")
    t = quiet(() -> MX.selmodel(ml; type="halfnorm"))
    t.yi[1] = 99; t.X[1] = 99; t.coefnames[1] = "changed"
    @test ml.yi[1] < 1 && ml.X[1] == 1 && ml.coefnames[1] == "intrcpt"
    mv = MX.rma_mv(E.yi, E.vi; random="~ 1 | trial", data=B)
    r = MX.robust(mv; cluster=B.alloc)
    r.yi[1] = 99; r.M[1, 1] = 99; r.s_levels[1][1] = "changed"
    @test mv.yi[1] < 1 && mv.M[1, 1] < 1 && mv.s_levels[1][1] != "changed"
    at = MX.EscalcMethods.attributes
    for g in (MX.escalc("GEN"; yi=:yi, vi=:vi, data=E), MX.cbind(E; z=collect(1:13)), MX.rbind(E, E), copy(E))
        for n in MX.EscalcMethods.names(MX.EscalcMethods._ef(g))
            c = getproperty(g, Symbol(n))
            c isa MX.EscalcMethods.ECol || continue
            a = at(c)
            haskey(a, "ni") && (a["ni"][1] = -7)
            haskey(a, "slab") && (a["slab"][1] = "changed")
        end
        @test at(E.yi)["ni"][1] == 262 && at(E.yi)["slab"][1] == "Aronson"
    end
end
