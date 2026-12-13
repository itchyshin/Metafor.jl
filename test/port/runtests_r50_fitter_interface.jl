# SPDX-License-Identifier: GPL-2.0-only
# R 5.3-4 cross-check: the fitter interface (lane Jl-C of planning/overnight/ROSE-GAPS.md), through the user path:
# columns named by Symbols with `data` (IF-02, IF-17), an escalc() result as `data` (DS-7), a formula in `yi` (IF-12),
# the method fallback list (JL-method-fallback-list-dropped), pmatch of control names (JL-control-no-pmatch),
# the rma.ls control set and alpha bounds (BOTH-rma.ls-alpha-bounds-ignored, JL-rma.ls-tau2max-wall), rma.mv
# subset / slab / tdist (JL-rma_mv-subset-not-ported, IF-05, JL-rma_mv-tdist-kw), vcalc(cluster = ...) and its
# printed matrix (IF-06, PS-21), a 'vi' matrix (EWM-15), na.action = "na.fail" (IF-15), the subset translation error
# (IF-18), and the optimizer stand-in warnings (BOTH-rma_mv-optimizer-control-discarded, BOTH-optimizer-choice-stand-ins).
# Oracle: test/port/oracle_r50/fitter_interface_r534.json (generator make_fitter_interface_r534.R; simulated data only).
# Printed output is compared character for character (trailing newlines removed). Numeric tolerances: rtol 1e-8 for
# closed-form or Fisher-scoring quantities; optimizer-based fits (R: nlminb; here BFGS) use the tolerances stated at
# each test, with the log-likelihood required to be at least R's.
# Run: julia --project=test/port test/port/runtests_r50_fitter_interface.jl   (from the repository root)
using Test, Logging, Printf
push!(LOAD_PATH, @__DIR__)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor

const O = JSON.parsefile(joinpath(@__DIR__, "oracle_r50", "fitter_interface_r534.json"))
const RD = O["data"]
col(k) = [r[k] for r in RD]
const D = (author=String.(col("author")), x=Float64.(col("x")), grp=Int.(col("grp")), esid=Int.(col("esid")),
           ai=Int.(col("ai")), bi=Int.(col("bi")), ci=Int.(col("ci")), di=Int.(col("di")))
quiet(f) = with_logger(f, NullLogger())
txt(x) = rstrip(sprint(show, MIME"text/plain"(), x), '\n')
rtxt(key) = rstrip(O[key], '\n')
errmsg(f) = try quiet(f); nothing catch e; e isa Union{ErrorException,ArgumentError} ? e.msg : sprint(showerror, e) end
fv(x) = x isa AbstractVector ? Float64.(x) : [Float64(x)]

const DAT = MP.escalc("RR"; ai=:ai, bi=:bi, ci=:ci, di=:di, data=D, slab=:author)

@testset "fitter interface (R 5.3-4)" begin

@testset "columns named in data (IF-02, DS-7, IF-12, IF-17)" begin
    @test txt(MP.rma(:yi, :vi; mods="~ x", data=DAT)) == rtxt("print_cols")
    @test txt(MP.rma("yi ~ x", :vi; data=DAT)) == rtxt("print_formula")          # R: rma(yi ~ x, vi, data = dat)
    @test txt(MP.rma(DAT)) == rtxt("print_escalc")                               # R: rma(dat)
    @test txt(MP.rma(measure="RR", ai=:ai, bi=:bi, ci=:ci, di=:di, data=D)) == rtxt("print_raw")
    # the slab of the escalc() result is carried into the fit (R: attr(yi, "slab"))
    @test String.(MP.rstandard(MP.rma(:yi, :vi; data=DAT))["slab"]) == String.(O["rstandard_slab"])
    # a String names a column when data are given; a missing column gives R's message
    @test txt(MP.rma("yi", "vi"; mods="~ x", data=DAT)) == rtxt("print_cols")
    @test errmsg(() -> MP.rma(:yy, :vi; data=DAT)) == "Cannot find the object/variable ('yy') specified for the 'yi' argument."
end

@testset "method fallback list (JL-method-fallback-list-dropped)" begin
    @test txt(MP.rma(:yi, :vi; data=DAT, method=["SJIT", "DL"], control=(maxiter=1,))) == rtxt("print_fallback")
    @test errmsg(() -> MP.rma(:yi, :vi; data=DAT, method=["SJIT", "SJIT"], control=(maxiter=1,))) == O["err_fallback_last"]
end

@testset "control names by partial matching (JL-control-no-pmatch)" begin
    @test errmsg(() -> MP.rma(:yi, :vi; data=DAT, method="PM", control=(tau2_ma=1e-6,))) == O["err_pmatch"]
    @test txt(MP.rma(:yi, :vi; data=DAT, method="PM", control=Dict("tau2.mi" => 0.01))) == rtxt("print_pmatch_init")
    # R 5.3-4 drops an unknown name silently (J24: the port no longer reports it either)
    @test_logs MP.rma(:yi, :vi; data=DAT, control=(tau2_xyz=1,))
end

@testset "rma.ls control set and alpha bounds (BOTH-rma.ls-alpha-bounds-ignored, JL-rma.ls-tau2max-wall)" begin
    near(got, want, rt) = isapprox(fv(got), fv(want); rtol=rt, atol=0)
    # bounds that bind: alpha[2] at its upper bound 0.03, and R's warning
    w = O["ls_bounds"]
    r = @test_logs (:warn, w["warnings"]) MP.rma(:yi, :vi; mods="~ x", scale="~ x", data=DAT,
                                                  control=(alpha_min=[-5, -0.03], alpha_max=[5, 0.03]))
    c = MP.coef(r)
    # measured gaps: alpha 1.2e-8, beta 2e-8 (R's nlminb stops 5e-9 short of the bound on the logit scale)
    @test near(c.alpha, w["alpha"], 1e-6) && near(c.beta, w["beta"], 1e-6)
    @test MP.logLik(r) >= w["ll"] - 1e-9
    @test c.alpha[2] <= 0.03
    # bounds that do not bind give the unconstrained optimum (rescaling of Z is then off, as in R)
    w = O["ls_wide"]
    r = quiet(() -> MP.rma(:yi, :vi; mods="~ x", scale="~ x", data=DAT, control=(alpha_min=[-10, -1], alpha_max=[10, 1])))
    c = MP.coef(r)
    @test near(c.alpha, w["alpha"], 1e-5) && near(c.beta, w["beta"], 1e-6)   # likelihood flat in alpha: see runtests_s2.jl
    @test MP.logLik(r) >= w["ll"] - 1e-9
    w = O["ls_default"]
    r = quiet(() -> MP.rma(:yi, :vi; mods="~ x", scale="~ x", data=DAT))
    @test near(MP.coef(r).alpha, w["alpha"], 1e-5) && MP.logLik(r) >= w["ll"] - 1e-9
    @test MP._fullcontrol(r)[:tau2_max] == Inf           # R: rma.ls uses tau2.max = Inf, not the rma.uni wall (internal control; r.control is the user's list, as in R)
    @test isempty(r.control)                             # R: res$control is the list the user supplied (list() here)
    @test errmsg(() -> MP.rma(:yi, :vi; mods="~ x", scale="~ x", data=DAT, control=(alpha_min=[-5, -0.02],))) == O["err_ls_onebound"]
end

@testset "rma.mv: subset, slab, tdist, formula yi (JL-rma_mv-subset-not-ported, IF-05, JL-rma_mv-tdist-kw)" begin
    w = O["mv_subset"]
    r = quiet(() -> MP.rma_mv(:yi, :vi; random="~ 1 | grp", data=DAT, subset=D.x .> 20, slab=:author, tdist=true))
    @test r.k == w["k"] && r.test == w["test"]
    @test r.slab == String.(w["slab"]) && r.ids == Int.(w["ids"])
    # single variance component, REML (R: nlminb; here BFGS + Newton): measured gaps below 1e-7
    @test isapprox(fv(MP.coef(r)), fv(w["beta"]); rtol=1e-6) && isapprox(r.se, fv(w["se"]); rtol=1e-6)
    @test isapprox(r.sigma2, fv(w["sigma2"]); rtol=1e-6) && MP.logLik(r) >= w["ll"] - 1e-9
    w = O["mv_formula"]
    r = quiet(() -> MP.rma_mv("yi ~ x", :vi; random="~ 1 | grp", data=DAT))
    @test isapprox(fv(MP.coef(r)), fv(w["beta"]); rtol=1e-6) && isapprox(r.se, fv(w["se"]); rtol=1e-6)
    @test isapprox(r.sigma2, fv(w["sigma2"]); rtol=1e-5)
    # a subset written the R way gets a message that names the Julia form (IF-18)
    @test occursin("dat.alloc .== \"random\"", errmsg(() -> MP.rma_mv(:yi, :vi; data=DAT, subset="x > 20")))
    @test occursin("dat.alloc .== \"random\"", errmsg(() -> MP.rma(:yi, :vi; data=DAT, subset="x > 20")))
end

@testset "vcalc(cluster = ...) (IF-06, PS-21 keyword part)" begin
    V = MP.vcalc(:vi; cluster=:grp, obs=:esid, data=DAT, rho=0.5)
    @test V == MP.vcalc(DAT.vi, D.grp; obs=D.esid, rho=0.5)       # by position, as before
    # the values R prints (print.vcovmat: 4 decimals, zeros shown as '.'); header lines start with a blank
    rv = Dict{Tuple{Int,Int},String}(); cols = Int[]
    for l in split(rtxt("print_vcalc"), '\n')
        isempty(strip(l)) && continue
        t = split(l)
        startswith(l, ' ') ? (cols = parse.(Int, t)) : (for (j, v) in zip(cols, t[2:end]); rv[(parse(Int, t[1]), j)] = v; end)
    end
    @test length(rv) == 144
    @test all(((i, j),) -> (t = rv[(i, j)]; t == "." ? V[i, j] == 0 : t == @sprintf("%.4f", V[i, j])), keys(rv))
    @test errmsg(() -> MP.vcalc(:vi, :grp; cluster=:grp, data=DAT)) == "Specify 'cluster' either by position or by name, not both."
end

@testset "a 'vi' matrix uses its diagonal (EWM-15)" begin
    V = MP.vcalc(:vi; cluster=:grp, obs=:esid, data=DAT, rho=0.5)
    r = @test_logs (:warn, O["vi_matrix_warnings"]) MP.rma(Float64.(DAT.yi), V)
    @test txt(r) == rtxt("print_vi_matrix")
end

@testset "na_action = \"na.fail\" (IF-15)" begin
    yi = Float64.(DAT.yi); yi[3] = NaN
    d2 = (yi=yi, vi=Float64.(DAT.vi), grp=D.grp)
    @test errmsg(() -> MP.rma(:yi, :vi; data=d2, na_action="na.fail")) == O["err_nafail_uni"]
    @test errmsg(() -> MP.rma_mv(:yi, :vi; random="~ 1 | grp", data=d2, na_action="na.fail")) == O["err_nafail_mv"]
    @test quiet(() -> MP.rma(:yi, :vi; data=d2)).k == 11      # default na.omit unchanged
end

@testset "rma.glmm with columns named in data" begin
    w = O["glmm_ee"]
    g = quiet(() -> MP.rma_glmm(measure="OR", ai=:ai, bi=:bi, ci=:ci, di=:di, data=D, model="UM.FS", method="EE"))
    @test isapprox(fv(MP.coef(g)), fv(w["beta"]); rtol=1e-6) && isapprox(fv(g.se), fv(w["se"]); rtol=1e-6)
end

@testset "verbose = true prints R's iteration trace (EWM-01)" begin
    function captured(f)
        mktemp() do path, io
            redirect_stdout(io) do
                quiet(f)
            end
            close(io)
            return rstrip(read(path, String), '\n')
        end
    end
    @test captured(() -> MP.rma(:yi, :vi; mods="~ x", data=DAT, verbose=true)) == rtxt("verbose_reml")
    @test captured(() -> MP.rma(:yi, :vi; data=DAT, method="DLIT", verbose=true)) == rtxt("verbose_dlit")
    @test captured(() -> MP.rma(:yi, :vi; data=DAT, method="SJIT", verbose=true)) == rtxt("verbose_sjit")
    @test captured(() -> MP.rma(:yi, :vi; data=DAT, method="ML", control=(verbose=true,))) == rtxt("verbose_ctrl")
    @test captured(() -> MP.rma(:yi, :vi; data=DAT)) == ""
end

@testset "optimizer stand-ins say so (BOTH-rma_mv-optimizer-control-discarded, BOTH-optimizer-choice-stand-ins)" begin
    f() = MP.rma_mv(:yi, :vi; random="~ 1 | grp", data=DAT, control=(optimizer="bobyqa", rel_tol=1e-10))
    @test_logs (:warn, r"Optimizer 'bobyqa' is not available") (:warn, "Optimizer control argument(s) ignored by the stand-in optimizer: rel.tol.") match_mode=:any f()
end

end
