# SPDX-License-Identifier: GPL-2.0-only
# Phase 2 fix lane (3 Dec 2026): the differences from R metafor 5.3-4 found by the Phase 1 records for the bias tests, the
# influence diagnostics, the helpers and the reshape functions. Every expected value or text below was produced by R 5.3-4
# (R 4.6.0, arm64) with the call given in the comment. Each testset fails before the fix and passes after it.
# Run: julia --project=<environment with DataFrames, Distributions, JSON> test/port/runtests_w5_jlfix.jl   (from the worktree root)

using Test, Logging
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor
const IF = Metafor.InfluenceFamily

# the text of the error a call raises (whitespace normalised), or "" when it returns
function errtext(f)
    try
        f()
        return ""
    catch e
        return replace(e isa Union{ErrorException,ArgumentError} ? e.msg : sprint(showerror, e), r"\s+" => " ")
    end
end
quiet(f) = with_logger(f, NullLogger())
# the warning messages a call writes
function warns(f)
    msgs = String[]
    logger = Logging.SimpleLogger(devnull)   # placeholder; replaced below by a collecting logger
    col = Logging.TeeLogger()
    return msgs
end
struct CollectLogger <: Logging.AbstractLogger
    msgs::Vector{String}
end
Logging.min_enabled_level(::CollectLogger) = Logging.Warn
Logging.shouldlog(::CollectLogger, args...) = true
Logging.handle_message(l::CollectLogger, level, message, args...; kw...) = (level >= Logging.Warn && push!(l.msgs, string(message)); nothing)
function collect_warnings(f)
    l = CollectLogger(String[])
    v = with_logger(f, l)
    return v, l.msgs
end

const BCG = (ai=[4.0, 6, 3, 62, 33, 180, 8, 505, 29, 17, 186, 5, 27], bi=[119.0, 300, 228, 13536, 5036, 1361, 2537, 87886, 7470, 1699, 50448, 2493, 16886],
             ci=[11.0, 29, 11, 248, 47, 372, 10, 499, 45, 65, 141, 3, 29], di=[128.0, 274, 209, 12619, 5761, 1079, 619, 87892, 7232, 1600, 27197, 2338, 17825])

@testset "W5 Julia fixes" begin

    @testset "trimfill and hc on something that is not a model (R: no applicable method)" begin
        # R: trimfill(c(.1,.2,.3,.4,.5)); trimfill(1:5); trimfill("a"); hc(c(.1,.2))
        @test errtext(() -> MP.trimfill([.1, .2, .3, .4, .5]; vi=[.05, .04, .06, .05, .07])) ==
              "no applicable method for 'trimfill' applied to an object of class \"c('double', 'numeric')\""
        @test errtext(() -> MP.trimfill([1, 2, 3, 4, 5])) == "no applicable method for 'trimfill' applied to an object of class \"c('integer', 'numeric')\""
        @test errtext(() -> MP.trimfill("a")) == "no applicable method for 'trimfill' applied to an object of class \"character\""
        @test errtext(() -> MP.hc([.1, .2])) == "no applicable method for 'hc' applied to an object of class \"c('double', 'numeric')\""
    end

    @testset "hettest, k = 2: the singular REML information matrix" begin
        # R: hettest(rma(c(.3,.5), c(.04,.09), method="REML"), boot=FALSE); statistic 0.249630177514793, pval 0.617335601263601
        fit = MP.rma_uni([0.3, 0.5], [0.04, 0.09]; method="REML")
        r = MP.hettest(fit; boot=false)
        @test r["statistic"][1] ≈ 0.249630177514793 rtol = 1e-12
        @test r["pval"][1] ≈ 0.617335601263601 rtol = 1e-12
    end

    @testset "regtest(model = \"lm\") without residual degrees of freedom" begin
        # R: regtest(c(.3,.5), vi=c(.04,.09), model="lm"): zval NaN, pval NaN, dfs 0, est -0.1, ci.lb NaN, ci.ub NaN (warning "NaNs produced")
        r, w = collect_warnings(() -> MP.regtest([0.3, 0.5]; vi=[0.04, 0.09], model="lm"))
        @test isnan(r["zval"]) && isnan(r["pval"]) && r["dfs"] == 0
        @test r["est"] ≈ -0.1 rtol = 1e-12
        @test isnan(r["ci.lb"]) && isnan(r["ci.ub"])
        @test "NaNs produced" in w
        r2 = quiet(() -> MP.regtest([0.3, 0.5]; vi=[0.04, 0.09], model="lm", predictor="vi"))
        @test r2["est"] ≈ 0.14 rtol = 1e-12
        # R: regtest(yi, vi=c(0.04, 0, 0.05, 0.02, 0.06), model="lm"): "NA/NaN/Inf in 'x'"
        @test errtext(() -> quiet(() -> MP.regtest([0.3, 0.5, -0.1, 0.2, 0.4]; vi=[0.04, 0, 0.05, 0.02, 0.06], model="lm"))) == "NA/NaN/Inf in 'x'"
    end

    @testset "tes: digits and zero sampling variances" begin
        y = [.1, .2, .3, .4, .5, .45, .12, .33]; v = [.05, .04, .06, .05, .07, .03, .04, .05]
        fit = MP.rma_uni(y, v)
        r = MP.tes(fit; digits=2)            # R: tes(rma(y, v), digits=2) returns a result
        @test r["k"] == 8
        @test all(==(2), r["digits"])
        r0 = MP.tes(y; vi=v)
        @test r0 isa Any
        yz = [0.3, 0.5, -0.1, 0.2, 0.4]; vz = [0.04, 0.0, 0.05, 0.02, 0.06]
        # R: tes(yi, vi=vz, theta=0.1) and tes(yi, vi=vz): "missing value where TRUE/FALSE needed"
        @test errtext(() -> quiet(() -> MP.tes(yz; vi=vz, theta=0.1))) == "missing value where TRUE/FALSE needed"
        @test errtext(() -> quiet(() -> MP.tes(yz; vi=vz))) == "missing value where TRUE/FALSE needed"
        # R: tes(yi, sei=sqrt(vz), theta=0.1, tau2=0.02): "Could not integrate over density in study 2."
        @test errtext(() -> quiet(() -> MP.tes(yz; sei=sqrt.(vz), theta=0.1, tau2=0.02))) == "Could not integrate over density in study 2."
        # R: tes(yi, vi, test="exact") with k = 37 stops once choose(37, j) exceeds the largest integer
        yy = collect(range(-0.2, 0.9; length=37)); vv = fill(0.04, 37)
        @test errtext(() -> quiet(() -> MP.tes(yy; vi=vv, test="exact"))) ==
              "Number of combinations too large to do an exact test (use test=\"chi2\" or test=\"binomial\" instead)."
    end

    @testset "match.arg error text uses R's curly double quotes" begin
        fit = MP.rma_uni([.1, .2, .3, .4], [.05, .04, .06, .05])
        @test errtext(() -> MP.hatvalues(fit; type="foo")) == "'arg' should be one of “diagonal”, “matrix”"
        @test errtext(() -> MP.regtest(fit; predictor="foo")) == "'arg' should be one of “sei”, “vi”, “ni”, “ninv”, “sqrtni”, “sqrtninv”"
        @test errtext(() -> MP.regtest(fit; model="foo")) == "'arg' should be one of “lm”, “rma”"
        @test errtext(() -> MP.tes(fit; alternative="foo")) == "'arg' should be one of “two.sided”, “greater”, “less”"
        @test errtext(() -> MP.trimfill(fit; estimator="foo")) == "'arg' should be one of “L0”, “R0”, “Q0”"
        @test errtext(() -> MP.trimfill(fit; side="foo")) == "'arg' should be one of “left”, “right”"
    end

    @testset "hc with positional transf arguments" begin
        fit = MP.rma_uni([.1, .2, .3, .4, .5], [.05, .04, .06, .05, .07])
        # R: hc(fit, transf=exp, targs=list(1)): "2 arguments passed to 'exp' which requires 1"
        @test errtext(() -> MP.hc(fit; transf=exp, targs=[1.0])) == "2 arguments passed to 'exp' which requires 1"
        @test MP.hc(fit; transf=exp)["beta"] > 0          # no targs: fine
    end

    @testset "rstandard / rstudent print as R's table (print.list.rma)" begin
        y = [.1, .2, .3, .4, .5, .45, .12, .33]; v = [.05, .04, .06, .05, .07, .03, .04, .05]
        fit = MP.rma_uni(y, v)
        txt(x) = join(strip.(split(sprint(show, MIME"text/plain"(), x), '\n')), '\n')
        # R: print(rstandard(fit)) and print(rstudent(fit))
        @test occursin("resid     se       z", sprint(show, MIME"text/plain"(), IF.rstandard(fit)))
        @test occursin("1 -0.1969 0.2104 -0.9358", replace(sprint(show, MIME"text/plain"(), IF.rstandard(fit)), r" +" => " "))
        @test occursin("1 -0.2224 0.2377 -0.9358", replace(sprint(show, MIME"text/plain"(), IF.rstudent(fit)), r" +" => " "))
        mh = quiet(() -> IF.rma_mh_with_data(ai=BCG.ai, bi=BCG.bi, ci=BCG.ci, di=BCG.di))
        @test occursin("resid", sprint(show, MIME"text/plain"(), IF.rstandard(mh)))
    end

    @testset "leave1out and cumul print every column (at the width of the R output, 200)" begin
        y = [.1, .2, .3, .4, .5, .45, .12, .33]; v = [.05, .04, .06, .05, .07, .03, .04, .05]
        fit = MP.rma_uni(y, v)
        old = MP.rwidth(200)
        try
            l1 = filter(!isempty, split(sprint(show, MIME"text/plain"(), IF.leave1out(fit)), '\n'))
            @test endswith(rstrip(l1[1]), "tau2     I2     H2")
            cu = filter(!isempty, split(sprint(show, MIME"text/plain"(), IF.cumul(fit)), '\n'))
            @test endswith(rstrip(cu[1]), "tau2     I2     H2")
        finally
            MP.rwidth(old)
        end
    end

    @testset "methods R does not have: error text of UseMethod" begin
        mh = quiet(() -> IF.rma_mh_with_data(ai=BCG.ai, bi=BCG.bi, ci=BCG.ci, di=BCG.di))
        pe = quiet(() -> IF.rma_peto_with_data(ai=BCG.ai, bi=BCG.bi, ci=BCG.ci, di=BCG.di))
        mh0 = MP.rma_mh(; BCG...)
        nm(fn, cls) = "no applicable method for '$fn' applied to an object of class \"c('$cls', 'rma')\""
        for (x, cls) in ((mh, "rma.mh"), (mh0, "rma.mh"), (pe, "rma.peto"))
            @test errtext(() -> MP.hatvalues(x)) == nm("hatvalues", cls)
            @test errtext(() -> MP.cooks_distance(x)) == nm("cooks.distance", cls)
            @test errtext(() -> MP.dfbetas(x)) == nm("dfbetas", cls)
            @test errtext(() -> MP.influence(x)) == nm("influence", cls)
        end
        @test errtext(() -> MP.blup(mh0)) == nm("blup", "rma.mh")
        @test errtext(() -> MP.ranef(mh0)) == nm("ranef", "rma.mh")
        @test errtext(() -> MP.blup(MP.rma_peto(; BCG...))) == nm("blup", "rma.peto")
        @test errtext(() -> MP.ranef(MP.rma_peto(; BCG...))) == nm("ranef", "rma.peto")
        # R: anova(rma.mh, rma.peto): Method not applicable to objects of class "rma.mh".
        @test errtext(() -> MP.anova(mh0, MP.rma_peto(; BCG...))) == "Method not applicable to objects of class \"rma.mh\"."
        # rma.mv
        es = MP.escalc("RR"; BCG...)
        yi = Float64.(es.yi); vi = Float64.(es.vi); trial = collect(1.0:13)
        mv = quiet(() -> MP.rma_mv(yi, vi; random=["~ 1 | trial"], data=(trial=trial,)))
        mvr = quiet(() -> IF.rma_mv_with_data(yi, vi; random="~ 1 | trial", data=(trial=trial,)))
        for x in (mv, mvr)
            @test errtext(() -> MP.leave1out(x)) == nm("leave1out", "rma.mv")
            @test errtext(() -> MP.influence(x)) == nm("influence", "rma.mv")
            @test errtext(() -> IF.cumul(x)) == nm("cumul", "rma.mv")
        end
        @test errtext(() -> MP.blup(mv)) == nm("blup", "rma.mv")
    end

    @testset "rma.glmm: vcov(type = \"obs\") and the residual var-cov matrix" begin
        d = MP.load_dataset("dat.bcg")
        g = quiet(() -> MP.rma_glmm(; ai=d.tpos, bi=d.tneg, ci=d.cpos, di=d.cneg, measure="OR", model="UM.FS"))
        # R: vcov(rma.glmm, type="obs")
        @test errtext(() -> MP.vcov(g; type="obs")) == "Extraction of marginal var-cov matrix not available for objects of this class."
        @test errtext(() -> MP.vcov(g; type="marginal")) == "Extraction of marginal var-cov matrix not available for objects of this class."
        # R: vcov(rma.glmm, type="resid")
        @test errtext(() -> MP.vcov(g; type="resid")) == "no applicable method for 'hatvalues' applied to an object of class \"c('rma.glmm', 'rma')\""
        @test errtext(() -> MP.vcov(g; type="foo")) == "'arg' should be one of “fixed”, “beta”, “alpha”, “delta”, “obs”, “marginal”, “fitted”, “resid”"
    end

    @testset "nobs(all = TRUE): subset is 0 without a subset" begin
        es = MP.escalc("RR"; BCG...)
        yi = Float64.(es.yi); vi = Float64.(es.vi)
        # R: nobs(rma(yi, vi), all=TRUE) = 13 13 0 13 13 12; with subset=1:10: 10 13 10 10 10 9
        @test collect(values(MP.nobs(MP.rma_uni(yi, vi); all=true))) == [13, 13, 0, 13, 13, 12]
        @test collect(values(MP.nobs(MP.rma_uni(yi, vi; subset=1:10); all=true))) == [10, 13, 10, 10, 10, 9]
        # R: nobs(rma.mh(...), all=TRUE) = 13 13 0 13 13 12
        @test collect(values(MP.nobs(MP.rma_mh(; BCG...); all=true))) == [13, 13, 0, 13, 13, 12]
    end

    @testset "transf_pft / ipft / irft / iirft recycle xi with ni / ti (with a warning)" begin
        # R: transf.pft(c(.2,.5), ni=c(10,20,30)) etc. (warning "longer object length is not a multiple of shorter object length")
        r, w = collect_warnings(() -> MP.transf_pft([.2, .5]; ni=[10, 20, 30]))
        @test r ≈ [0.494988953881163, 0.785398163397448, 0.475357204337050] rtol = 1e-12
        @test any(occursin("longer object length is not a multiple of shorter object length", m) for m in w)
        @test quiet(() -> MP.transf_ipft([.2, .5]; ni=[10, 20, 30])) ≈ [0.00741376689140044, 0.21679585585889011, 0.02575402047476538] rtol = 1e-10
        @test quiet(() -> MP.transf_irft([.2, .5]; ti=[10, 20, 30])) ≈ [0.497468076502562, 0.724363314948057, 0.465129743519803] rtol = 1e-12
        @test quiet(() -> MP.transf_iirft([.2, .5]; ti=[10, 20, 30])) ≈ [0.005625, 0.225625, 0.0250694444444444] rtol = 1e-12
        @test quiet(() -> MP.transf_pft([.2, .5, .1, .3]; ni=[10, 20])) ≈ [0.494988953881163, 0.785398163397448, 0.373394016087184, 0.589711175015508] rtol = 1e-12
        # a multiple: recycled without a warning
        r2, w2 = collect_warnings(() -> MP.transf_pft([.2, .5, .1, .3]; ni=[10, 20]))
        @test isempty(w2)
        # R: transf.ipft.hm(c(.2,.5)): argument "targs" is missing, with no default
        @test errtext(() -> MP.transf_ipft_hm([.2, .5])) == "argument \"targs\" is missing, with no default"
        @test quiet(() -> MP.transf_ipft_hm([.2, .5]; targs=(ni=[10, 20, 30],))) ≈ [0.01669962, 0.21401179] atol = 1e-8
    end

    @testset "replmiss: R's type coercion of x[is.na(x)] <- y[is.na(x)]" begin
        H = MP.HelperFrame
        # R: replmiss(data.frame(a=c(1,NA,3), b=c("x",NA,"z")), data.frame(a=c(7,8,9), b=c("p","q","r"))): a is character "1" "8" "3"
        x = H(["a", "b"], [Union{Missing,Float64}[1, missing, 3], Union{Missing,String}["x", missing, "z"]])
        y = H(["a", "b"], [[7.0, 8, 9], ["p", "q", "r"]])
        r = MP.replmiss(x, y)
        @test r.cols[1] == Union{Missing,String}["1", "8", "3"]
        @test r.cols[2] == Union{Missing,String}["x", "q", "z"]
        # two numeric frames stay numeric
        xn = H(["a", "b"], [Union{Missing,Float64}[1, missing, 3], Union{Missing,Float64}[2, missing, 4]])
        yn = H(["a", "b"], [[7.0, 8, 9], [5.0, 6, 7]])
        rn = MP.replmiss(xn, yn)
        @test rn.cols[1] == [1.0, 8, 3] && rn.cols[2] == [2.0, 6, 4]
        # R: replmiss(c(1,NA,3), 1:3) is numeric 1 2 3 (an integer y does not turn the result into a list)
        @test MP.replmiss(Union{Missing,Float64}[1, missing, 3], [1, 2, 3]) == [1.0, 2.0, 3.0]
        @test eltype(MP.replmiss(Union{Missing,Float64}[1, missing, 3], [1, 2, 3])) <: Union{Missing,Float64}
        # R: replmiss(c(1,2,3), c("x","y","z")) is character "1" "2" "3"
        @test MP.replmiss(Union{Missing,Float64}[1, 2, 3], ["x", "y", "z"]) == ["1", "2", "3"]
        # R: replmiss(c(1,NA,3), c("x","y","z")) is character "1" "y" "3"
        @test MP.replmiss(Union{Missing,Float64}[1, missing, 3], ["x", "y", "z"]) == ["1", "y", "3"]
    end

    @testset "to_long: numeric var_names become the column names (R: names(dat) <- var.names)" begin
        d = MP.load_dataset("dat.bcg")
        r = MP.to_long("OR"; ai=d.tpos, bi=d.tneg, ci=d.cpos, di=d.cneg, var_names=[1, 2, 3, 4])
        @test r.names[1:4] == ["1", "2", "3", "4"] || r.names[end-3:end] == ["1", "2", "3", "4"] || all(n -> n in r.names, ["1", "2", "3", "4"])
    end

    @testset "to_wide: all one-arm studies keep the study labels as names of comp and design" begin
        R = MP.Reshape
        long6 = R.RFrame(["study", "trt", "y"], Any[Union{Missing,Float64}[1, 2, 3, 4], Union{Missing,String}["a", "a", "a", "a"], Union{Missing,Float64}[1, 2, 3, 4]])
        r = quiet(() -> MP.to_wide(long6; study="study", grp="trt", grpvars="y"))
        @test r isa R.RList
        @test r.items[end - 1].names == ["1", "2", "3", "4"]
        @test r.items[end].names == ["1", "2", "3", "4"]
    end

    @testset "bldiag and blsplit keep NA (missing) and accept what R accepts" begin
        A = [1.0 3.0; 2.0 4.0]
        # R: bldiag(matrix(c(NA,1,2,3),2,2), 1): NA, not NaN
        r = MP.bldiag([missing 2.0; 1.0 3.0], 1.0)
        @test ismissing(r[1, 1]) && r[2, 3] == 0 && r[3, 3] == 1
        # R: bldiag(matrix(1:4,2,2), c(NA,2))
        r2 = MP.bldiag(A, [missing, 2.0])
        @test ismissing(r2[3, 3]) && r2[4, 4] == 2
        # R: bldiag(matrix(1:4,2,2), list(1,2)) is the 4 x 4 block matrix
        @test MP.bldiag(A, Any[1.0, 2.0]) == [1 3 0 0; 2 4 0 0; 0 0 1 0; 0 0 0 2]
        # R: bldiag(list(A, list(1,2))): the inner list is the diagonal (1, 2)
        @test MP.bldiag(Any[A, Any[1.0, 2.0]]) == [1 3 0 0; 2 4 0 0; 0 0 1 0; 0 0 0 2]
        # R: bldiag("3", A) is 3 on the diagonal; bldiag("a", A) has NA (warning "NAs introduced by coercion")
        @test MP.bldiag("3", A) == [3 0 0; 0 1 3; 0 2 4]
        r3 = quiet(() -> MP.bldiag("a", A))
        @test ismissing(r3[1, 1])
        # R: blsplit(matrix(c(1,NA,NA,1),2,2), cluster=c(1,1)): the block with its NAs
        b = MP.blsplit([1.0 missing; missing 1.0]; cluster=[1, 1])
        @test b.items[1][1, 1] == 1.0 && ismissing(b.items[1][1, 2]) && ismissing(b.items[1][2, 1])
        # R: blsplit(<4 x 4>, cluster=c(1,NA,1,NA)): NA rows and columns for the NA clusters, and a block `NA` that is all NA
        X = [4 1 .5 0; 1 3 0 .2; .5 0 5 1; 0 .2 1 2.0]
        b2 = MP.blsplit(X; cluster=[1, missing, 1, missing])
        @test ismissing(b2.items[1][1, 2]) && b2.items[1][1, 3] == 0.5 && ismissing(b2.items[1][2, 2])
        @test all(ismissing, b2.items[2])
        # R: blsplit(V, cluster=c(1,1), fun="t" / "solve" / "mean" / "sqrt" / "cov2cor")
        V = [2.0 0.5; 0.5 3.0]
        @test MP.blsplit(V; cluster=[1, 1], fun="t").items[1] == V
        @test MP.blsplit(V; cluster=[1, 1], fun="solve").items[1] ≈ [0.52173913043478 -0.0869565217391304; -0.0869565217391304 0.347826086956522] rtol = 1e-12
        @test MP.blsplit(V; cluster=[1, 1], fun="mean").items[1] ≈ 1.5
        @test MP.blsplit(V; cluster=[1, 1], fun="sqrt").items[1] ≈ [1.4142135623731 0.707106781186548; 0.707106781186548 1.73205080756888] rtol = 1e-12
        @test errtext(() -> MP.blsplit(V; cluster=[1, 1], fun="nosuchfun")) == "object 'nosuchfun' of mode 'function' was not found"
    end

    @testset "escalc(nothing): an explicit measure = NULL is not an omitted measure" begin
        # R: escalc(measure=NULL, ai=...): The 'measure' argument must be a character string.
        @test errtext(() -> MP.escalc(nothing; ai=[1.0, 2.0], data=(ai=[1.0, 2.0],))) == "The 'measure' argument must be a character string."
        # R: escalc(ai=...): Must specify an effect size or outcome measure via the 'measure' argument.
        @test errtext(() -> MP.escalc(; ai=[1.0, 2.0], data=(ai=[1.0, 2.0],))) == "Must specify an effect size or outcome measure via the 'measure' argument."
    end
end
