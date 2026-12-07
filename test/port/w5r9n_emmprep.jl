# SPDX-License-Identifier: GPL-2.0-only
# W5 round 9 (night), package 4: emmprep() reference grid (EmmGrid) and emmeans() of the Julia port (src/port/emmprep.jl).
# Every expected value is R output (R 4.6.0, metafor 5.3-4, emmeans 2.0.3), copied from the oracle of lane
# planning/w5/jl-emmprep (oracle-jl-emmprep.json, 6 December 2026).
# Not part of test/runtests.jl. Run: JULIA_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1 julia --project=. test/port/w5r9n_emmprep.jl

using Test, Logging
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor

quiet(f) = with_logger(f, NullLogger())
emsg(f) = try quiet(f); "no error" catch e; e isa Union{ArgumentError,ErrorException} ? e.msg : sprint(showerror, e) end

const b = load_dataset("dat.bcg")
const es = escalc("RR"; ai=b.tpos, bi=b.tneg, ci=b.cpos, di=b.cneg)
const D = Dict{Symbol,Any}(:yi => collect(es.yi), :vi => collect(es.vi), :ablat => Int.(b.ablat), :alloc => String.(b.alloc),
                           :year => Int.(b.year), :trial => Int.(b.trial))
fit(mods; kw...) = quiet(() -> rma_uni(D[:yi], D[:vi]; mods=mods, data=D, measure="RR", kw...))

@testset "emmeans(~ alloc) of rma(yi, vi, mods = ~ alloc): R's emmean, SE, df and bounds" begin
    g = emmprep(fit("~ alloc"))
    @test g isa EmmGrid
    @test g.names == ["(Intercept)", "allocrandom", "allocsystematic"]
    @test g.df == Inf && g.tran == "log"
    @test g.sigma ≈ 0.601251075582804 rtol = 1e-6
    @test [p.first for p in g.levels] == ["alloc"] && g.levels[1].second == ["alternate", "random", "systematic"]
    s = emmeans(g, "~ alloc")
    @test s.names == ["alloc", "emmean", "SE", "df", "asymp.LCL", "asymp.UCL"]
    @test s["alloc"] == ["alternate", "random", "systematic"]
    @test s["emmean"] ≈ [-0.51795581053156137, -0.96577403417342178, -0.42891766287664418] rtol = 1e-6
    @test s["SE"] ≈ [0.4411940008186705, 0.26724386247284115, 0.34494505180923335] rtol = 1e-6
    @test all(==(Inf), s["df"])
    @test s["asymp.LCL"] ≈ [-1.3826801623312903, -1.4895623797095656, -1.1049975410680444] rtol = 1e-6
    @test s["asymp.UCL"] ≈ [0.34676854126816758, -0.44198568863727794, 0.24716221531475596] rtol = 1e-6
    # R: emmeans(grid, ~ alloc, at = ...) on a finished grid ignores 'at'
    @test emmeans(g, "~ alloc"; at=(alloc=["random"],))["emmean"] == s["emmean"]
    @test emmeans(g, "alloc")["emmean"] == s["emmean"] && emmeans(g, :alloc)["SE"] == s["SE"]
end

@testset "at = in emmprep(), `|` in the specification, interaction model (rows: alloc fastest, then ablat)" begin
    g = emmprep(fit("~ ablat * alloc"); at=(ablat=[20, 40],))
    @test [p.first for p in g.levels] == ["ablat", "alloc"]
    @test size(g.linfct) == (6, 6)
    @test g.linfct[:, 2] == [20, 40, 20, 40, 20, 40]            # expand.grid: the first predictor varies fastest
    s = emmeans(g, "~ alloc | ablat")
    @test s.names == ["alloc", "ablat", "emmean", "SE", "df", "asymp.LCL", "asymp.UCL"]
    @test s["alloc"] == repeat(["alternate", "random", "systematic"], 2) && s["ablat"] == [20, 20, 20, 40, 40, 40]
    @test s["emmean"] ≈ [-0.3459337043162321, -0.53542048621794303, -0.12471480254772041, -0.71275193890176025, -1.0985267514586048, -0.74136789146711313] rtol = 1e-6
    @test s["SE"] ≈ [0.43747121468921335, 0.30885219068554265, 0.43699008357421593, 0.44408357827245565, 0.24515066305243344, 0.41938756422446183] rtol = 1e-6
end

@testset "covariates: mean by default, all values with cov_reduce = false" begin
    f2 = fit("~ ablat + alloc")
    g = emmprep(f2)
    @test g.levels[1].second ≈ [33.46153846153846]
    s = emmeans(emmprep(f2; cov_reduce=false), "~ alloc")
    @test s["emmean"] ≈ [-0.62508952271481588, -0.89258118926534324, -0.56662754889894629] rtol = 1e-6
    @test s["SE"] ≈ [0.29372554352443359, 0.19117254235232645, 0.24459742103893131] rtol = 1e-6
end

@testset "type = \"response\" with finite df (test = \"knha\"), level = 0.9" begin
    s = emmeans(emmprep(fit("~ alloc"; test="knha")), "~ alloc"; type="response", level=0.9)
    @test s.names == ["alloc", "response", "SE", "df", "lower.CL", "upper.CL"]
    @test s["response"] ≈ [0.59573710362461751, 0.38068841982282153, 0.65121354602374382] rtol = 1e-6
    @test s["SE"] ≈ [0.25136948510444834, 0.097298403357466756, 0.2148333262950487] rtol = 1e-6
    @test s["df"] == [10.0, 10.0, 10.0]
    @test s["lower.CL"] ≈ [0.27728252456579078, 0.23954532264602091, 0.35813582748583761] rtol = 1e-6
    @test s["upper.CL"] ≈ [1.2799317129372159, 0.60499479341265328, 1.1841291766364503] rtol = 1e-6
end

@testset "missing value in a moderator: the grid uses the rows of the fit (R: dat[x\$not.na, ])" begin
    D2 = copy(D); ab = Union{Missing,Float64}[Float64(z) for z in D[:ablat]]; ab[4] = missing; D2[:ablat] = ab
    f = quiet(() -> rma_uni(D2[:yi], D2[:vi]; mods="~ ablat", data=D2, measure="RR"))
    s = emmeans(emmprep(f), "~ ablat")
    @test s["ablat"] ≈ [31.916666666666668]
    @test s["emmean"] ≈ [-0.64802325591292675] rtol = 1e-6
    @test s["SE"] ≈ [0.12292977825670495] rtol = 1e-6
end

@testset "rma.glmm and rma.mv fits give a grid; the overall mean with ~1" begin
    gl = quiet(() -> rma_glmm(; measure="OR", ai=:tpos, bi=:tneg, ci=:cpos, di=:cneg, data=b, model="CM.AL", method="ML"))
    s = emmeans(emmprep(gl), "~1"; type="response")
    @test s.names == ["1", "response", "SE", "df", "asymp.LCL", "asymp.UCL"] && s["1"] == ["overall"]
    @test s["response"] ≈ [0.485722893544956] rtol = 1e-5       # R (w6 oracle): 0.485722893544956
    mv = quiet(() -> rma_mv(D[:yi], D[:vi]; mods="~ alloc", random="~ 1 | trial", data=D, measure="RR"))
    @test emmprep(mv) isa EmmGrid && emmprep(mv).sigma == 0.0
end

@testset "verbose text and R's errors" begin
    path, io = mktemp()
    redirect_stdout(() -> emmprep(fit("~ alloc"); verbose=true, tran="log"), io); close(io)
    @test read(path, String) == "\nExtracted formula:  ~ alloc \nValue of tau^2:     0.3615 \nTransformation:     log \n\n"
    @test emsg(() -> emmprep((a=1,))) == "Argument 'x' must be an object of class \"rma\"."
    @test emsg(() -> emmprep(rma_uni(D[:yi], D[:vi]; mods=reshape(Float64.(D[:ablat]), :, 1)))) ==
          "Cannot use function when model was fitted without a formula specification."
    @test emsg(() -> emmprep(fit("~ ablat + I(2 * ablat)"))) == "Cannot use function when some redundant predictors were dropped from the model."
    @test emsg(() -> emmeans(emmprep(fit("~ alloc")), "~ zz")) == "No variable named zz in the reference grid"
end
