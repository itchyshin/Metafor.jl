# SPDX-License-Identifier: GPL-2.0-only
# Regression test (jl-hasproperty-siblings-14dec): b8680ad cut propertynames of PredictRma and AnovaWald (as of Confint, fixed in 785d036)
# to R's element names, so hasproperty(x, s) (= s in propertynames(x)) became false for fields that still read (x.test, x.Xb, ...).
# Run from the repository root: OPENBLAS_NUM_THREADS=1 JULIA_NUM_THREADS=1 julia --project=. <this file>   (METAFOR_JL_ROOT overrides the root)
using Test, Logging
root = get(ENV, "METAFOR_JL_ROOT", pwd())
isdefined(Main, :Metafor) || include(joinpath(root, "src", "Metafor.jl"))
using .Metafor
const MP = Metafor
q(f) = with_logger(f, NullLogger())
yi = [0.2, 0.5, -0.1, 0.4, 0.3, 0.0, 0.6, 0.1, 0.35, 0.25]
vi = [0.04, 0.05, 0.03, 0.06, 0.04, 0.05, 0.03, 0.04, 0.05, 0.06]
D = Dict{Symbol,Any}(:yi => yi, :vi => vi, :trial => collect(1:10), :x => collect(1:10) ./ 10)
readable(o, s) = try getproperty(o, s); true catch; false end

@testset "hasproperty siblings" begin
@testset "hasproperty on PredictRma sees readable fields (:test), R names stay public" begin
    m = q(() -> MP.rma_uni(yi, vi; mods="~ x", data=D))
    p = q(() -> MP.predict(m))
    @test readable(p, :test) && p.test isa String
    @test hasproperty(p, :test)
    @test !(:test in propertynames(p))                       # R's names(): no 'test' (j31_typerec)
    @test hasproperty(p, :pred) && hasproperty(p, :ci_lb) && hasproperty(p, :pi_lb)
    @test !hasproperty(p, :no_such_element)
    fe = q(() -> MP.predict(q(() -> MP.rma_uni(yi, vi; method="FE", data=D))))
    @test hasproperty(fe, :test) && !(:pi_lb in propertynames(fe))   # FE: R removes pi.lb with cr.lb; unchanged by the fix
end

@testset "hasproperty on AnovaWald sees readable fields (btt test: Xb, se, zval, pval, class_f)" begin
    m = q(() -> MP.rma_uni(yi, vi; mods="~ x", data=D))
    a = q(() -> MP.anova(m))
    for s in (:Xb, :se, :zval, :pval, :class_f)
        @test readable(a, s)
        @test hasproperty(a, s)
    end
    @test !(:Xb in propertynames(a)) && !(:class_f in propertynames(a))
    @test hasproperty(a, :QM) && hasproperty(a, :class)
    @test !hasproperty(a, :no_such_element)
    ax = q(() -> MP.anova(m; X=[1 0.5]))
    @test readable(ax, :btt) && hasproperty(ax, :btt) && !(:btt in propertynames(ax))
end

@testset "every public name stays visible to hasproperty (Confint, PredictRma, AnovaWald)" begin
    m = q(() -> MP.rma_uni(yi, vi; mods="~ x", data=D))
    mv = q(() -> MP.rma_mv(yi, vi; data=D, random="~ 1 | trial", mods="~ x"))
    objs = Any[q(() -> MP.predict(m)), q(() -> MP.predict(mv)), q(() -> MP.anova(m)), q(() -> MP.anova(mv)),
               q(() -> MP.anova(m; X=[1 0.5])), q(() -> MP.confint(m; fixed=true))]
    for o in objs, s in propertynames(o)
        @test hasproperty(o, s)
    end
end
end
