# SPDX-License-Identifier: GPL-2.0-only
# PARITY-PLAN.md work package 7 (5 Dec 2026): calls that R metafor 5.3-4 refuses for a model class, with R's text.
# A sweep of R over {35 functions} x {rma.mh, rma.peto, rma.mv, rma.glmm, rma.ls, selmodel, robust} gave 75 calls where R stops with one of
#   no applicable method for '<fn>' applied to an object of class "c('<class>', 'rma')"      (UseMethod)
#   Method not available for objects of class "<class>".                                      (.chkclass, notav)
#   Function not applicable to objects of class "<class>".                                    (llplot)
# Before the fix the port gave R's text in 45 of them; in the other 30 it stopped with a MethodError, KeyError or FieldError, gave another text,
# or returned a result (leave1out on an rma.glmm fit). The table below is R's output (the call is fn(object) with no other argument), where
#   d <- escalc("RR", ai=tpos, bi=tneg, ci=cpos, di=cneg, data=dat.bcg); uni <- rma(yi, vi, data=d)
#   mh <- rma.mh(ai=tpos, bi=tneg, ci=cpos, di=cneg, data=dat.bcg); peto <- rma.peto(...); mv <- rma.mv(yi, vi, random = ~ 1 | trial, data=d)
#   glmm <- rma.glmm(measure="OR", ..., model="UM.FS"); ls <- rma(yi, vi, data=d, scale = ~ 1)
#   sel <- selmodel(uni, type="stepfun", steps=0.05); rob <- robust(uni, cluster=trial)
# Not covered here (not changed): the same functions on a plain numeric vector, where R says "no applicable method ... c('double', 'numeric')"
# and Julia raises its own MethodError (trimfill and hc already give R's text).
# Run: julia --project=<environment with DataFrames, Distributions, JSON> test/port/runtests_w5_wp7_nomethod.jl   (from the worktree root)

using Test, Logging
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor
quiet(f) = with_logger(f, NullLogger())
# the text of the error a call raises (whitespace normalised), or "<returned>" when it returns
function errtext(f)
    try
        f()
        return "<returned>"
    catch e
        return replace(e isa Union{ErrorException,ArgumentError} ? e.msg : sprint(showerror, e), r"\s+" => " ")
    end
end

d = MP.load_dataset("dat.bcg")
BCG = (ai=Float64.(d.tpos), bi=Float64.(d.tneg), ci=Float64.(d.cpos), di=Float64.(d.cneg))
es = MP.escalc("RR"; BCG...); yi = Float64.(es.yi); vi = Float64.(es.vi); trial = collect(1.0:13)
uni = quiet(() -> MP.rma_uni(yi, vi))
OBJ = Dict{String,Any}("mh" => MP.rma_mh(; BCG...), "peto" => MP.rma_peto(; BCG...),
    "mv" => quiet(() -> MP.rma_mv(yi, vi; random=["~ 1 | trial"], data=(trial=trial,))),
    "glmm" => quiet(() -> MP.rma_glmm(; BCG..., measure="OR", model="UM.FS")),
    "ls" => quiet(() -> MP.rma_uni(yi, vi; scale="~ 1")),
    "sel" => quiet(() -> MP.selmodel(uni; type="stepfun", steps=0.05)),
    "rob" => quiet(() -> MP.robust(uni; cluster=trial)))

# object => (R function, R's error text)
const R_TEXT = [
    "mh" => [("blup", "no applicable method for 'blup' applied to an object of class \"c('rma.mh', 'rma')\""), ("ranef", "no applicable method for 'ranef' applied to an object of class \"c('rma.mh', 'rma')\""), ("permutest", "no applicable method for 'permutest' applied to an object of class \"c('rma.mh', 'rma')\""), ("trimfill", "no applicable method for 'trimfill' applied to an object of class \"c('rma.mh', 'rma')\""), ("hc", "no applicable method for 'hc' applied to an object of class \"c('rma.mh', 'rma')\""), ("influence", "no applicable method for 'influence' applied to an object of class \"c('rma.mh', 'rma')\""), ("cooks.distance", "no applicable method for 'cooks.distance' applied to an object of class \"c('rma.mh', 'rma')\""), ("dfbetas", "no applicable method for 'dfbetas' applied to an object of class \"c('rma.mh', 'rma')\""), ("hatvalues", "no applicable method for 'hatvalues' applied to an object of class \"c('rma.mh', 'rma')\""), ("robust", "no applicable method for 'robust' applied to an object of class \"c('rma.mh', 'rma')\""), ("selmodel", "no applicable method for 'selmodel' applied to an object of class \"c('rma.mh', 'rma')\""), ("profile", "no applicable method for 'profile' applied to an object of class \"c('rma.mh', 'rma')\""), ("llplot", "Function not applicable to objects of class \"rma.mh\".")],
    "peto" => [("blup", "no applicable method for 'blup' applied to an object of class \"c('rma.peto', 'rma')\""), ("ranef", "no applicable method for 'ranef' applied to an object of class \"c('rma.peto', 'rma')\""), ("permutest", "no applicable method for 'permutest' applied to an object of class \"c('rma.peto', 'rma')\""), ("trimfill", "no applicable method for 'trimfill' applied to an object of class \"c('rma.peto', 'rma')\""), ("hc", "no applicable method for 'hc' applied to an object of class \"c('rma.peto', 'rma')\""), ("influence", "no applicable method for 'influence' applied to an object of class \"c('rma.peto', 'rma')\""), ("cooks.distance", "no applicable method for 'cooks.distance' applied to an object of class \"c('rma.peto', 'rma')\""), ("dfbetas", "no applicable method for 'dfbetas' applied to an object of class \"c('rma.peto', 'rma')\""), ("hatvalues", "no applicable method for 'hatvalues' applied to an object of class \"c('rma.peto', 'rma')\""), ("robust", "no applicable method for 'robust' applied to an object of class \"c('rma.peto', 'rma')\""), ("selmodel", "no applicable method for 'selmodel' applied to an object of class \"c('rma.peto', 'rma')\""), ("profile", "no applicable method for 'profile' applied to an object of class \"c('rma.peto', 'rma')\""), ("llplot", "Function not applicable to objects of class \"rma.peto\".")],
    "mv" => [("blup", "no applicable method for 'blup' applied to an object of class \"c('rma.mv', 'rma')\""), ("permutest", "no applicable method for 'permutest' applied to an object of class \"c('rma.mv', 'rma')\""), ("trimfill", "no applicable method for 'trimfill' applied to an object of class \"c('rma.mv', 'rma')\""), ("hc", "no applicable method for 'hc' applied to an object of class \"c('rma.mv', 'rma')\""), ("regtest", "Method not available for objects of class \"rma.mv\"."), ("tes", "Method not available for objects of class \"rma.mv\"."), ("fsn", "Method not available for objects of class \"rma.mv\"."), ("hettest", "Method not available for objects of class \"rma.mv\"."), ("leave1out", "no applicable method for 'leave1out' applied to an object of class \"c('rma.mv', 'rma')\""), ("cumul", "no applicable method for 'cumul' applied to an object of class \"c('rma.mv', 'rma')\""), ("influence", "no applicable method for 'influence' applied to an object of class \"c('rma.mv', 'rma')\""), ("selmodel", "no applicable method for 'selmodel' applied to an object of class \"c('rma.mv', 'rma')\""), ("llplot", "Function not applicable to objects of class \"rma.mv\".")],
    "glmm" => [("blup", "no applicable method for 'blup' applied to an object of class \"c('rma.glmm', 'rma')\""), ("ranef", "no applicable method for 'ranef' applied to an object of class \"c('rma.glmm', 'rma')\""), ("permutest", "no applicable method for 'permutest' applied to an object of class \"c('rma.glmm', 'rma')\""), ("trimfill", "no applicable method for 'trimfill' applied to an object of class \"c('rma.glmm', 'rma')\""), ("hc", "no applicable method for 'hc' applied to an object of class \"c('rma.glmm', 'rma')\""), ("regtest", "Method not available for objects of class \"rma.glmm\"."), ("tes", "Method not available for objects of class \"rma.glmm\"."), ("fsn", "Method not available for objects of class \"rma.glmm\"."), ("hettest", "Method not available for objects of class \"rma.glmm\"."), ("leave1out", "no applicable method for 'leave1out' applied to an object of class \"c('rma.glmm', 'rma')\""), ("cumul", "no applicable method for 'cumul' applied to an object of class \"c('rma.glmm', 'rma')\""), ("influence", "no applicable method for 'influence' applied to an object of class \"c('rma.glmm', 'rma')\""), ("cooks.distance", "no applicable method for 'cooks.distance' applied to an object of class \"c('rma.glmm', 'rma')\""), ("dfbetas", "no applicable method for 'dfbetas' applied to an object of class \"c('rma.glmm', 'rma')\""), ("hatvalues", "no applicable method for 'hatvalues' applied to an object of class \"c('rma.glmm', 'rma')\""), ("rstandard", "no applicable method for 'rstandard' applied to an object of class \"c('rma.glmm', 'rma')\""), ("rstudent", "no applicable method for 'rstudent' applied to an object of class \"c('rma.glmm', 'rma')\""), ("robust", "no applicable method for 'robust' applied to an object of class \"c('rma.glmm', 'rma')\""), ("selmodel", "no applicable method for 'selmodel' applied to an object of class \"c('rma.glmm', 'rma')\""), ("profile", "no applicable method for 'profile' applied to an object of class \"c('rma.glmm', 'rma')\""), ("llplot", "Function not applicable to objects of class \"rma.glmm\".")],
    "ls" => [("regtest", "Method not available for objects of class \"rma.ls\"."), ("tes", "Method not available for objects of class \"rma.ls\"."), ("fsn", "Method not available for objects of class \"rma.ls\"."), ("hettest", "Method not available for objects of class \"rma.ls\"."), ("llplot", "Function not applicable to objects of class \"rma.ls\".")],
    "sel" => [("regtest", "Method not available for objects of class \"rma.uni.selmodel\"."), ("tes", "Method not available for objects of class \"rma.uni.selmodel\"."), ("fsn", "Method not available for objects of class \"rma.uni.selmodel\"."), ("hettest", "Method not available for objects of class \"rma.uni.selmodel\"."), ("llplot", "Function not applicable to objects of class \"rma.uni.selmodel\".")],
    "rob" => [("regtest", "Method not available for objects of class \"robust.rma\"."), ("tes", "Method not available for objects of class \"robust.rma\"."), ("fsn", "Method not available for objects of class \"robust.rma\"."), ("hettest", "Method not available for objects of class \"robust.rma\"."), ("llplot", "Function not applicable to objects of class \"robust.rma\".")],
]

@testset "w5 wp7: calls R refuses for a model class give R's text" begin
    n = 0
    for (obj, rows) in R_TEXT
        @testset "$obj" begin
            for (fn, text) in rows
                f = getproperty(MP, Symbol(replace(fn, "." => "_")))
                @test quiet(() -> errtext(() -> f(OBJ[obj]))) == text
                n += 1
            end
        end
    end
    @test n == 75
    # llplot on an rma.uni fit: R  llplot(uni)  "Function not applicable to objects of class "rma.uni"."
    @test errtext(() -> MP.llplot(uni)) == "Function not applicable to objects of class \"rma.uni\"."
    # the calls R does accept still work
    @test quiet(() -> MP.leave1out(uni)) !== nothing
    @test quiet(() -> MP.tes(uni)) !== nothing
end
