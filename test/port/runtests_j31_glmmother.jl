# SPDX-License-Identifier: GPL-2.0-only
# j31 (lane jl-glmm-other-13dec): print() of an rma.glmm fit with digits given at print time. R: print(x, digits = 2) and
# print(summary(x), digits = 2); the port documents print(x, digits=) as show() with IOContext(:digits) (the form other fit
# classes honour), but show(::RmaGlmm) ignored it and printed 4 digits (argsweep case print.rma.glmm::digits, R stable).
# Also R's print.summary.rma(x, digits = x$digits): the digits stored by summary() win over a later setmfopt(digits = ).
# Oracle: oracle_j31_glmmother/oracle-j31-glmmother.json (metafor 5.3-4; made by oracle_j31_glmmother/make_j31_glmmother.R).
# Run: JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 julia --project=. test/port/runtests_j31_glmmother.jl   (from the repository root)
using Test
push!(LOAD_PATH, @__DIR__)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor
const ORA = JSON.parsefile(joinpath(@__DIR__, "oracle_j31_glmmother", "oracle-j31-glmmother.json"))
# compared as the lane harnesses do: trailing blanks of each line and empty lines at both ends removed
function clean(lines)
    l = [rstrip(String(z)) for z in lines]
    while !isempty(l) && isempty(l[1]); popfirst!(l); end
    while !isempty(l) && isempty(l[end]); pop!(l); end
    l
end
want(case) = clean(ORA[case])
shown(x; ctx...) = clean(split(sprint(show, MIME("text/plain"), x; context=isempty(ctx) ? nothing : (ctx...,)), '\n'))

bcg = MP.load_dataset("dat.bcg")
gl = MP.rma_glmm(; measure="OR", ai=bcg.tpos, bi=bcg.tneg, ci=bcg.cpos, di=bcg.cneg, model="CM.AL")
glm = MP.rma_glmm(; measure="OR", ai=bcg.tpos, bi=bcg.tneg, ci=bcg.cpos, di=bcg.cneg, mods="~ ablat", data=bcg, model="CM.AL")

@testset "j31 print digits of rma.glmm" begin
    @test shown(gl) == want("print_default")
    @test shown(gl; digits=2) == want("print_d2")
    @test shown(gl; digits=5) == want("print_d5")   # (6 digits: zval sits on a rounding boundary, -4.1405335)
    @test shown(gl; digits=(est=2, var=5)) == want("print_dnamed")
    @test shown(glm; digits=3) == want("print_mods_d3")
    s = summary(gl)
    @test shown(s) == want("summary_default")
    @test shown(s; digits=2) == want("summary_d2")
    try
        MP.setmfopt(digits=2)
        @test shown(s) == want("summary_stored_vs_mfopt")       # digits stored by summary() win
        @test shown(gl) == want("print_mfopt2")
        @test shown(summary(gl)) == want("summary_after_mfopt2")
    finally
        MP.setmfopt(digits=nothing)
    end
end
