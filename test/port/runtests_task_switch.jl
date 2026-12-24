# A fit that needs another arithmetic setting must not change it for fits running at the same time in other tasks.
# (rma_mv with control nearpd on a Mac without R, the nlminb hook of rma_mv and rma.ls, GlmmROrder.without.)
# The parallel part needs more than one thread to be a real test: JULIA_NUM_THREADS=4.
using Test
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor
const MO = MP.MvROrder

@testset "a switch set for one task is not seen by another" begin
    for s in (MO.ON, MO.NL_ON, MP.GlmmROrder.ON)
        before = s[]
        inside = Channel{Bool}(1); go = Channel{Nothing}(1)
        t = @async MO.with_switch(s, !before) do
            put!(inside, s[]); take!(go); s[]
        end
        @test take!(inside) == !before      # the task that asked for it
        @test s[] == before                 # everybody else, while that task is still inside
        put!(go, nothing)
        @test fetch(t) == !before
        @test s[] == before
        @test_throws ErrorException MO.with_switch(() -> error("x"), s, !before)
        @test s[] == before && s.active[] == 0
    end
end

@testset "parallel fits equal the same fits run one after another" begin
    ii = collect(1:40)
    dat = map(x -> Float64.(x), (study=(ii .- 1) .÷ 4 .+ 1, tm=(ii .- 1) .% 4 .+ 1, obs=ii,
        yi=(((ii .* ii .* 7 .+ 3 .* ii) .% 31) .- 15) ./ 16, vi=(3 .+ ((ii .* 5) .% 7)) ./ 32,
        x1=(((ii .* 11) .% 13) .- 6) ./ 4))
    fits = [
        () -> rma_mv("yi", "vi"; data=dat, random="~ factor(tm) | study", struct_="UN", control=Dict("nearpd" => true)),
        () -> rma_mv("yi", "vi"; data=dat, mods="~ x1", random=["~ 1 | study", "~ 1 | obs"]),
        () -> rma_mv("yi", "vi"; data=dat, random="~ factor(tm) | study", struct_="HCS"),
        () -> rma_uni("yi", "vi"; data=dat, mods="~ x1", scale="~ x1", method="REML")]
    quiet(f) = Base.CoreLogging.with_logger(f, Base.CoreLogging.NullLogger())
    sig(f) = [f.beta; f.se; f.tau2; hasproperty(f, :sigma2) ? f.sigma2 : Float64[]; f.fit_stats.REML[1]]
    pure0, on0 = MO.PURE[], MO.ON[]
    on0 && MO.use_pure!(true)               # as on a Mac without R, where nearpd switches the R-order path off
    try
        alone = [quiet(() -> sig(f())) for f in fits]
        tasks = [Threads.@spawn quiet(() -> sig(fits[j]())) for _ in 1:6 for j in eachindex(fits)]
        for (i, t) in enumerate(tasks)
            @test isequal(fetch(t), alone[mod1(i, length(fits))])
        end
        @test MO.ON[] == on0 && !MO.NL_ON[]
    finally
        on0 && MO.use_pure!(pure0)
    end
end
