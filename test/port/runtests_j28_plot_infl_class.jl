# plot_infl class check: R stops with the class message for an object that is not "infl.rma.uni".
# Oracle (R metafor 5.3-4): plot.infl.rma.uni(1) -> Argument 'x' must be an object of class "infl.rma.uni".
using Test
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor
Base.include(MP, joinpath(@__DIR__, "..", "..", "src", "port", "plot_rma.jl"))
const RMSG = "Argument 'x' must be an object of class \"infl.rma.uni\"."
msg(f) = try; f(); "ok"; catch e; e isa ErrorException ? e.msg : e isa ArgumentError ? e.msg : sprint(showerror, e); end
@testset "plot_infl class check" begin
    for bad in (1, "a", nothing, (p=1, k=2))
        @test msg(() -> MP.plot_infl(bad)) == RMSG
    end
    yi = [0.1, 0.3, -0.2, 0.5, 0.0, 0.4]; vi = [0.04, 0.05, 0.03, 0.06, 0.04, 0.05]
    inf = MP.influence(MP.rma_uni(yi, vi; method="DL"))
    @test msg(() -> MP.plot_infl(inf)) == "ok"
end
