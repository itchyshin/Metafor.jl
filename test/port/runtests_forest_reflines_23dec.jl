# forest(refline=<several values>) and regplot(refline=<several values>) draw one line for each value, as R does.
using Test, Metafor
const MX = Metafor
yi, vi = [-0.9, -1.6, -1.3, -1.4], [0.3, 0.2, 0.4, 0.02]
fit = rma(yi, vi)
trace_of(p) = hasproperty(p, :trace) ? p.trace : p["trace"]
"x positions of the vertical dotted lines"
function vlines(p)
    out = Float64[]
    for c in trace_of(p)
        c.fn == "segments" && get(c.args, "lty", "") == "dotted" || continue
        x0, x1 = Float64.(vcat(c.args["x0"])), Float64.(vcat(c.args["x1"]))
        isequal(x0, x1) && append!(out, filter(!isnan, x0))
    end
    return out
end
@testset "forest(): several reference lines" begin
    for (ref, want) in (([0, -1, -2], [0.0, -1, -2]), ([0.0, NaN, -1.0], [0.0, -1]), ([0, missing], [0.0]),
                        ((0, -1), [0.0, -1]), (0, [0.0]), ([-1], [-1.0]), (NaN, Float64[]))
        @test vlines(forest(fit; refline=ref, draw=false)) == want
        @test vlines(forest(yi, vi; refline=ref, draw=false)) == want
        @test vlines(forest(cumul(fit); refline=ref, draw=false)) == want
    end
end
@testset "regplot(): several reference lines" begin
    x = [1.0, 2, 3, 5]
    p = regplot(rma(yi, vi; mods=(x=x,)); refline=[0, -1], draw=false)
    @test any(c -> c.fn == "abline" && get(c.args, "h", nothing) == [0, -1], trace_of(p))
end
