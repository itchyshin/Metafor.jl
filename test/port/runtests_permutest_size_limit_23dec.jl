# permutest() refuses at once, as R 5.3-4 does, when an exact test needs more permutations than R's largest integer.
# The counts and texts are those of live R (metafor 5.3-4, dat.bcg, log risk ratios).
using Test, Metafor
const LARGE = "Number of iterations requested too large."
msg(f) = try f(); "no error" catch e; sprint(showerror, e) end
d = load_dataset("dat.bcg")
es = escalc("RR"; ai=:tpos, bi=:tneg, ci=:cpos, di=:cneg, data=d)
dat = copy(d); dat.yi = es.yi; dat.vi = es.vi
yi, vi = Float64.(collect(es.yi)), Float64.(collect(es.vi))

@testset "permutest(): size limit" begin
    fit = rma(dat.yi, dat.vi; mods="~ ablat + alloc", data=dat)
    @test permutest(fit; exact="i") == 3113510400
    @test occursin(LARGE, msg(() -> permutest(fit; exact=true)))
    @test occursin(LARGE, msg(() -> permutest(fit; iter=3_000_000_000)))
    @test occursin(LARGE, msg(() -> permutest(rma(repeat(yi, 3), repeat(vi, 3)); exact=true)))        # 2^39
    f0 = rma(yi, vi)                                                      # 2^13 <= iter: the exact test is run
    @test permutest(f0; iter=3_000_000_000).pval == permutest(f0; exact=true).pval
    big = rma(repeat(yi, 14), repeat(vi, 14); mods=(x=collect(1.0:182.0),))
    @test permutest(big; exact="i") == Inf
    @test occursin("Too many iterations required for an exact permutation test.", msg(() -> permutest(big; exact=true)))
    ls = rma(dat.yi, dat.vi; mods="~ ablat + year", scale="~ alloc", data=dat)
    @test permutest(ls; exact="i") == [6227020800, 25740]
    @test occursin(LARGE, msg(() -> permutest(ls; exact=true)))
    @test occursin(LARGE, msg(() -> permutest(ls; iter=3_000_000_000)))
end
