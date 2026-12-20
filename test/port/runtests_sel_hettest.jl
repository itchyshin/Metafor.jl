# SPDX-License-Identifier: GPL-2.0-only
# selmodel(): the test of tau^2 = 0 for a model with a moderator, against R 4.6.0 + metafor 5.3-4 on macOS arm64.
# R refits with the unscaled moderator (X <- Xsave has already run) but with starting values on the rescaled scale; where
# the likelihood at that start is not finite, optim() stops and LRT.tau2 stays NA. Bitwise on macOS arm64 when the R-order
# path is on (the log-likelihood to 1e-10 relative: scaleX is not in R's arithmetic); elsewhere only the NA positions are compared. Oracle: oracle_sel_hettest/ (make_sel_hettest.R).
using Test, Logging
using Metafor
const MH = Metafor
const HDIR = joinpath(@__DIR__, "oracle_sel_hettest")
hhx(z) = (z = strip(z); z == "NA" ? NaN : parse(Float64, z))
hbits(a, b) = a === b || (isnan(a) && isnan(b))
@testset "selmodel: LRT of tau^2 = 0 with a moderator (R's unscaled X)" begin
    r = [split(l, '\t') for l in readlines(joinpath(@__DIR__, "oracle_sel_rorder", "data-bcg.tsv"))]
    yi, vi, xx = hhx.(getindex.(r, 1)), hhx.(getindex.(r, 2)), hhx.(getindex.(r, 3))
    m = with_logger(NullLogger()) do; MH.rma(yi, vi; mods=reshape(xx, :, 1)); end
    exact = MH.SelROrder.ON[]
    for l in readlines(joinpath(HDIR, "lrt.tsv"))
        c = split(l, '\t'); ty = String(c[1]); lrt, lrtp, ll = hhx(c[2]), hhx(c[3]), hhx(c[4])
        s = with_logger(NullLogger()) do; MH.selmodel(m; type=ty); end
        @testset "$ty" begin
            @test isnan(s.LRT_tau2) == isnan(lrt)
            @test isnan(s.LRTp_tau2) == isnan(lrtp)
            if exact
                @test hbits(s.LRT_tau2, lrt)
                @test hbits(s.LRTp_tau2, lrtp)
                # ll: the rescaling of the moderators (scaleX) is not in R's arithmetic (see runtests_sel_rorder.jl), so not bitwise
                @test isapprox(s.ll, ll; rtol=1e-10)
            end
        end
    end
end
