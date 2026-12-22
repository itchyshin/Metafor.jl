# SPDX-License-Identifier: GPL-2.0-only
# rma_glmm(method = "ML") with the same response in every study: R stops.
#
# lme4::glmer() stops with "Response is constant" when all studies have the same response: the proportion of a
# binomial fit (ai / (ai + ci) for the conditional model of the odds ratio, x1i / (x1i + x2i) for the rate ratio,
# xi / ni for a proportion), or the count of a Poisson fit (xi for measure = "IRLN"). rma.glmm() then stops with
# "Cannot fit ML model (set 'verbose=TRUE' to obtain further details).". The port fitted the model: it returned the
# fixed-effects fit when the common response was inside the range, and estimates near -37 or +37 with standard
# errors in the millions when every study had no events or all events.
#
# Reference: glmm_const_response_r_22dec.tsv, R 4.6.0 with metafor 5.3-4 and lme4 2.0-1 on macOS arm64. The fits
# that R returns (method = "FE", or a response that is not constant) are in the file as controls, 1e-6 relative.
using Test, Logging
using Metafor

@testset "rma_glmm: constant response, against R" begin
    n1 = [30, 45, 30, 63, 40]; n2 = [48, 34, 37, 31, 33]
    ni4 = [30, 41, 60, 25]; t2 = [28, 40, 55, 30]
    calls = Dict(
        "or.cmal.a0" => () -> rma_glmm(; measure="OR", ai=[0, 0, 0, 0, 0], n1i=n1, ci=[24, 17, 16, 13, 15], n2i=n2, model="CM.AL"),
        "or.cmal.c0" => () -> rma_glmm(; measure="OR", ai=[5, 9, 3, 7, 4], n1i=n1, ci=[0, 0, 0, 0, 0], n2i=n2, model="CM.AL"),
        "or.cmal.eq" => () -> rma_glmm(; measure="OR", ai=[5, 10, 3, 7, 4], n1i=n1, ci=[5, 10, 3, 7, 4], n2i=n2, model="CM.AL"),
        "or.cmal.eq.fe" => () -> rma_glmm(; measure="OR", ai=[5, 10, 3, 7, 4], n1i=n1, ci=[5, 10, 3, 7, 4], n2i=n2, model="CM.AL", method="FE"),
        "or.cmel.c0" => () -> rma_glmm(; measure="OR", ai=[5, 9, 3, 7, 4], n1i=n1, ci=[0, 0, 0, 0, 0], n2i=n2, model="CM.EL"),
        "or.cmel.eq" => () -> rma_glmm(; measure="OR", ai=[5, 10, 3, 7, 4], n1i=n1, ci=[5, 10, 3, 7, 4], n2i=n2, model="CM.EL"),
        "plo.0" => () -> rma_glmm(; measure="PLO", xi=[0, 0, 0, 0], ni=ni4),
        "plo.all" => () -> rma_glmm(; measure="PLO", xi=ni4, ni=ni4),
        "plo.half" => () -> rma_glmm(; measure="PLO", xi=[15, 20, 30, 12], ni=[30, 40, 60, 24]),
        "plo.half.fe" => () -> rma_glmm(; measure="PLO", xi=[15, 20, 30, 12], ni=[30, 40, 60, 24], method="FE"),
        "plo.half.agq" => () -> rma_glmm(; measure="PLO", xi=[15, 20, 30, 12], ni=[30, 40, 60, 24], nAGQ=1),
        "pln.half" => () -> rma_glmm(; measure="PLN", xi=[15, 20, 30, 12], ni=[30, 40, 60, 24]),
        "irln.0" => () -> rma_glmm(; measure="IRLN", xi=[0, 0, 0, 0], ti=ni4),
        "irln.3" => () -> rma_glmm(; measure="IRLN", xi=[3, 3, 3, 3], ti=ni4),
        "irln.3.fe" => () -> rma_glmm(; measure="IRLN", xi=[3, 3, 3, 3], ti=ni4, method="FE"),
        "irln.ok" => () -> rma_glmm(; measure="IRLN", xi=[3, 3, 3, 4], ti=ni4),
        "irr.cmal.0" => () -> rma_glmm(; measure="IRR", x1i=[0, 0, 0, 0], t1i=ni4, x2i=[4, 6, 3, 8], t2i=t2, model="CM.AL"),
        "irr.cmel.0" => () -> rma_glmm(; measure="IRR", x1i=[0, 0, 0, 0], t1i=ni4, x2i=[4, 6, 3, 8], t2i=t2, model="CM.EL"),
        "irr.cmel.eq" => () -> rma_glmm(; measure="IRR", x1i=[4, 6, 3, 8], t1i=ni4, x2i=[4, 6, 3, 8], t2i=t2, model="CM.EL"),
        "irr.cmel.ok" => () -> rma_glmm(; measure="IRR", x1i=[4, 6, 3, 9], t1i=ni4, x2i=[4, 6, 3, 8], t2i=t2, model="CM.EL"),
    )
    val(v) = v === missing || v === nothing ? NaN : Float64(v)
    n = 0
    for line in eachline(joinpath(@__DIR__, "glmm_const_response_r_22dec.tsv"))
        startswith(line, "#") && continue
        id, want = split(line, '\t'); n += 1
        @testset "$id" begin
            if startswith(want, "ERROR: ")
                msg = try
                    with_logger(NullLogger()) do; calls[id](); end
                    "no error"
                catch e
                    sprint(showerror, e)
                end
                @test occursin(String(want[8:end]), msg)
            else
                q = with_logger(NullLogger()) do; calls[id](); end
                got = [val(q.beta[1]), val(q.se[1]), val(q.tau2), val(q.QE_LRT), val(q.QE_Wld)]
                w = parse.(Float64, split(want))
                for j in 1:5
                    @test isapprox(got[j], w[j]; rtol=1e-6, atol=1e-10)
                end
            end
        end
    end
    @test n == 20
end
