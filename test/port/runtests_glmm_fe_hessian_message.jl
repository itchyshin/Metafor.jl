# SPDX-License-Identifier: GPL-2.0-only
# rma_glmm: the warnings of a glmer() fit whose Hessian is singular are those of lme4 2.0-1.
#
# lme4 2.0-1 gives one message, " Hessian is numerically singular: parameters are not uniquely determined" (with the
# leading blank). Its second check, of the fixed-effect block, is skipped for glmer() fits because the lower bounds of
# all parameters are passed to the check. The port gave a second warning, "fixed-effect Hessian is numerically
# singular: parameters are not uniquely determined", that R does not give.
#
# Reference: glmm_umfs_warnings_r_22dec.tsv (R's warnings for the call below, in order, without repeats).
using Test, Logging
using Metafor

struct _FeHessLog <: AbstractLogger
    msgs::Vector{String}
end
Logging.min_enabled_level(::_FeHessLog) = Logging.Warn
Logging.shouldlog(::_FeHessLog, a...) = true
Logging.handle_message(l::_FeHessLog, level, msg, a...; kw...) = (s = string(msg); s in l.msgs || push!(l.msgs, s); nothing)

@testset "rma_glmm: warnings of a singular glmer() fit, against R" begin
    want = [replace(l, "\\n" => "\n") for l in eachline(joinpath(@__DIR__, "glmm_umfs_warnings_r_22dec.tsv")) if !startswith(l, "#")]
    lg = _FeHessLog(String[])
    with_logger(lg) do
        rma_glmm(; measure="OR", ai=[9, 20, 4, 6, 4, 12], bi=[57, 0, 29, 51, 29, 37], ci=[21, 31, 13, 34, 25, 15],
                 di=[24, 0, 23, 45, 34, 31], model="UM.FS", drop00=false)
    end
    @test !any(startswith("fixed-effect Hessian"), lg.msgs)
    @test lg.msgs == want
end
