# SPDX-License-Identifier: GPL-2.0-only
# rma_uni() with a fixed tau2 and fewer studies than coefficients (HS, k = 2, p = 3 before the redundant column is dropped).
#
# R gives the fit, se.tau2 = NaN and the warnings "Redundant predictors dropped from the model." and "NaNs produced"
# (sqrt of a variance that is -4e-18 by rounding). The port stopped with a DomainError from sqrt().
# Values: make_uni4_kltp.R (R 4.6.0, metafor 5.3-4, macOS arm64), as hexadecimal doubles.
using Test, Logging
using Metafor

struct _Cap <: AbstractLogger; msgs::Vector{String}; end
Logging.min_enabled_level(::_Cap) = Logging.Warn
Logging.shouldlog(::_Cap, a...) = true
Logging.handle_message(l::_Cap, level, message, a...; kw...) = (push!(l.msgs, string(message)); nothing)

@testset "fixed tau2 with k < p: sqrt of a negative variance is NaN, as R" begin
    yi = [-0x1.4p-4, 0x1.04p+0]; vi = [0x1.4ep-3, 0x1.18p-4]
    x = hcat([1.0, 0.0], [0x1.eb6p+9, 0x1.cedp+9])
    cap = _Cap(String[])
    fit = with_logger(cap) do
        rma_uni(yi, vi; mods=x, method="HS", test="z", tau2=0.5)
    end
    @test cap.msgs == ["Redundant predictors dropped from the model.", "NaNs produced"]
    @test fit.beta ≈ [0x1.04p+0, -0x1.18p+0] rtol=1e-12
    @test fit.se ≈ [0x1.81feac6ed614ap-1, 0x1.1c15a16e06611p+0] rtol=1e-12
    @test ismissing(fit.se_tau2) || all(isnan, fit.se_tau2)
    @test fit.QM ≈ 0x1.f1620e3600681p-1 rtol=1e-12
end
