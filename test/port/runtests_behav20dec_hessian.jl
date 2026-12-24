# SPDX-License-Identifier: GPL-2.0-or-later
# rma.mv(cvvc=...) with every variance component fixed: R warns that the Hessian cannot be inverted (20 Dec 2026).
include(joinpath(@__DIR__, "behav20dec_live.jl"))
using .Behav20dec: MP, r_run, bcg, port, same_stop, same_warnings

if !Behav20dec.available()
    @info "behav20dec hessian: live R not available, skipped"
else
    cvvcs = ["varcov" => ("\"varcov\"", "varcov"), "varcor" => ("\"varcor\"", "varcor"), "true" => ("TRUE", true),
             "transf" => ("\"transf\"", "transf")]
    models = ["sigma2" => ("random=~1|trial, sigma2=0.1", (random="~ 1 | trial", sigma2=0.1)),
              "cs" => ("random=~two|grp, struct=\"CS\", tau2=0.1, rho=0.5",
                       (random="~ two | grp", struct_="CS", tau2=0.1, rho=0.5))]
    O = r_run([m * "_" * c => "rma.mv(yi, vi, $r, cvvc=$rc, data=dat)" for (m, (r, _)) in models for (c, (rc, _)) in cvvcs])
    d = bcg(O)
    @testset "behav20dec Hessian with all components fixed (live R)" begin
        @testset "$m $c" for (m, (_, kw)) in models, (c, (_, cv)) in cvvcs
            res = same_warnings(() -> MP.rma_mv(d.yi, d.vi; data=d, cvvc=cv, kw...), O[m * "_" * c])
            @test res.vvc === nothing || all(isnan, res.vvc)
        end
    end
end
