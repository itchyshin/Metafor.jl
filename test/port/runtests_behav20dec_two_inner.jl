# SPDX-License-Identifier: GPL-2.0-or-later
# Two inner variables in an '~ inner | outer' term of a plain structure: R's stop message (20 Dec 2026).
include(joinpath(@__DIR__, "behav20dec_live.jl"))
using .Behav20dec: MP, r_run, bcg, port, same_stop, same_warnings

if !Behav20dec.available()
    @info "behav20dec two_inner: live R not available, skipped"
else
    cases = ["inner_plus_cs" => ("two+one | grp", "CS"), "inner_plus_un" => ("two+one | grp", "UN"),
             "inner_star" => ("two*one | grp", "CS")]
    O = r_run([k => "rma.mv(yi, vi, random=~$f, struct=\"$st\", data=dat)" for (k, (f, st)) in cases])
    d = bcg(O)
    @testset "behav20dec two inner variables (live R)" begin
        @testset "$k" for (k, (f, st)) in cases
            same_stop(() -> MP.rma_mv(d.yi, d.vi; data=d, random="~ " * f, struct_=st), O[k])
        end
    end
end
