# SPDX-License-Identifier: GPL-2.0-or-later
# predict() of an rma.mv fit with bad tau2.levels / gamma2.levels: R's stop messages (20 Dec 2026).
include(joinpath(@__DIR__, "behav20dec_live.jl"))
using .Behav20dec: MP, r_run, bcg, port, same_stop, same_warnings

if !Behav20dec.available()
    @info "behav20dec levels: live R not available, skipped"
else
    cases = ["name" => ("\"zz\"", "zz"), "number" => ("5", 5), "zero" => ("0", 0), "one_bad_name" => ("c(\"x\",\"zz\")", ["x", "zz"])]
    fit = "m <- rma.mv(yi, vi, random=~two|grp, struct=\"HCS\", data=dat); "
    mfit = "m <- rma.mv(yi, vi, mods=~ablat, random=~two|grp, struct=\"HCS\", data=dat); "
    O = r_run(vcat([k => fit * "predict(m, tau2.levels=$r)" for (k, (r, _)) in cases],
                   ["wrong_length" => mfit * "predict(m, newmods=1:3, tau2.levels=c(\"x\",\"y\"))"]))
    d = bcg(O)
    m = MP.rma_mv(d.yi, d.vi; data=d, random="~ two | grp", struct_="HCS")
    mm = MP.rma_mv(d.yi, d.vi; data=d, mods="~ ablat", random="~ two | grp", struct_="HCS")
    @testset "behav20dec tau2.levels messages (live R)" begin
        @testset "$k" for (k, (_, lv)) in cases
            same_stop(() -> MP.predict(m; tau2_levels=lv), O[k])
        end
        same_stop(() -> MP.predict(mm; newmods=[1, 2, 3], tau2_levels=["x", "y"]), O["wrong_length"])
    end
end
