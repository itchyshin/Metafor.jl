# SPDX-License-Identifier: GPL-2.0-only
# show() of ranef(<rma_mv fit>) results: R's print of a plain list of data frames, and of the list(pred, vcov) of
# ranef(x, vcov = TRUE). Before this, the text/plain show threw FieldError ("type NamedTuple has no field `pred`") and
# a plain ranef() result printed raw NamedTuples. Oracle: oracle_rmalist_show/ (R 5.3-4, make_rmalist_show.R).
# R 5.3-4 itself stops at print(ranef(x, vcov = TRUE)) when it reaches $vcov (print.vcovmat is dispatched on a list),
# so $pred is compared with R's print, and the $vcov matrices with print(unclass(x$vcov)); Julia prints the
# matrices under "$vcov$<term>".
# Run: JULIA_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1 julia --project=. test/port/runtests_rmalist_show.jl

using Test, Logging
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor

const ORA = joinpath(@__DIR__, "oracle_rmalist_show")
txt(f) = read(joinpath(ORA, f), String)
shown(x) = sprint(show, MIME"text/plain"(), x)

# numbers compared to 1e-6 relative, everything else (layout, names, spacing) exactly
const NUMRE = r"-?\d+\.?\d*(?:e[-+]?\d+)?"
function same_text(a, b; rtol=1e-6)
    la, lb = split(a, '\n'), split(b, '\n')
    length(la) == length(lb) || return false
    for (x, y) in zip(la, lb)
        replace(x, NUMRE => "#") == replace(y, NUMRE => "#") || return false
        nx = [parse(Float64, m.match) for m in eachmatch(NUMRE, x)]
        ny = [parse(Float64, m.match) for m in eachmatch(NUMRE, y)]
        all(isapprox.(nx, ny; rtol=rtol, atol=1e-12)) || return false
    end
    return true
end

dk = MP.load_dataset("dat.konstantopoulos2011")
keep = [i for i in eachindex(dk.district) if dk.district[i] in (11, 12, 18)]
d = (district=dk.district[keep], school=dk.school[keep])
res = with_logger(NullLogger()) do
    rma_mv(dk.yi[keep], dk.vi[keep]; random=["~ 1 | district/school"], data=d)
end

@testset "show of ranef(rma_mv)" begin
    re = ranef(res)
    @test same_text(shown(re), txt("ranef_plain.txt"))

    rv = ranef(res; vcov=true)
    s = shown(rv)                                   # used to throw FieldError
    @test startswith(s, "\$pred\n\$pred\$district\n")
    i = findfirst("\$vcov\n", s)
    @test i !== nothing
    ref = txt("ranef_vcov_pred.txt")                 # R: everything print(x) writes before it stops at $vcov
    @test same_text(s[1:first(i)-1], ref[1:first(findfirst("\$vcov\n", ref))-1])
    mats = replace(s[first(i):end], "\$vcov\n" => "", "\$vcov\$" => "\$")
    @test same_text(strip(mats), strip(txt("ranef_vcov_mats.txt")))

    # the rest of the printing of list results is untouched: predict(vcov = TRUE) of an rma_mv fit still prints $pred/$vcov
    pv = predict(res; vcov=true)
    @test occursin("\$pred", shown(pv)) && occursin("\$vcov", shown(pv))
end
