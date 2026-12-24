# Builds the fits of the oracle specs (included by the test files after Metafor and rma_common.jl).
# In the R generator (planning/w2/w2-common.R) the data sets bcg and norm are escalc() objects, so "@yi" hands rma() a
# yi vector with the attribute measure ("RR", "SMD"); R uses it when measure = "GEN" (rma.uni: `if (measure == "GEN" &&
# !is.null(attr(yi, "measure"))) measure <- attr(yi, "measure")`). The port's counterpart of such a vector is an Escalc.
const _R_ESCALC_MEASURE = Dict("bcg" => "RR", "norm" => "SMD")
function fit_uni(MP, sp, DATA)
    dd, kw = RmaCommon.build_args(sp, DATA)
    yi = pop!(kw, :yi, nothing); vi = pop!(kw, :vi, nothing)
    if get(sp["args"], "yi", nothing) == "@yi" && vi isa AbstractVector && haskey(_R_ESCALC_MEASURE, sp["data"])
        yi = MP.Escalc(_R_ESCALC_MEASURE[sp["data"]], (;), Union{Missing,Float64}[yi...], Union{Missing,Float64}[vi...])
    end
    return with_logger(NullLogger()) do
        yi === nothing ? MP.rma_uni(; data=dd, kw...) : MP.rma_uni(yi, vi; data=dd, kw...)
    end
end
