# Builds the fits of the W2 oracle specs (included by the W2 test files after Metafor and w2_common.jl).
function fit_uni(MP, sp, DATA)
    dd, kw = W2C.build_args(sp, DATA)
    yi = pop!(kw, :yi, nothing); vi = pop!(kw, :vi, nothing)
    return with_logger(NullLogger()) do
        yi === nothing ? MP.rma_uni(; data=dd, kw...) : MP.rma_uni(yi, vi; data=dd, kw...)
    end
end
