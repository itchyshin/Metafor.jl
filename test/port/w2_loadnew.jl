# Loads the new W2 source files (src/port/w2_*.jl) INSIDE the Metafor module, after Metafor is included
# (Metafor.jl is owned by the lead; the lead will add these includes there).
for f in ("w2_rma_extra.jl",)
    p = joinpath(@__DIR__, "..", "..", "src", "port", f)
    isfile(p) && Base.include(Metafor, p)
end
