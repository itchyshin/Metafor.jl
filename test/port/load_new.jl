# Loads the new source files (src/port/rma_*.jl) INSIDE the Metafor module, after Metafor is included
# (Metafor.jl is owned by the lead; the lead will add these includes there).
for f in ("rma_extra.jl",)
    p = joinpath(@__DIR__, "..", "..", "src", "port", f)
    isfile(p) && Base.include(Metafor, p)
end
