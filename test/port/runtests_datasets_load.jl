# SPDX-License-Identifier: GPL-2.0-only
# Loads the new source files (src/port/glmm_*.jl, datasets.jl, options_util.jl) INSIDE the Metafor module, after Metafor is included
# (Metafor.jl is owned by the lead; the lead adds these includes, order in EXPORTS-glmm-datasets-util.txt).
# the final Metafor.jl includes the other files before these ones; for this stand-alone test load the one
# the methods extend (vif) when it is not part of Metafor.jl yet
if !isdefined(Metafor, :vif) && isfile(joinpath(@__DIR__, "..", "..", "src", "port", "bias.jl"))
    try
        Base.include(Metafor, joinpath(@__DIR__, "..", "..", "src", "port", "bias.jl"))
    catch e
        @warn "bias.jl could not be loaded stand-alone; vif method cases will fail" exception = e
    end
end
for f in ("glmm_cmel.jl", "glmm_methods.jl", "options_util.jl", "datasets.jl")
    p = joinpath(@__DIR__, "..", "..", "src", "port", f)
    isfile(p) && Base.include(Metafor, p)
end
