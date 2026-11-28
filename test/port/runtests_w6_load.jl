# SPDX-License-Identifier: GPL-2.0-or-later
# Loads the new W6 source files (src/port/w6_*.jl) INSIDE the Metafor module, after Metafor is included
# (Metafor.jl is owned by the lead; the lead adds these includes, order in W6-EXPORTS-julia.txt).
# the final Metafor.jl includes the other waves' files before the W6 ones; for this stand-alone test load the one
# the W6 methods extend (vif) when it is not part of Metafor.jl yet
if !isdefined(Metafor, :vif) && isfile(joinpath(@__DIR__, "..", "..", "src", "port", "w4_bias.jl"))
    try
        Base.include(Metafor, joinpath(@__DIR__, "..", "..", "src", "port", "w4_bias.jl"))
    catch e
        @warn "w4_bias.jl could not be loaded stand-alone; vif method cases will fail" exception = e
    end
end
for f in ("w6_cmel.jl", "w6_methods.jl", "w6_util.jl", "w6_datasets.jl")
    p = joinpath(@__DIR__, "..", "..", "src", "port", f)
    isfile(p) && Base.include(Metafor, p)
end
