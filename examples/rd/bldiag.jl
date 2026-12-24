# Examples of R help page bldiag (metafor 5.3-4), translated to Julia.
# @rec "L<n>" obj records the numbers of the R expression on line <n> of the Rd example (see _harness/rdrec.jl).
using Metafor
include(joinpath(@__DIR__, "_harness", "rdrec.jl"))

### copy data into 'dat'
dat = load_dataset("dat.berkey1998")
v1i = Float64.(dat.v1i); v2i = Float64.(dat.v2i)

# R: lapply(split(dat[c("v1i","v2i")], by), as.matrix); names are the sorted unique levels
function split_v(by, key)
    levs = sort(unique(by))
    names = [key(l) for l in levs]
    mats = [hcat(v1i[by .== l], v2i[by .== l]) for l in levs]
    (names, mats)
end
nt(names, mats) = (; (Symbol(n) => m for (n, m) in zip(names, mats))...)

### construct list with the variance-covariance matrices of the effect sizes within the studies
nms, V = split_v(Float64.(dat.trial), l -> string(Int(l)))
@rec "L14" nt(nms, V)

### construct block diagonal matrix
@rec "L18" bldiag(V)

### if we split based on 'author', the list elements in V are in a different order than the data
nms, V = split_v(String.(dat.author), l -> l)
@rec "L22" nt(nms, V)

### can use 'order' argument to reorder the block-diagonal matrix into the correct order
@rec "L26" bldiag(V; order=String.(dat.author))
