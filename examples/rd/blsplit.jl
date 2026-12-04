# Examples of R help page blsplit (metafor 5.3-4), translated to Julia.
# @rec "L<n>" obj records the numbers of the R expression on line <n> of the Rd example (see _harness/rdrec.jl).
using Metafor
include(joinpath(@__DIR__, "_harness", "rdrec.jl"))
using LinearAlgebra

cov2cor(m) = m ./ sqrt.(diag(m) * diag(m)')
# R: x[1:2]; R names are the cluster values ("1", "2"); relabel in case this package names them "1.0"
first2(l) = (; (Symbol(string(Int(round(parse(Float64, n))))) => m for (n, m) in zip(l.names[1:2], l.items[1:2]))...)

### copy data into 'dat'
dat = load_dataset("dat.assink2016")

### assume that the effect sizes within studies are correlated with rho=0.6
V = vcalc(:vi, :study; obs=:esid, data=dat, rho=0.6)

### split V matrix into list of sub-matrices
Vs = blsplit(V; cluster=Float64.(dat.study))
@rec "L16" first2(Vs)
@rec "L17" map(cov2cor, first2(Vs))

### illustrate the use of the fun and args arguments
@rec "L20" first2(blsplit(V; cluster=Float64.(dat.study), fun=cov2cor))
@rec "L21" first2(blsplit(V; cluster=Float64.(dat.study), fun=(m, d) -> round.(m; digits=d), args=[3]))
