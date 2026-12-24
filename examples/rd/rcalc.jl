# Examples of R help page rcalc (metafor 5.3-4), translated to Julia.
using Metafor, LinearAlgebra
include(joinpath(@__DIR__, "_harness", "rdrec.jl"))

### copy data into 'dat' and examine the first 12 rows
dat = load_dataset("dat.craft2003")

### construct dataset and var-cov matrix of the correlations
tmp = rcalc(RFormula("ri ~ var1 + var2 | study"); ni=:ni, data=dat)
V = tmp.V
d = tmp.dat

studyv = d["study"]
lget(l, k) = l.items[findfirst(==(k), l.names)]

### examine data and var-cov matrix for study 1
@rec "L21" d
@rec "L22" lget(blsplit(V; cluster=d["study"], fun=x -> round.(x; digits=4)), "1")

### examine data and var-cov matrix for study 6
@rec "L25" d
@rec "L26" lget(blsplit(V; cluster=d["study"], fun=x -> round.(x; digits=4)), "6")

### examine data and var-cov matrix for study 17
@rec "L29" d
@rec "L30" lget(blsplit(V; cluster=d["study"], fun=x -> round.(x; digits=4)), "17")

############################################################################
### copy data into 'dat' and examine the first 12 rows
dat = load_dataset("dat.craft2003")
@rec "L36" dat

# Julia: cormat() fills the lower triangle column-wise as R does and mirrors it to the upper triangle;
# the row and column names (perf, acog, asom, conf) of R1 and R3 are not set
low = [(i, j) for j in 1:4 for i in (j+1):4]
function cormat(vals)
    R = Matrix{Float64}(I, 4, 4)
    for ((i, j), v) in zip(low, vals)
        R[i, j] = v; R[j, i] = v
    end
    R
end

### restructure data from study 1 into a correlation matrix
R1 = cormat(dat.ri[dat.study .== 1])
@rec "L43" R1

### restructure data from study 3 into a correlation matrix
R3 = cormat(dat.ri[dat.study .== 3])
@rec "L50" R3

### an example where a correlation matrix is passed to rcalc()
@rec "L53" rcalc(R1; ni=142)

### an example where a list of correlation matrices is passed to rcalc()
tmp = rcalc(RList(Any[R1, R3], Union{Missing,String}["1", "3"]); ni=[142, 37])
V = tmp.V
d = tmp.dat

### examine data and var-cov matrix for study 1
@rec "L61" d
@rec "L62" lget(blsplit(V; cluster=d["id"], fun=x -> round.(x; digits=4)), "1")

### examine data and var-cov matrix for study 3
@rec "L65" d
@rec "L66" lget(blsplit(V; cluster=d["id"], fun=x -> round.(x; digits=4)), "3")
