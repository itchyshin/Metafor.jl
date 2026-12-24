# Examples of R help page vcalc (metafor 5.3-4), translated to Julia.
using Metafor, LinearAlgebra
include(joinpath(@__DIR__, "_harness", "rdrec.jl"))

function cov2cor(x)
    d = sqrt.(diag(x))
    r = x ./ (d * d')
    for i in axes(r, 1); r[i, i] = 1.0; end
    r
end
lget(l, k) = l.items[findfirst(==(k), l.names)]
head(df::Metafor.DataFrames.DataFrame, n) = first(df, n)
head(nt::NamedTuple, n) = map(v -> v[1:n], nt)
fl(x) = Float64[ismissing(v) ? NaN : v for v in x]
toint(x) = all(v -> !ismissing(v) && v isa Real, x) ? Int.(x) : x
isna(v) = ismissing(v) || (v isa Real && isnan(v))
nmdict(l) = Dict(String(n) => it for (n, it) in zip(l.names, l.items))   # blsplit() result as a Dict for @rec

############################################################################
### see help(dat.assink2016) for further details on this dataset
dat = load_dataset("dat.assink2016")
# Julia: numeric ids are converted to Int, so that blsplit() labels are "1", "2", ...
dat.study = toint(dat.study)
@rec "L14" head(dat, 9)

### assume that the effect size estimates within studies are correlated with rho=0.6
V = vcalc(dat.vi, dat.study; obs=dat.esid, rho=0.6)

m = in.(dat.study, Ref([1, 2]))
### show part of V matrix for studies 1 and 2
@rec "L20" round.(V[m, m]; digits=4)

### or show as list of matrices
@rec "L23" nmdict(blsplit(V; cluster=dat.study, fun=x -> round.(x; digits=4)))   # Julia: extra arguments of fun go in a closure

### use a correlation of 0.7 for estimates corresponding to the same type of
### delinquent behavior and a correlation of 0.5 for estimates corresponding
### to different types of delinquent behavior
V = vcalc(dat.vi, dat.study; type=dat.deltype, obs=dat.esid, rho=[0.7, 0.5])
@rec "L29" Dict("16" => round.(lget(blsplit(V; cluster=dat.study, fun=x -> round.(x; digits=3)), "16"); digits=3))

### examine the correlation matrix for study 16
@rec "L32" nmdict(blsplit(V; cluster=dat.study, fun=cov2cor))

############################################################################
### see help(dat.ishak2007) for further details on this dataset
w = load_dataset("dat.ishak2007")
@rec "L39" head(w, 5)

### create long format dataset (R: reshape(direction="long") then order by study, time)
rows = []
for i in eachindex(w.study), t in 1:4
    push!(rows, (String(w.study[i]), Float64(t), Float64(coalesce(getproperty(w, Symbol("y$(t)i"))[i], NaN)),
                 Float64(coalesce(getproperty(w, Symbol("v$(t)i"))[i], NaN))))
end
sort!(rows; by=r -> (lowercase(r[1]), r[1], r[2]))
### remove missing measurement occasions from dat
rows = filter(r -> !isnan(r[3]), rows)
dat = (study=[r[1] for r in rows], time=[r[2] for r in rows], yi=[r[3] for r in rows], vi=[r[4] for r in rows])
### show the data for the first 5 studies
@rec "L51" head(dat, 8)

### construct the full (block diagonal) V matrix with an AR(1) structure
### assuming an autocorrelation of 0.97 as estimated by Ishak et al. (2007)
V = vcalc(dat.vi, dat.study; time1=dat.time, phi=0.97)
@rec "L56" V[1:8, 1:8]
@rec "L57" cov2cor(V[1:8, 1:8])

### or show as a list of matrices
@rec "L60" nmdict(blsplit(V; cluster=dat.study))
@rec "L61" nmdict(blsplit(V; cluster=dat.study, fun=cov2cor))

############################################################################
### see help(dat.kalaian1996) for further details on this dataset
dat = load_dataset("dat.kalaian1996")
dat.study = toint(dat.study)
@rec "L68" head(dat, 12)

### construct the variance-covariance matrix assuming rho = 0.66 for effect size
### estimates corresponding to the 'verbal' and 'math' outcome types
V = vcalc(dat.vi, dat.study; type=dat.outcome, rho=0.66)
@rec "L73" round.(V[1:12, 1:12]; digits=4)

############################################################################
### see help(dat.berkey1998) for further details on this dataset
dat = load_dataset("dat.berkey1998")

### variables v1i and v2i correspond to the 2x2 var-cov matrices of the studies;
### so use these variables to construct the V matrix (note: since v1i and v2i are
### var-cov matrices and not correlation matrices, set vi=1 for all rows)
V = vcalc(1, dat.author; rvars=[:v1i, :v2i], data=dat)
@rec "L85" V
@rec "L86" round.(cov2cor(V); digits=2)

### or show as a list of matrices
@rec "L89" nmdict(blsplit(V; cluster=dat.author, fun=x -> round.(cov2cor(x); digits=2)))

### construct the variance-covariance matrix assuming rho = 0.4 for effect size
### estimates corresponding to the 'PD' and 'AL' outcome types
V = vcalc(dat.vi, toint(dat.trial); type=dat.outcome, rho=0.4)
@rec "L94" round.(V; digits=4)
@rec "L95" cov2cor(V)

############################################################################
### see help(dat.knapp2017) for further details on this dataset
dat = load_dataset("dat.knapp2017")
study = toint(dat.study)
@rec "L102" dat

skey(v) = v isa AbstractString ? lowercase(v) : v
# Julia: codes() mimics as.integer(factor(x)), NA stays NaN
function codes(vals)
    lv = sort(unique([v for v in vals if !isna(v)]); by=skey)
    [isna(v) ? NaN : Float64(findfirst(==(v), lv)) for v in vals]
end
### create variable that indicates the task and difficulty combination as increasing integers
td = fill("", length(study))
for s in sort(unique(study))
    idx = findall(==(s), study)
    tk = codes(dat.task[idx]); df = codes(dat.difficulty[idx])
    for (j, i) in enumerate(idx)
        d = isnan(df[j]) ? 1 : Int(df[j])
        td[i] = string(Int(tk[j]), ".", d)
    end
end

### construct correlation matrix for two tasks with four different difficulties where the
### correlation is 0.4 for different difficulties of the same task, 0.7 for the same
### difficulty of different tasks, and 0.28 for different difficulties of different tasks
R = fill(0.4, 8, 8)
R[5:8, 1:4] .= 0.28; R[1:4, 5:8] .= 0.28
for i in 1:4
    R[i, 4 + i] = 0.7; R[4 + i, i] = 0.7
end
for i in 1:8; R[i, i] = 1.0; end
labs = [string(a, ".", b) for a in 1:2 for b in 1:4]   # Julia: stands in for rownames(R) <- colnames(R) <- ...
@rec "L120" R

### construct an approximate V matrix accounting for the use of shared groups and
### for correlations among tasks/difficulties as specified in the R matrix above
V = vcalc(dat.vi, study; grp1=dat.group1, grp2=dat.group2, w1=dat.n_sz, w2=dat.n_hc, obs=td, rho=(mat=R, names=labs))
Vs = blsplit(V; cluster=study).items
@rec "L127" cov2cor(Vs[3])    # study with multiple SZ groups and a single HC group
@rec "L128" cov2cor(Vs[6])    # study with two task types and multiple difficulties
@rec "L129" cov2cor(Vs[12])   # study with multiple difficulties for the same task
@rec "L130" cov2cor(Vs[24])   # study with separate rows for males and females
@rec "L131" cov2cor(Vs[29])   # study with separate rows for three genotypes
