using Metafor
const MP = Metafor
include(joinpath(@__DIR__, "data.jl"))   # yi, vi, ablat, yrc as in data-jl-argsweep.json of the sweep (15 significant digits)
dat = (yi=yi[1:6], vi=vi[1:6], ablat=ablat[1:6])
u = MP.rma_uni(yi[1:6], vi[1:6]; scale="~ ablat", data=dat)
MP.set_seed(1234)
p = MP.permutest(u; exact=true)
open("port-plot-permutest-ls-bc7f90fe.txt", "w") do io
    for (k, v) in (("alpha2", p["alpha.perm"][:, 2]), ("alpha1", p["alpha.perm"][:, 1]), ("QS", vec(p["QS.perm"])), ("zval2", p["zval.alpha.perm"][:, 2]))
        println(io, k, "\t", join(repr.(Float64.(v)), " "))
    end
end
tr = MP.plot_permutest(p; draw=false, alpha=2)
println(typeof(tr))
