using Metafor
const MP = Metafor
include("port-att-data.jl")   # yi, vi, ablat, yrc as in data-jl-argsweep.json of the sweep (15 significant digits)
dat = (yi=yi, vi=vi, ablat=ablat, yrc=yrc)
u = MP.rma_uni(yi, vi; scale="~ ablat + yrc", data=dat)
MP.set_seed(1234)
p = MP.permutest(u; iter=10, att=2)
println(typeof(p))
for k in sort(collect(string.(p isa AbstractDict ? keys(p) : propertynames(p))))
    v = p isa AbstractDict ? p[k] : getproperty(p, Symbol(k))
    (v isa Number || v isa AbstractArray{<:Number}) && println(k, " ", repr(v))
end
