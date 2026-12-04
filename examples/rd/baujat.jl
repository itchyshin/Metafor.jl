# Examples of R help page baujat (metafor 5.3-4), translated to Julia.
# @rec "L<n>" obj records the numbers of the R expression on line <n> of the Rd example (see _harness/rdrec.jl).
# Graphics only (R recorded no numbers for this topic): baujat() returns the recorded trace (draw=false avoids rendering).
using Metafor
include(joinpath(@__DIR__, "_harness", "rdrec.jl"))

### copy data from Pignon et al. (2000) into 'dat'
dat = load_dataset("dat.pignon2000")

### calculate estimated log hazard ratios and sampling variances
yi = Float64.(dat.OmE) ./ Float64.(dat.V)
vi = 1 ./ Float64.(dat.V)

### meta-analysis based on all 65 trials
res = rma(yi, vi; method="EE", slab=String.(dat.trial))

### create Baujat plot
@step "L19" baujat(res; draw=false)

### some variations of the plotting symbol
@step "L22" baujat(res; symbol=19, draw=false)
@step "L23" baujat(res; symbol="slab", draw=false)

### label only a selection of the more 'extreme' points
# the returned trace is a plain vector of calls, so the text() labels of the R example cannot be added to it
@step "L26" begin
    sav = baujat(res; symbol=19, xlim=[0, 20], draw=false)
    keep = (sav.x .>= 10) .| (sav.y .>= 0.10)
    sav.slab[keep]
end
@rec "DONE" nothing   # R recorded no numbers; this only (re)creates the output file so that errors are visible
