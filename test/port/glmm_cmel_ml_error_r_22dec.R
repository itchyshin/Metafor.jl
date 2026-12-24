# R 4.6.0, metafor 5.3-4 reference for test/port/runtests_glmm_cmel_ml_error.jl
options(na.action="na.omit"); library(metafor)
r <- try(rma.glmm(ai=c(1,9), bi=c(4,41), ci=c(1,0), di=c(4,5), measure="OR", model="CM.EL", method="ML",
                  mods=cbind(c(0,1)), intercept=FALSE, add=0.1, to="none"), silent=TRUE)
cat(conditionMessage(attr(r, "condition")), "\n")
# Cannot fit ML model (set 'verbose=TRUE' to obtain further details).
# (with verbose=TRUE: integrate() stops with "non-finite function value" inside nlminb(), caught by try())
