# Oracle for runtests_j31_matreg_deep.jl (lane jl-matreg-deep-13dec), live R metafor 5.3-4 / Matrix 1.7-5.
# Run from this folder: R_LIBS_SITE= R_LIBS=/Users/z3437171/metafor-work/Rlib-5.3-4 Rscript make-oracle.R
# Numbers are written as C99 hex floats (sprintf %a), so the oracle carries R's exact bits.
suppressMessages({library(metafor); library(Matrix); library(jsonlite)})
stopifnot(as.character(packageVersion("metafor")) == "5.3.4")
hx <- function(v) sprintf("%a", as.vector(v))
# the matrix Rbad of the matreg/cor-nearpd case (make-jl-matreg.R, jl-robust-profile-j24): round(cor(A), 6) with three entries set to +-0.99
Rbad <- matrix(unlist(fromJSON("/Users/z3437171/Dropbox/Github Local/metafor-py/planning/w5/jl-robust-profile-j24/oracle-jl-matreg.json",
                                 simplifyVector=FALSE)$mats$Rbad$data), 4)
nm <- c("y","x1","x2","x3"); dimnames(Rbad) <- list(nm, nm)
M2 <- matrix(c(1, .9, -.9, .9, 1, .9, -.9, .9, 1), 3)                                    # 3x3 not PD
M3 <- matrix(c(1,.95,.1,-.8, .95,1,.9,.2, .1,.9,1,.7, -.8,.2,.7,1), 4)                    # 4x4 not PD
np <- function(M) { r <- nearPD(M, corr=TRUE); list(x=hx(M), n=nrow(M), mat=hx(as.matrix(r$mat)), iterations=r$iterations) }
out <- list(R=R.version.string, metafor=as.character(packageVersion("metafor")), Matrix=as.character(packageVersion("Matrix")),
            nearpd=list(rxx_cor_nearpd=np(Rbad[2:4, 2:4]), m2=np(M2), m3=np(M3)))
out$rbad <- hx(Rbad)
w <- character(0)
fit <- withCallingHandlers(suppressMessages(matreg("y", c("x1","x2","x3"), R=Rbad, n=100, nearpd=TRUE)),
                           warning=function(x) { w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning") })
out$fit <- list(beta=hx(fit$tab$beta), sigma2_reml=hx(fit$sigma2.reml), warnings=w,
                summary_print=capture.output(print(summary(fit))), print=capture.output(print(fit)))
# vcalc with nearpd: one cluster of three estimates with rho = -0.6 (compound symmetry, not PD)
vc <- suppressWarnings(vcalc(vi=c(0.1, 0.2, 0.3), cluster=c(1, 1, 1), obs=1:3, rho=-0.6, nearpd=TRUE))
out$vcalc <- list(vi=c(0.1, 0.2, 0.3), rho=-0.6, V=hx(vc))
writeLines(toJSON(out, auto_unbox=TRUE, pretty=TRUE), "oracle.json")
