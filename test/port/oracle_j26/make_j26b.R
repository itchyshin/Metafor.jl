# Oracle for runtests_j26_predict_un_matrix.jl (R 4.6 / metafor 5.3-4): as.matrix() / as.data.frame() of predict() of an rma.mv UN fit.
suppressPackageStartupMessages({library(metafor); library(jsonlite)})
d <- dat.berkey1998
V <- vcalc(v1i, cluster=author, type=outcome, rho=0.5, data=d)
x <- rma.mv(yi, V, mods=~0+outcome, random=~outcome|trial, struct="UN", data=d)
cases <- list(default=predict(x), newmods=predict(x, newmods=diag(2)),
              newmods_lev=predict(x, newmods=diag(2), tau2.levels=c("PD","AL")))
mat <- function(p) { m <- as.matrix(p); list(chr=is.character(m), dim=dim(m), rownames=rownames(m), colnames=colnames(m),
  data=if (is.character(m)) as.character(m) else as.numeric(m)) }
dfr <- function(p) { f <- as.data.frame(p); list(names=names(f), tau2=if (!is.null(f$tau2.level)) as.character(f$tau2.level) else NULL) }
out <- list(yi=d$yi, v1i=d$v1i, v2i=d$v2i, trial=d$trial, author=d$author, outcome=d$outcome,
            mat=lapply(cases, mat), df=lapply(cases, dfr), beta=as.numeric(coef(x)), tau2=x$tau2, rho=x$rho)
write(toJSON(out, auto_unbox=TRUE, digits=NA, null="null", na="null"), "oracle-j26b.json")
