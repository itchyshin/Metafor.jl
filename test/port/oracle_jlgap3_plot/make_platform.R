# SPDX-License-Identifier: GPL-2.0-only
# Two results of R that depend on the platform, computed with base R only, for runtests_jlgap3_plot.jl and
# runtests_smoke_rows.jl. dnorm(), qnorm() and dbinom() are compiled code and their last bit follows the platform (the
# compiler fuses a product and a sum on arm64, and the C library differs).
#   gosh:  the random subsets of gosh(). The three statements of subsets() are the ones of metafor 5.3-4's gosh.rma()
#          (R/gosh.rma.r), with x$p = `p`, x$k = `k` and N.tot = `n`; gosh() then sorts the rows by the number of
#          studies. sample(prob=) sorts the probabilities, so a tie that is broken by the last bit of dbinom() changes
#          every subset drawn after it. Cases: rand.* (runtests_jlgap3_plot.jl), gosh_* (runtests_smoke_rows.jl).
#   shade: addpoly(0.1, sei=0.05, pi.lb=-0.3, pi.ub=0.5 with SE 0.2, predstyle="shade") (case A.fd.shade). metafor
#          colours 10000 rectangles by the density and gives the lightest colour to those whose density equals the
#          smallest one exactly; the two ends are equal in theory. Stored: whether the first and the last density equal
#          the minimum (the statements are those of R/addpoly.default.r).
# Run from this folder on the platform in question:  Rscript make_platform.R
suppressMessages(library(jsonlite))
subsets <- function(k, p, n, seed) {
  set.seed(seed)
  j <- sample(p:k, n, replace=TRUE, prob=dbinom(p:k, k, 0.5))
  incl <- t(sapply(j, function(m) seq_len(k) %in% sample(k, m)))
  incl <- incl[order(rowSums(incl)),,drop=FALSE]
  list(k=k, p=p, n=n, seed=seed, incl=as.vector(incl * 1L))      # column by column
}
G <- list(rand.rD=subsets(19, 1, 250, 2718), rand.rM=subsets(19, 2, 150, 31), rand.eMH=subsets(16, 1, 120, 5),
          rand.ePT=subsets(16, 1, 100, 6), rand.par=subsets(19, 1, 60, 9),
          gosh_reml=subsets(20, 1, 50, 1), gosh_dl=subsets(20, 1, 200, 7), gosh_mods=subsets(20, 3, 30, 3),
          gosh_mh=subsets(10, 1, 40, 2))
crits <- qnorm(c(0.05/2, 1 - 0.05/2), mean=0.1, sd=0.2)
xs <- seq(crits[1], crits[2], length.out=10000)
ys <- dnorm(xs, mean=0.1, sd=0.2)
SH <- list(A.fd.shade=list(ends_min=c(ys[1] == min(ys), ys[10000] == min(ys))))
meta <- list(R=R.version.string, platform=R.version$platform, generator="make_platform.R")
tag <- paste0(tolower(Sys.info()[["sysname"]]), "_", R.version$arch)
writeLines(toJSON(list(meta=meta, gosh=G, shade=SH), auto_unbox=TRUE, digits=NA), paste0("platform-", tag, ".json"))
cat("wrote platform-", tag, ".json\n", sep="")
