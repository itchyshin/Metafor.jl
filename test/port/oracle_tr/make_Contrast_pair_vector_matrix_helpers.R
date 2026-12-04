# SPDX-License-Identifier: GPL-2.0-only
# Golden values for contrmat(), pairmat(), vec2mat() and cmicalc() (metafor 5.3-4, Viechtbauer).
# Simulated data only. Run:
#   Rscript make_Contrast_pair_vector_matrix_helpers.R
# writes Contrast_pair_vector_matrix_helpers.json beside this script.
.libPaths(c("/Users/z3437171/metafor-work/Rlib-5.3-4", .libPaths()))
suppressMessages({library(metafor); library(jsonlite)})
here <- tryCatch(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)))),
                 error=function(e) ".")
set.seed(20261128)

err <- function(expr) tryCatch({ force(expr); NULL }, error=function(e) conditionMessage(e))
mat <- function(m) list(dim=dim(m), rownames=rownames(m), colnames=colnames(m), values=as.numeric(m))
frame <- function(d) list(names=names(d), nrow=nrow(d),
                          cols=lapply(seq_along(d), function(j) { v <- d[[j]]; if (is.factor(v)) as.character(v) else v }))

# ---------------------------------------------------------------- contrmat inputs (simulated)
k <- 12
trt <- c("placebo", "drugA", "drugB", "drugC")
d1 <- data.frame(id=1:k,
                 t1=sample(trt[2:4], k, TRUE),
                 t2=sample(c("placebo","placebo","drugA"), k, TRUE),
                 yi=round(rnorm(k), 4), stringsAsFactors=FALSE)
d1$t2[d1$t1 == d1$t2] <- "placebo"
d1$t1[d1$t1 == d1$t2] <- "drugC"
# numeric groups: sorting is on the character levels ("10" < "2")
d2 <- data.frame(g1=c(1, 2, 10, 2, 10, 3), g2=c(3, 3, 3, 1, 1, 10))
# factors with identical levels (one unused); ties in table(grp2)
lv <- c("zeta", "alpha", "mid", "unused")
d3 <- data.frame(a=factor(c("zeta","alpha","mid","alpha"), levels=lv),
                 b=factor(c("mid","mid","zeta","zeta"), levels=lv))
# names needing make.names / shorten
d4 <- data.frame(x=c("treat one", "treat two", "2nd arm", "treat one"),
                 y=c("2nd arm", "2nd arm", "treat two", "treat two"), stringsAsFactors=FALSE)

ctr <- list(
  default      = list(data="d1", args=list(grp1="t1", grp2="t2")),
  partial_name = list(data="d1", args=list(grp1="t1", grp2="t2", last="drugA")),
  last_partial = list(data="d1", args=list(grp1=2, grp2=3, last="drugB")),
  last_na      = list(data="d1", args=list(grp1="t1", grp2="t2", last=NA)),
  no_append    = list(data="d1", args=list(grp1="t1", grp2="t2", append=FALSE)),
  shorten      = list(data="d1", args=list(grp1="t1", grp2="t2", shorten=TRUE)),
  shorten_min4 = list(data="d1", args=list(grp1="t1", grp2="t2", shorten=TRUE, minlen=4)),
  numeric_grp  = list(data="d2", args=list(grp1="g1", grp2="g2")),
  numeric_last = list(data="d2", args=list(grp1=1, grp2=2, last="2")),
  factor_same  = list(data="d3", args=list(grp1="a", grp2="b")),
  factor_last  = list(data="d3", args=list(grp1="a", grp2="b", last="u", append=FALSE)),
  makenames    = list(data="d4", args=list(grp1="x", grp2="y")),
  nocheck      = list(data="d4", args=list(grp1="x", grp2="y", check=FALSE)),
  shorten_nm   = list(data="d4", args=list(grp1="x", grp2="y", shorten=TRUE, minlen=1))
)
ctr_err <- list(
  no_grp1     = list(data="d1", args=list(grp2="t2")),
  bad_grp1    = list(data="d1", args=list(grp1="zz", grp2="t2")),
  ambig_grp1  = list(data="d1", args=list(grp1="t", grp2="t2")),
  pos_grp2    = list(data="d1", args=list(grp1="t1", grp2=9)),
  bad_last    = list(data="d1", args=list(grp1="t1", grp2="t2", last="drug")),
  len_last    = list(data="d1", args=list(grp1="t1", grp2="t2", last=c("drugA","drugB")))
)
dl <- list(d1=d1, d2=d2, d3=d3, d4=d4)
ctr_out <- lapply(ctr, function(cs) {
  X <- do.call(contrmat, c(list(data=dl[[cs$data]]), cs$args))
  if (is.data.frame(X)) list(type="frame", value=frame(X)) else list(type="matrix", value=mat(X))
})
ctr_err_out <- lapply(ctr_err, function(cs) err(do.call(contrmat, c(list(data=dl[[cs$data]]), cs$args))))
d5 <- d1; d5$t1[3] <- NA
ctr_err_out$na_grp1 <- err(contrmat(d5, grp1="t1", grp2="t2"))

# ---------------------------------------------------------------- pairmat inputs (simulated)
kp <- 20
pd <- data.frame(yi=round(rnorm(kp, 0.2, 0.3), 4), vi=round(runif(kp, 0.02, 0.1), 4),
                 x1=round(rnorm(kp), 4), x2=round(rnorm(kp), 4), x3=round(rnorm(kp), 4), z12=round(rnorm(kp), 4))
f_int <- rma(yi, vi, mods = ~ x1 + x2 + x3 + z12, data=pd)
f_noint <- rma(yi, vi, mods = ~ x1 + x2 + x3 - 1, data=pd)
f_io <- rma(yi, vi, data=pd)
pm <- list(
  btt_234      = list(fit="int",   btt=2:4),
  btt_unsorted = list(fit="int",   btt=c(4, 2, 2.2, 5)),
  btt_negative = list(fit="int",   btt=-1),
  btt_regex    = list(fit="int",   btt="x[12]"),
  btt_regex2   = list(fit="int",   btt="[13]"),
  btt_fixed    = list(fit="int",   btt="x", fixed=TRUE),
  btt_regexdot = list(fit="int",   btt="x."),
  btt2         = list(fit="int",   btt=2:4, btt2=2:4),
  btt2_str     = list(fit="int",   btt=c(2, 5), btt2="z"),
  noint        = list(fit="noint", btt=1:3),
  noint_btt2   = list(fit="noint", btt=c(1, 3), btt2=2)
)
fl <- list(int=f_int, noint=f_noint, io=f_io)
pm_out <- lapply(pm, function(cs) {
  args <- list(x=fl[[cs$fit]], btt=cs$btt)
  if (!is.null(cs$btt2)) args$btt2 <- cs$btt2
  if (!is.null(cs$fixed)) args$fixed <- cs$fixed
  mat(do.call(pairmat, args))
})
pm_err_out <- list(
  int_only   = err(pairmat(f_io, btt=1)),
  single     = err(pairmat(f_int, btt=2)),
  no_btt     = err(pairmat(f_int)),
  nonexist   = err(pairmat(f_int, btt=9)),
  mix        = err(pairmat(f_int, btt=c(-1, 2))),
  nomatch    = err(pairmat(f_int, btt="w")),
  fixed_nomatch = err(pairmat(f_int, btt="x.", fixed=TRUE))
)
fitinfo <- lapply(fl, function(f) list(p=f$p, int_incl=f$int.incl, int_only=f$int.only, colnames=colnames(f$X)))

# ---------------------------------------------------------------- vec2mat
vm <- list(
  r3          = list(x=c(0.3, 0.5, 0.2)),
  r4_dimnames = list(x=round(runif(6, -0.5, 0.8), 4), dimnames=c("a","b","c","d")),
  diag3       = list(x=c(1, 0.4, 0.2, 2, 0.1, 3), diag=TRUE),
  diag_corr   = list(x=c(1, 0.4, 0.2, 2, 0.1, 3), diag=TRUE, corr=TRUE),
  nocorr      = list(x=c(0.3, 0.5, 0.2), corr=FALSE),
  one         = list(x=0.7),
  diag1       = list(x=5, diag=TRUE)
)
vm_out <- lapply(vm, function(cs) mat(do.call(vec2mat, cs)))
vm_err_out <- list(
  len4    = err(vec2mat(1:4)),
  diag_len4 = err(vec2mat(1:4, diag=TRUE)),
  dimn    = err(vec2mat(c(0.3, 0.5, 0.2), dimnames=c("a","b")))
)

# ---------------------------------------------------------------- cmicalc
mi <- c(0.5, 1, 1.5, 2, 3, 7.3, 20, 150, NA)
cm <- list(exact=list(method="exact"), approx=list(method="approx"), partial_ap=list(method="ap"),
           partial_e=list(method="e"), true=list(method=TRUE), false=list(method=FALSE))
cm_out <- lapply(cm, function(cs) cmicalc(mi, method=cs$method))
cm_out$default <- cmicalc(mi)
cm_out$scalar <- cmicalc(10)
cm_err_out <- list(bad=err(cmicalc(mi, method="foo")), empty=err(cmicalc(mi, method="")))

res <- list(
  r_version=paste0("R ", R.version$major, ".", R.version$minor, "; metafor ", as.character(packageVersion("metafor"))),
  inputs=list(contrmat=list(data=lapply(dl, frame), d3_levels=lv, cases=ctr, error_cases=ctr_err),
              pairmat=list(data=frame(pd), fits=fitinfo, cases=pm),
              vec2mat=list(cases=vm), cmicalc=list(mi=mi, cases=cm)),
  outputs=list(contrmat=ctr_out, contrmat_errors=ctr_err_out,
               pairmat=pm_out, pairmat_errors=pm_err_out,
               vec2mat=vm_out, vec2mat_errors=vm_err_out,
               cmicalc=cm_out, cmicalc_errors=cm_err_out)
)
out <- file.path(here, "Contrast_pair_vector_matrix_helpers.json")
writeLines(toJSON(res, auto_unbox=TRUE, digits=NA, null="null", na="string", pretty=TRUE), out)
cat("wrote", out, "\n")
