# SPDX-License-Identifier: GPL-2.0-only
# Fresh R cases (metafor 5.3-4) for the Julia items of the defect sweep (planning/overnight/SWEEP-FINAL.md) fixed in
# JLFIX10:
#   JL-1  rma.mv(control=list(optimizer="optim", optmethod="BFGS")): R's vmmin()
#   JL-2  hatvalues() and rstandard() of an rma.mv fit with weights given via W
#   JL-3  the order of factor levels of a character variable (R's sort() in the locale of this R session; the locale
#         is recorded in the JSON)
#   JL-19 selmodel() of a REML fit with moderators: names of the coefficients after the ML refit
# Run from this folder:  ORACLE_LIB=/path/to/Rlib-5.3-4 Rscript make_jlfix10b.R
.libPaths(c(Sys.getenv("ORACLE_LIB"), .libPaths()))
suppressMessages(library(metafor)); stopifnot(as.character(packageVersion("metafor")) == "5.3.4")
suppressMessages(library(jsonlite))
num <- function(v) lapply(as.numeric(v), function(z) if (is.nan(z)) "NaN" else if (is.na(z)) NULL else if (is.infinite(z)) (if (z > 0) "Inf" else "-Inf") else z)
txt <- function(x) capture.output(print(x))
out <- list(version=as.character(packageVersion("metafor")), collate=Sys.getlocale("LC_COLLATE"), icu=capabilities("ICU"))

# JL-1
dk <- dat.konstantopoulos2011
out$data <- list(dk=list(yi=num(dk$yi), vi=num(dk$vi), year=num(dk$year), district=num(dk$district), school=num(dk$school)))
mvf <- function(r) list(beta=num(r$beta), se=num(r$se), sigma2=num(r$sigma2), QM=num(r$QM), ll=num(logLik(r)))
bk <- dat.berkey1998
V <- vcalc(vi, cluster=trial, obs=outcome, rvars=c(v1i, v2i), data=bk)
out$data$bk <- list(yi=num(bk$yi), vi=num(bk$vi), trial=num(bk$trial), outcome=as.character(bk$outcome), V=lapply(seq_len(nrow(V)), function(i) num(V[i, ])))
out$vmmin <- list(
   dk_year = mvf(rma.mv(yi, vi, mods=~year, random=~1|district/school, data=dk, control=list(optimizer="optim", optmethod="BFGS"))),
   dk_int  = mvf(rma.mv(yi, vi, random=~1|district/school, data=dk, control=list(optimizer="BFGS"))),
   bk_un   = c(mvf(r <- rma.mv(yi, V, mods=~outcome - 1, random=~outcome|trial, struct="UN", data=bk,
                         control=list(optimizer="optim", optmethod="BFGS"))), list(tau2=num(r$tau2), rho=num(r$rho))))

# JL-2
w <- 1 / (dk$vi + 0.05)
mw <- rma.mv(yi, vi, mods=~year, random=~1|district/school, data=dk, W=w)
Wm <- diag(w); Wm[1, 2] <- Wm[2, 1] <- 0.5 * sqrt(w[1] * w[2])
mwm <- rma.mv(yi, vi, random=~1|district/school, data=dk, W=Wm)
rs <- function(r) list(resid=num(r$resid), se=num(r$se), z=num(r$z))
out$hatW <- list(w=num(w),
   hat_vec = num(hatvalues(mw)), rstd_vec = rs(rstandard(mw)),
   hat_mat = num(hatvalues(mwm)), rstd_mat = rs(rstandard(mwm)),
   hat_plain = num(hatvalues(rma.mv(yi, vi, mods=~year, random=~1|district/school, data=dk))))

# JL-3
x <- c("Banana", "apple", "banana", "Apple", "_x", "a b", "ab", "A", "b10", "b9", "éclair", "eclair", "Zeta", "zeta",
       "1a", "10", "9", "a-b", "a_b", "B", "a-c", "a c", "a.c", "aB", "Ab", "AB", "ab1", "ab_", "a$", "a~", "a+", "a(", "a#",
       "a/", "a1", "a0", "Group 1", "group 2", "Group10", "group1", "x", "X", "ÄB", "Ä", "Á", "Àb", "ab ",
       "Ab ", "a,b", "a;b", "a:b", "a!b", "a?b", "a'b", "a\"b", "a)b", "a[b", "a]b", "a{b", "a}b", "a@b", "a*b", "a\\b",
       "a&b", "a%b", "a`b", "a^b", "a<b", "a=b", "a>b", "a|b", "low", "Low", "LOW", "lower", "über", "uber", "Uber",
       "ñ", "n", "o", "control", "Control", "treatment", "Treatment A", "treatment a", "treatment-b")
out$collate_sorted <- sort(x)
eb <- escalc(measure="RR", ai=tpos, bi=tneg, ci=cpos, di=cneg, data=dat.bcg)
grp <- c("apple", "Banana", "cherry", "apple", "Banana", "cherry", "apple", "Banana", "cherry", "apple", "Banana", "cherry", "Apple")
out$data$eb <- list(yi=num(eb$yi), vi=num(eb$vi), grp=grp)
rg <- rma(yi, vi, mods=~grp, data=eb)
out$factor <- list(coef=num(coef(rg)), names=names(coef(rg)), text=txt(rg),
   levels=levels(factor(grp)))

# JL-19
bd <- dat.bangertdrowns2004
bd <- bd[!is.na(bd$length) & !is.na(bd$grade), ]
out$data$bd <- list(yi=num(bd$yi), vi=num(bd$vi), length=num(bd$length), grade=num(bd$grade))
s19 <- selmodel(rma(yi, vi, mods=~length + factor(grade), data=bd), type="stepfun", steps=c(0.05, 1))
out$selnames <- list(names=rownames(s19$beta), beta=num(s19$beta), text=txt(s19))

writeLines(toJSON(out, auto_unbox=TRUE, digits=NA, null="null", pretty=TRUE), "oracle-jlfix10b.json")
