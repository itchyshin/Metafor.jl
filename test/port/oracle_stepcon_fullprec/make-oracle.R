# SPDX-License-Identifier: GPL-2.0-only
# Full-precision oracle for selmodel(type = "stepcon") with the default optimizer (Rsolnp), 22 December 2026.
# Every stepcon case of oracle_jlfix15 (make_jlfix15_stepcon.R) that R fits is run on two forms of the same data:
#   full : the doubles R holds (escalc() output or the dataset columns), the form the jlfix15 oracle was fitted on;
#   s15  : the doubles a reader gets from the 15-digit text stored in oracle-jlfix15-stepcon.json (inputs-s15.tsv,
#          written in hexadecimal by make-inputs.jl), the form the jlfix15 test feeds to the port.
# Inputs and results are written in hexadecimal (%a), so R and the port work on bit-identical doubles.
# Run on macOS arm64 from this folder: Rscript make-oracle.R   (R 4.6.0, metafor 5.3-4, Rsolnp 2.0.1) -> oracle.tsv
suppressMessages(library(metafor)); stopifnot(as.character(packageVersion("metafor")) == "5.3.4")
stopifnot(as.character(packageVersion("Rsolnp")) == "2.0.1")
hx <- function(v) paste(ifelse(is.na(v), "NA", sprintf("%a", as.numeric(v))), collapse = " ")
dat <- list()
d <- dat.hackshaw1998; dat$hack <- data.frame(yi=d$yi, vi=d$vi)
d <- dat.bangertdrowns2004; d <- d[!is.na(d$yi), ]; dat$bd <- data.frame(yi=d$yi, vi=d$vi)
d <- dat.baskerville2012; dat$bask <- data.frame(yi=d$smd, vi=d$se^2)
d <- escalc(measure="ZCOR", ri=ri, ni=ni, data=dat.mcdaniel1994); d <- d[!is.na(d$yi), ]; dat$mcd <- data.frame(yi=as.numeric(d$yi), vi=d$vi)
d <- escalc(measure="ZCOR", ri=ri, ni=ni, data=dat.molloy2014); dat$mol <- data.frame(yi=as.numeric(d$yi), vi=d$vi)
d <- escalc(measure="RR", ai=tpos, bi=tneg, ci=cpos, di=cneg, data=dat.bcg); dat$bcg <- data.frame(yi=as.numeric(d$yi), vi=d$vi, ablat=d$ablat)
d <- dat.raudenbush1985; dat$raud <- data.frame(yi=d$yi, vi=d$vi)
s15 <- list()
for (l in strsplit(readLines("inputs-s15.tsv"), "\t")) s15[[l[1]]][[l[2]]] <- as.numeric(strsplit(l[3], " ")[[1]])   # hexadecimal: exact
s15 <- lapply(s15, as.data.frame)
C <- list(
   list(id="hack3", d="hack", args=list(type="stepcon", steps=c(0.025, 0.5, 1))),
   list(id="bd4", d="bd", args=list(type="stepcon", steps=c(0.025, 0.10, 0.50, 1))),
   list(id="bask2", d="bask", args=list(type="stepcon", steps=c(0.05, 1))),
   list(id="mcd4", d="mcd", args=list(type="stepcon", steps=c(0.01, 0.05, 0.2, 1))),
   list(id="mol3", d="mol", args=list(type="stepcon", steps=c(0.05, 0.3, 1))),
   list(id="bcgmod", d="bcg", mods=TRUE, args=list(type="stepcon", steps=c(0.05, 0.5, 1), alternative="less")),
   list(id="hack2s", d="hack", args=list(type="stepcon", steps=c(0.05, 0.2, 1), alternative="two.sided")),
   list(id="hackEE", d="hack", method="EE", args=list(type="stepcon", steps=c(0.025, 0.5, 1))),
   list(id="bcgless", d="bcg", args=list(type="stepcon", steps=c(0.05, 0.5, 1), alternative="less")),
   list(id="raud3", d="raud", args=list(type="stepcon", steps=c(0.05, 0.10, 1))),
   list(id="hackREML", d="hack", method="REML", args=list(type="stepcon", steps=c(0.025, 0.5, 1))),
   list(id="hacktau", d="hack", tau2=0.02, args=list(type="stepcon", steps=c(0.025, 0.5, 1))),
   list(id="precdec", d="hack", args=list(type="stepcon", steps=c(0.025, 0.5, 1), prec="sei", decreasing=TRUE)),
   list(id="nosteps", d="hack", args=list(type="stepcon")),
   list(id="delta2fix", d="bd", args=list(type="stepcon", steps=c(0.025, 0.10, 0.50, 1), delta=c(NA, 0.8, NA, NA))))
out <- c(paste0("# ", R.version.string, " ", R.version$platform, ", metafor ", packageVersion("metafor"), ", Rsolnp ", packageVersion("Rsolnp")),
         "# rows: in <TAB> form <TAB> dataset <TAB> column <TAB> values   |   out <TAB> form <TAB> case <TAB> field <TAB> values")
for (form in c("full", "s15")) {
   src <- if (form == "full") dat else s15
   for (dn in names(dat)) for (col in names(dat[[dn]])) out <- c(out, paste("in", form, dn, col, hx(src[[dn]][[col]]), sep = "\t"))
   for (cc in C) {
      D <- src[[cc$d]]; method <- if (is.null(cc$method)) "ML" else cc$method
      x <- if (isTRUE(cc$mods)) rma(yi, vi, mods = ~ ablat, data = D, method = method) else if (is.null(cc$tau2)) rma(yi, vi, data = D, method = method) else rma(yi, vi, data = D, method = method, tau2 = cc$tau2)
      s <- tryCatch(suppressWarnings(do.call(selmodel, c(list(x), cc$args))), error = function(e) e)
      if (inherits(s, "error")) { out <- c(out, paste("out", form, cc$id, "error", conditionMessage(s), sep = "\t")); next }
      for (f in c("beta", "se", "tau2", "delta", "se.delta", "ll")) out <- c(out, paste("out", form, cc$id, f, hx(s[[f]]), sep = "\t"))
      out <- c(out, paste("out", form, cc$id, "rma", hx(c(x$beta, x$tau2)), sep = "\t"))
   }
}
writeLines(out, "oracle.tsv")
