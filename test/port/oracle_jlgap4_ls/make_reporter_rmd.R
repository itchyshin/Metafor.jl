# JLGAP4-ls: real-R oracle (metafor 5.3-4) for the R Markdown file written by reporter() (intercept-only models).
# Simulated data only (seeds 8101 to 8108, not used before). Rendering is not needed: the .rmd is written first.
# Run: Rscript make_reporter_rmd.R   (writes reporter_rmd.json)
.libPaths(c("/Users/z3437171/metafor-work/Rlib-5.3-4", .libPaths()))
suppressMessages(library(metafor)); stopifnot(as.character(packageVersion("metafor")) == "5.3.4")
library(jsonlite)
sim <- function(seed, k, mu, tau, nl=NULL) {
  set.seed(seed); vi <- runif(k, 0.005, 0.15); yi <- rnorm(k, mu, sqrt(tau^2 + vi))
  list(yi=round(yi, 4), vi=round(vi, 4))
}
cs <- list(
  list(id="r1", seed=8101, k=14, mu=0.30, tau=0.20, args=list(method="REML")),
  list(id="r2", seed=8102, k=9,  mu=-0.25, tau=0.30, args=list(method="DL", test="knha")),
  list(id="r3", seed=8103, k=21, mu=0.05, tau=0.00, args=list(method="FE")),
  list(id="r4", seed=8104, k=11, mu=0.40, tau=0.15, args=list(method="ML", level=90), rep=list(forest=FALSE)),
  list(id="r5", seed=8105, k=30, mu=0.10, tau=0.35, args=list(method="PM"), rep=list(funnel=FALSE, footnotes=TRUE)),
  list(id="r6", seed=8106, k=16, mu=0.50, tau=0.10, args=list(method="HE"), rep=list(forest="cex=0.8", funnel="level=c(90,95)")),
  list(id="r7", seed=8107, k=12, mu=0.35, tau=0.25, args=list(method="EB"), rep=list(format="word_document"), measure="SMD", name="resA", fname="myrep"),
  list(id="r8", seed=8108, k=18, mu=-0.10, tau=0.40, args=list(method="SJ", test="knha"), rep=list(format="pdf_document"), measure="ZCOR", slab=TRUE),
  list(id="r9", seed=8109, k=8, mu=0.60, tau=0.05, args=list(method="EE"), measure="RR"),
  list(id="r10", seed=8110, k=13, mu=0.20, tau=0.20, args=list(method="HS"), measure="OR"),
  list(id="r11", seed=8111, k=17, mu=0.00, tau=0.30, args=list(method="REML", level=99), rep=list(digits=3)),
  list(id="r12", seed=8112, k=10, mu=0.55, tau=0.20, args=list(method="CE"), measure="MD"))

## extra cases chosen by scanning seeds so that every branch of the text is hit (outliers 1/2/3+, large weights 1/2/3+,
## influential 1/2/3+, the four rank/regression outcomes, the three Q-test bands, tau^2 = 0 without prediction interval)
feat <- function(res) {
  k <- res$k; crit <- qnorm(res$level/(2*k), lower.tail=FALSE); inf <- influence(res)
  nout <- sum(abs(inf$inf$rstudent) >= crit, na.rm=TRUE)
  ci <- inf$inf$cook.d; ninf <- sum(ci > median(ci, na.rm=TRUE) + 6*IQR(ci, na.rm=TRUE), na.rm=TRUE)
  nw <- sum(weights(res)/100 >= 3/k)
  rt <- suppressWarnings(ranktest(res))$pval; rg <- regtest(res)$pval
  q <- if (res$QEp > 0.10) "q>.10" else if (res$QEp > 0.05) "q.05-.10" else "q<=.05"
  c(paste0("out", min(nout, 3)), paste0("inf", min(ninf, 3)), paste0("wt", min(nw, 3)),
    paste0("rk", rt <= 0.05, "-rg", rg <= 0.05), q, if (res$tau2 > 0) "tau2>0" else "tau2=0")
}
seen <- character(); extra <- list()
for (sd in 9001:9700) {
  set.seed(sd); k <- sample(8:26, 1); vi <- runif(k, 0.004, 0.2); if (sd %% 3 == 0) vi[1:2] <- 0.0008
  gam <- sample(c(0, 0, 2.5, -3), 1); tau <- sample(c(0, 0.1, 0.3), 1)
  yi <- 0.2 + gam*sqrt(vi) + rnorm(k, 0, sqrt(tau^2 + vi)); if (sd %% 4 == 0) yi[sample(k, sample(1:3, 1))] <- yi[1] + sample(c(-1, 1), 1)*runif(1, 1, 2)
  yi <- round(yi, 4); vi <- round(vi, 4); dat <- data.frame(yi=yi, vi=vi)
  res <- try(suppressWarnings(rma(yi, vi, data=dat, method="REML")), silent=TRUE); if (inherits(res, "try-error")) next
  f <- try(suppressWarnings(feat(res)), silent=TRUE); if (inherits(f, "try-error")) next; new <- setdiff(f, seen)
  if (length(new)) { seen <- c(seen, new); extra[[length(extra)+1]] <- list(id=paste0("x", sd), yi=yi, vi=vi, tags=paste(new, collapse=" ")) }
}
cat("extra cases:", length(extra), " tags:", paste(sort(seen), collapse=" "), "\n")
for (e in extra) cs[[length(cs)+1]] <- list(id=e$id, seed=NA, k=length(e$yi), args=list(method="REML"), yi=e$yi, vi=e$vi, tags=e$tags)
out <- list(meta=list(R=R.version.string, metafor=as.character(packageVersion("metafor"))), cases=list())
for (cc in cs) {
  d <- if (!is.null(cc$yi)) list(yi=cc$yi, vi=cc$vi) else sim(cc$seed, cc$k, cc$mu, cc$tau)
  slab <- if (isTRUE(cc$slab)) paste0("Study ", LETTERS[seq_len(cc$k)], " (", 2000 + seq_len(cc$k), ")") else NULL
  dat <- data.frame(yi=d$yi, vi=d$vi); if (!is.null(slab)) dat$slab <- slab
  if (!is.null(cc$measure)) attr(dat$yi, "measure") <- cc$measure
  a <- c(list(yi=quote(yi), vi=quote(vi), data=quote(dat)), cc$args); if (!is.null(slab)) a$slab <- quote(slab)
  res <- eval(as.call(c(list(as.name("rma")), a)))
  td <- tempfile("rep"); dir.create(td)
  nm <- if (is.null(cc$name)) "res" else cc$name
  assign(nm, res)
  ra <- c(list(as.name("reporter"), as.name(nm)), list(dir=td, open=FALSE, verbose=FALSE), cc$rep); if (!is.null(cc$fname)) ra$filename <- cc$fname
  r <- try(suppressWarnings(suppressMessages(eval(as.call(ra)))), silent=TRUE)
  files <- list.files(td, pattern="[.]rmd$", full.names=TRUE)
  rmd <- if (length(files)) readLines(files[1], warn=FALSE) else NULL
  callstr <- paste(trimws(capture.output(res$call), which="left"), collapse="")
  out$cases[[length(out$cases)+1]] <- list(id=cc$id, yi=d$yi, vi=d$vi, slab=slab, measure=cc$measure, args=cc$args, rep=cc$rep, name=cc$name,
       fname=cc$fname, call=callstr, tmpdir=td, rmd=rmd, rerror=if (inherits(r, "try-error")) conditionMessage(attr(r, "condition")) else NULL,
       rmdfile=if (length(files)) basename(files[1]) else NULL)
}
write(toJSON(out, auto_unbox=TRUE, digits=NA, null="null"), "reporter_rmd.json")
cat("done\n")
