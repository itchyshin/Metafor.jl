# R 4.6.0, metafor 5.3-4. Values of runtests_regtest_lm_ro22.jl (effects, qraux, coefficients and z value of regtest(model = "lm"), hexadecimal doubles).
suppressMessages(library(metafor)); options(na.action="na.omit")
h <- function(v) paste(sprintf("%a", as.numeric(v)), collapse=" ")
cs <- list(list(c(-0.90625,-1.125), c(3.0517578125e-05,4.57763671875e-05), "DL"),
           list(c(0.4990234375,0.5009765625,0.4990234375,0.5009765625), c(0.4375,0.125,0.4375,0.125),"HSk"))
for (i in 1:2) { cc <- cs[[i]]
  x <- if (i==2) { x1<-c(-2,-1.375,1.75,1.1875); suppressWarnings(rma(cc[[1]],cc[[2]],mods=cbind(x1,x2=2*x1),method=cc[[3]])) } else rma(cc[[1]],cc[[2]],method=cc[[3]])
  r <- suppressWarnings(regtest(x, model="lm", predictor="sei")); f <- r$fit
  cat("case",i,"\n effects", h(f$effects), "\n qraux", h(f$qr$qraux), "\n qr", h(f$qr$qr), "\n pivot", f$qr$pivot, "rank", f$rank, "\n coef", h(f$coefficients), "\n zval", h(r$zval), "\n")
}

h <- function(v) paste(sprintf("%a", as.numeric(v)), collapse=" ")
yi <- c(.5,.8,.1,.9,.4,.7); vi <- c(.0625,.25,.125,.5,.0625,.1875)
for (md in c("sei","vi","ninv")) { mods <- switch(md, sei=cbind(sqrt(vi)), vi=cbind(vi), ninv=cbind(1/sqrt(vi))) 
 x <- suppressWarnings(rma(yi, vi, mods=mods, method="DL"))
 for (pr in c("sei","vi")) { r <- tryCatch(suppressWarnings(regtest(x, model="lm", predictor=pr)), error=function(e) NULL)
  if (is.null(r)) { cat(md,pr,"ERR\n"); next }
  f <- r$fit; cat(md,pr,"\n effects", h(f$effects), "\n qraux", h(f$qr$qraux), "\n pivot", f$qr$pivot, "rank", f$rank, "\n qr", h(f$qr$qr), "\n coef", h(f$coefficients), "\n zval", h(r$zval), "\n") } }
