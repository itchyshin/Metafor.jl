# J28: print(<matreg>, digits=2), print(summary(<matreg>), digits=2), print(confint(<matreg>), digits=2) text from live R 5.3-4
suppressMessages(library(metafor))
cmat <- matrix(c(1, 0.4, 0.3, 0.4, 1, 0.2, 0.3, 0.2, 1), 3, 3)
Vc <- diag(c(0.02, 0.03, 0.025, 0.01, 0.015, 0.012))[1:3,1:3]
out <- list()
cap <- function(x, ...) paste(capture.output(print(x, ...)), collapse = "\n")
for (nm in c("n", "V")) {
  mr <- if (nm == "n") matreg(1, 2:3, R=cmat, n=50) else matreg(1, 2:3, R=cmat, V=Vc[1:3,1:3] * 0 + diag(c(0.02,0.03,0.025)))
  for (dg in c(2, 3)) {
    out[[paste0(nm, "_", dg)]] <- list(
      print = cap(mr, digits=dg), summary = cap(summary(mr), digits=dg), confint = cap(confint(mr), digits=dg))
  }
  out[[paste0(nm, "_default")]] <- list(print = cap(mr), summary = cap(summary(mr)), confint = cap(confint(mr)))
}
writeLines(jsonlite::toJSON(out, auto_unbox=TRUE, pretty=TRUE), "oracle-j28-matreg-digits.json")
