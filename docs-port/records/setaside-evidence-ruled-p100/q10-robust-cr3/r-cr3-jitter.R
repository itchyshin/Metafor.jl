# Q10 evidence (robust, M_assmod/CS/vcov=CR3). Copy of the JB 16 Dec 2026 script (julia-jb-16dec/evidence/robust/B1-R-cr3-jitter.R), rerun 20 Dec 2026 by lane jl-p100-ruled. Live R 5.3-4, clubSandwich 0.6.1 (R 4.5 user library, as in the record).
# The case: rma.mv(yi, V, mods = ~deltype, random = ~1 | study/esid, data = dat.assink2016, sigma2 = <estimates of the free fit>), V = vcalc(vi, cluster = study, obs = esid, rho = 0.6);
# robust(f, cluster = study, clubSandwich = TRUE, vcov = "CR3").
# Seed 0: as run. Seeds 1 to 20: every non-integer input of the R call (yi, vi, rho = 0.6, the two sigma2 values) changed by a random relative 1e-12 (R1 recipe).
# Records: stop or return; the text of the error; the smallest reciprocal condition number of the matrices clubSandwich inverts for CR3 (I - H_jj blocks, all clusters).
.libPaths(c("/Users/z3437171/metafor-work/Rlib-5.3-4", .libPaths(), "/Users/z3437171/Library/R/arm64/4.5/library"))
suppressMessages({library(metafor); library(clubSandwich)})
ass0 <- dat.assink2016
f0 <- rma.mv(yi, vcalc(vi, cluster = study, obs = esid, data = ass0, rho = 0.6), mods = ~deltype, random = ~1 | study/esid, data = ass0)
sig <- f0$sigma2
rows <- list()
for (s in 0:20) {
  ass <- ass0; rho <- 0.6; sg <- sig
  if (s > 0) { set.seed(10000 + s); jit <- function(x) x * (1 + 1e-12 * runif(length(x), -1, 1)); ass$yi <- jit(ass$yi); ass$vi <- jit(ass$vi); rho <- jit(rho); sg <- jit(sg) }
  V <- vcalc(vi, cluster = study, obs = esid, data = ass, rho = rho)
  f <- rma.mv(yi, V, mods = ~deltype, random = ~1 | study/esid, data = ass, sigma2 = sg)
  vb <- try(clubSandwich::vcovCR(f, cluster = ass$study, type = "CR3"), silent = TRUE)
  err <- if (inherits(vb, "try-error")) gsub("[\n\t]+", " ", conditionMessage(attr(vb, "condition"))) else ""
  # smallest rcond of the I - H_jj blocks (the matrices CR3 inverts): H = X (X' W X)^-1 X' W with the weight matrix W = V^-1 of the model
  X <- model.matrix(f); W <- chol2inv(chol(f$M)); H <- X %*% solve(t(X) %*% W %*% X) %*% t(X) %*% W
  rc <- sapply(split(seq_len(nrow(X)), ass$study), function(ix) rcond(diag(length(ix)) - H[ix, ix, drop = FALSE]))
  r <- try(robust(f, cluster = ass$study, clubSandwich = TRUE, vcov = "CR3"), silent = TRUE)
  rows[[length(rows) + 1]] <- data.frame(seed = s, outcome = if (inherits(r, "try-error")) "STOP" else "RETURN", robust_error = if (inherits(r, "try-error")) gsub("[\n\t]+", " ", conditionMessage(attr(r, "condition"))) else "",
    vcovCR_error = err, min_rcond_IminusH = signif(min(rc), 6), which_min = names(rc)[which.min(rc)], n_below_eps = sum(rc < .Machine$double.eps), se = if (inherits(r, "try-error")) "" else paste(signif(r$se, 8), collapse = ","))
}
write.table(do.call(rbind, rows), "out/R-cr3-jitter.tsv", sep = "\t", quote = FALSE, row.names = FALSE); cat("done\n")
