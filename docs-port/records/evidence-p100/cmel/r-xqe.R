# J3: the design of R's saturated CM.EL fit for tzero (to map its parameters to per-study log odds ratios), and R's study order after drop00.
suppressMessages(library(metafor))
d <- data.frame(ai = c(0, 3, 0, 8, 5, 2), bi = c(20, 17, 25, 12, 15, 18), ci = c(0, 6, 2, 11, 9, 0), di = c(20, 14, 23, 9, 11, 20))
X <- NULL
trace(metafor:::.dnchg, quote(if (ncol(X.fit) > 1 && is.null(X)) { X <<- X.fit; A <<- cbind(ai, bi, ci, di) }), print = FALSE, where = asNamespace("metafor"))
f <- suppressWarnings(rma.glmm(measure = "OR", ai = ai, bi = bi, ci = ci, di = di, data = d, model = "CM.EL"))
print(cbind(A, X))
r <- readRDS("r-endpoints.rds")
for (s in c("default", "r6", "r8")) { h <- r[[paste("tzero", s)]]$H[[2]]; th <- X %*% h$x[1:ncol(X)]; cat(s, "theta_i =", sprintf("%a", th), "\n", sprintf("%.6g", th), "\n") }
for (s in c("default")) { h <- r[[paste("niel", s)]]$H[[2]]; cat("niel H dims", dim(h$h), "\n") }
