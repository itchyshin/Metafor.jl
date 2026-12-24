# Oracle for runtests_deltamethod_gaps22.jl. Run with a fresh R process: Rscript make-dm-gaps22.R <out>
suppressMessages(library(metafor)); con <- file(commandArgs(TRUE)[1], "w")
hx <- function(x) paste(sprintf("%a", as.numeric(x)), collapse = " ")
Vm <- function(p) outer(1:p, 1:p, function(i, j) ifelse(i == j, (4 + i) / 16, (-1)^(i + j) / 64))
emit <- function(id, f) {
  s <- tryCatch(suppressWarnings({ r <- f(); paste("OK", hx(r$tab$se), "|", hx(vcov(r))) }),
                error = function(e) paste("ERR", gsub("\n", " ", conditionMessage(e))))
  cat(id, "\t", s, "\n", sep = "", file = con)
  options(na.action = "na.omit")
}
V1 <- matrix(0.25, 1, 1)
for (o in 1:3) {
  emit(sprintf("pole2d o%d", o), function() deltamethod(c(.5, 1), Vm(2), fun = function(x) c(x[1] / (x[1] - .5), x[2]), order = o))
  emit(sprintf("infvalue o%d", o), function() deltamethod(c(0, 1), Vm(2), fun = function(x) c(1 / x[1], x[2]), order = o))
  emit(sprintf("infvalue3 o%d", o), function() deltamethod(c(0, 1, .5), Vm(3), fun = function(x) c(1 / x[1], x[2] * x[3], x[3] + x[2]), order = o))
  emit(sprintf("bool o%d", o), function() deltamethod(c(.5, 1), Vm(2), fun = function(x) TRUE, order = o))
  emit(sprintf("boolvec o%d", o), function() deltamethod(c(.5, 1), Vm(2), fun = function(x) c(TRUE, FALSE), order = o))
  emit(sprintf("booldep o%d", o), function() deltamethod(c(.5, 1), Vm(2), fun = function(x) x[1] > .5, order = o))
  emit(sprintf("sqrt0 o%d", o), function() deltamethod(0, V1, fun = function(x) sqrt(x[1]), order = o))
  emit(sprintf("sqrt1e-12 o%d", o), function() deltamethod(1e-12, V1, fun = function(x) sqrt(x[1]), order = o))
}
# order 3, several coefficients: the cases of the random battery that were one rounding step off
base <- c(0.5, -1.25, 2, 0.75, -0.375)
fq <- function(x) { p <- length(x); s <- sum(x * x); c(s + prod(x), x[1] / (1 + x[p]^2), sqrt(2 + s)) }
for (p in 2:5) emit(sprintf("grid p%d o3", p), function() deltamethod(base[1:p], Vm(p), fun = fq, order = 3))
close(con)
