# Oracle for test/port/runtests_j30_numderiv.jl: numDeriv::hessian / numDeriv::genD (method "Richardson") on functions
# that R and Julia evaluate with the same IEEE operations (+, -, *, / only), so the Hessian must agree bit for bit.
# Also the call sequence (every evaluated point, in order) and the errors.
# Run: R_LIBS_SITE= R_LIBS=/Users/z3437171/metafor-work/Rlib-5.3-4 Rscript make_j30_numderiv.R   (from this folder)
library(numDeriv)
s17 <- function(v) sprintf("%.17g", v)
FUN <- list(
  quad2 = function(x) (x[1] - 1) * (x[1] - 1) + 3 * x[1] * x[2] + 0.5 * x[2] * x[2],
  quart2 = function(x) x[1] * x[1] * x[1] * x[1] / 7 + x[1] * x[2] * x[2] - 2 * x[2] + 0.25 * x[2] * x[2] * x[2] * x[2],
  rat3 = function(x) 1 / (1 + x[1] * x[1] + 2 * x[2] * x[2] + 0.5 * x[3] * x[3]) + x[1] * x[2] * x[3],
  rosen4 = function(x) { s <- 0; for (i in 1:3) { a <- 1 - x[i]; b <- x[i + 1] - x[i] * x[i]; s <- s + a * a + 100 * b * b }; s },
  one = function(x) (x[1] - 0.3) * (x[1] - 0.3) * (x[1] - 0.3) * (x[1] - 0.3) + 1 / (2 + x[1] * x[1]),
  big = function(x) 1e8 * x[1] * x[1] + x[1] * x[2] / 3 + 1e-6 * x[2] * x[2] * x[2] * x[2]
)
VFUN <- list(
  vec2 = function(x) c(x[1] * x[2], x[1] * x[1] / 3 - x[2], 1 / (1 + x[2] * x[2]))
)
cases <- list(
  list(id = "quad2_default", f = "quad2", x = c(0.7, -1.3), margs = list()),
  list(id = "quad2_r16", f = "quad2", x = c(0.7, -1.3), margs = list(r = 16)),
  list(id = "quart2_r8", f = "quart2", x = c(1.1, 0.45), margs = list(r = 8)),
  list(id = "quart2_r6", f = "quart2", x = c(1.1, 0.45), margs = list(r = 6)),
  list(id = "quart2_zero", f = "quart2", x = c(0, 0.45), margs = list(r = 16)),
  list(id = "quart2_tiny", f = "quart2", x = c(1e-6, -2e-5), margs = list()),
  list(id = "rat3_r16", f = "rat3", x = c(-0.75381050909648728, -1.1659230254206336, 0.2), margs = list(r = 16)),
  list(id = "rat3_d", f = "rat3", x = c(0.3, -0.2, 1.7), margs = list(d = 1e-4, r = 8)),
  list(id = "rat3_eps_zerotol", f = "rat3", x = c(0.3, -0.002, 0), margs = list(eps = 1e-6, zero.tol = 1e-2, r = 6)),
  list(id = "rat3_glmmctrl", f = "rat3", x = c(0.3, -0.2, 1.7), margs = list(r = 16, h = 1e-3, accuracy = 4)),
  list(id = "rosen4_r8", f = "rosen4", x = c(-1.2, 1, 0.8, 0.64), margs = list(r = 8)),
  list(id = "rosen4_r3", f = "rosen4", x = c(-1.2, 1, 0.8, 0.64), margs = list(r = 3)),
  list(id = "rosen4_r35", f = "rosen4", x = c(-1.2, 1, 0.8, 0.64), margs = list(r = 3.5)),
  list(id = "one_default", f = "one", x = 0.9, margs = list()),
  list(id = "one_r16", f = "one", x = -2.5, margs = list(r = 16)),
  list(id = "big_r16", f = "big", x = c(3e-3, 12), margs = list(r = 16)),
  list(id = "big_showdetails", f = "big", x = c(3e-3, 12), margs = list(show.details = FALSE))
)
out <- list(hessian = list(), genD = list(), errors = list())
for (cs in cases) {
  pts <- list()
  f <- FUN[[cs$f]]
  g <- function(x) { pts[[length(pts) + 1]] <<- s17(x); f(x) }
  H <- hessian(g, cs$x, method.args = cs$margs)
  out$hessian[[cs$id]] <- list(f = cs$f, x = s17(cs$x), margs = lapply(cs$margs, function(v) if (is.numeric(v)) s17(v) else v),
                               H = s17(c(H)), n = length(cs$x), points = pts)
}
gcases <- list(
  list(id = "vec2_default", f = "vec2", x = c(0.4, -1.5), margs = list()),
  list(id = "vec2_r6_d", f = "vec2", x = c(0.4, 0), margs = list(r = 6, d = 0.01)),
  list(id = "quad2_genD", f = "quad2", x = c(0.7, -1.3), margs = list())
)
for (cs in gcases) {
  f <- if (!is.null(VFUN[[cs$f]])) VFUN[[cs$f]] else FUN[[cs$f]]
  D <- genD(f, cs$x, method.args = cs$margs)
  out$genD[[cs$id]] <- list(f = cs$f, x = s17(cs$x), margs = lapply(cs$margs, s17), D = s17(c(D$D)), nrow = nrow(D$D), ncol = ncol(D$D),
                            f0 = s17(D$f0), d = s17(D$d), r = s17(D$method.args$r))
}
err <- function(expr) tryCatch({ force(expr); NA_character_ }, error = function(e) conditionMessage(e))
out$errors <- list(
  v3 = err(hessian(FUN$quad2, c(1, 2), method.args = list(v = 3))),
  simple = err(hessian(FUN$quad2, c(1, 2), method = "simple")),
  vector = err(hessian(VFUN$vec2, c(1, 2))),
  r1 = err(hessian(FUN$quad2, c(1, 2), method.args = list(r = 1))),
  genD_simple = err(genD(FUN$quad2, c(1, 2), method = "simple"))
)
out$versions <- list(R = R.version.string, numDeriv = as.character(packageVersion("numDeriv")), platform = R.version$platform)
jsonlite::write_json(out, "oracle-j30-numderiv.json", auto_unbox = TRUE, pretty = FALSE, digits = NA)
cat("written\n"); str(out$errors)
