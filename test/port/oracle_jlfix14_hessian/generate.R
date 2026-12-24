# Run from repository root with pinned R metafor 5.3-4.
suppressPackageStartupMessages(library(metafor))
stopifnot(packageVersion("metafor") == "5.3.4")
options(digits = 17)
args <- commandArgs(TRUE)
stopifnot(length(args) == 1L)
inputs <- jsonlite::fromJSON("test/port/oracle_jlfix14/oracle-jlfix14.json", simplifyVector = FALSE)$data4
numeric_field <- function(x) vapply(x, function(v) if (is.null(v)) NA_real_ else as.numeric(v), numeric(1))
reference <- lapply(c("hahn", "lao"), function(name) {
    fixture <- inputs[[name]]
    d <- as.data.frame(lapply(fixture[c("ai", "n1i", "ci", "n2i")], numeric_field))
    fit <- suppressWarnings(rma.glmm(measure = "OR", ai = ai, n1i = n1i, ci = ci, n2i = n2i, data = d, model = "CM.EL", method = "ML"))
    d <- d[complete.cases(d) & !(d$ai == 0 & d$ci == 0), ]
    d$bi <- d$n1i - d$ai
    d$di <- d$n2i - d$ci
    X <- matrix(1, nrow(d), 1)
    point <- c(as.numeric(fit$beta), log(fit$tau2))
    f <- function(par, tol) metafor:::.dnchg(
        par, ai = d$ai, bi = d$bi, ci = d$ci, di = d$di, X.fit = X, random = TRUE,
        verbose = FALSE, digits = c(est = 4, fit = 4, var = 4), dnchgcalc = "dFNCHypergeo",
        dnchgprec = 1e-10, intCtrl = list(lower = -Inf, upper = Inf, rel.tol = tol, subdivisions = 1000L)
    )

    h <- numDeriv::hessian(f, x = point, method.args = list(r = 4), tol = 1e-10)
    stopifnot(all(eigen(h, symmetric = TRUE, only.values = TRUE)$values > 0))
    se <- sqrt(solve(h)[1, 1])
    peto <- suppressWarnings(rma.uni(measure = "PETO", ai = d$ai, bi = d$bi,
        ci = d$ci, di = d$di, add = 0, mods = X, intercept = FALSE, skipr2 = TRUE))
    # One fixed effect: the determinant ratio in rma.glmm reduces to the ratio of SEs.
    ratio <- sqrt(vcov(peto)[1, 1]) / se
    warning <- if (ratio >= 100) "small" else if (ratio <= 1/100) "large" else "none"
    data.frame(case = name, se = sprintf("%.17g", se), warning = warning)
})
write.csv(do.call(rbind, reference), args[[1]], row.names = FALSE, quote = FALSE)
