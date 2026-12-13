# Shared helpers of the jitter lane (12 Dec 2026). Jitter protocol: every non-integer input of the R call is multiplied by (1 + rel * u), u ~ U(-1, 1),
# independently per element, from set.seed(seed). Integer-valued inputs (counts, n, integer covariates) are left alone. seed 0 / rel 0 = no jitter (repro of the oracle).
suppressMessages({library(metafor); library(jsonlite)}); stopifnot(as.character(packageVersion("metafor")) == "5.3.4")
args_ <- commandArgs(trailingOnly = TRUE)
SEED <- as.integer(args_[1]); REL <- as.numeric(args_[2]); OUT <- args_[3]
set.seed(1e6 + SEED)
isint <- function(x) is.finite(x) & x == round(x)
jit <- function(x) { if (REL == 0) return(x); u <- runif(length(x), -1, 1); ifelse(isint(x) | !is.finite(x), x, x * (1 + REL * u)) }
jitm <- function(m) { if (REL == 0) return(m); m[] <- jit(as.vector(m)); m }                     # matrix, element-wise (not symmetric-preserving)
jitsym <- function(m) { if (REL == 0) return(m); u <- matrix(runif(length(m), -1, 1), nrow(m)); u[lower.tri(u)] <- t(u)[lower.tri(u)]; ok <- !(isint(m) | !is.finite(m)); m[ok] <- m[ok] * (1 + REL * u[ok]); m }
num <- function(x) { if (is.null(x)) return(NULL); v <- unname(as.numeric(x)); v }
flat <- function(l, prefix = "") { out <- list(); for (n in names(l)) { v <- l[[n]]; nm <- if (nzchar(prefix)) paste0(prefix, "$", n) else n
  if (is.list(v) && !is.data.frame(v)) out <- c(out, flat(v, nm)) else if (is.data.frame(v)) out <- c(out, flat(as.list(v), nm)) else if (is.character(v) || is.factor(v)) out[[nm]] <- as.character(v) else if (!is.null(v)) out[[nm]] <- num(v) }; out }
save_out <- function(l) writeLines(toJSON(list(seed = SEED, rel = REL, vals = flat(l)), auto_unbox = TRUE, digits = I(17), na = "string", null = "null"), OUT)
# flatten of nested lists that may be unnamed (trace calls): keys are path$index
flat2 <- function(l, prefix = "p") { out <- list(); nms <- names(l); for (i in seq_along(l)) { v <- l[[i]]; nm <- paste0(prefix, "/", if (!is.null(nms) && nzchar(nms[i])) nms[i] else i)
  if (is.list(v) && !is.data.frame(v)) { if (length(v) && all(sapply(v, function(z) (is.numeric(z) || is.null(z) || is.character(z)) && length(z) <= 1)) && is.null(names(v))) { out[[nm]] <- unlist(lapply(v, function(z) if (is.null(z)) NA_real_ else z)) } else out <- c(out, flat2(v, nm)) }
  else if (is.numeric(v)) out[[nm]] <- unname(as.numeric(v)) }; out }
