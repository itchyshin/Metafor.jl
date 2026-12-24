# SPDX-License-Identifier: GPL-2.0-only
# The bit-for-bit random numbers and normal quantiles of runtests_plot_rma_gosh_qq.jl as R computes them on another
# platform. Base R only. rnorm() (inversion: qnorm() of two uniform draws) and qnorm() are compiled code, and their last
# bit follows the platform: on arm64 the compiler fuses a product and a sum into one operation and the C library's log()
# is Apple's, on x86-64 Linux neither holds. The probabilities are read from the golden made on macOS arm64, so every
# platform works on the same doubles; only the results are computed again. The draws that use whole numbers only
# (runif, sample) are stored too; they are the same everywhere.
# Run from this folder on the platform in question:  Rscript make_plot_rma_gosh_qq_platform.R
suppressMessages(library(jsonlite))
hex <- function(x) sprintf("%a", x)
unhex <- function(s) as.numeric(unlist(s))
O <- fromJSON("plot_rma_gosh_qq.json", simplifyVector = FALSE)
set.seed(101)                                    # the sequence of make_plot_rma_gosh_qq.R
RNG <- list(runif = hex(runif(5)), rnorm = hex(rnorm(2000)), perm = sample(10), sub = sample(50, 7),
            probrep = sample(4:9, 40, replace = TRUE, prob = dbinom(4:9, 9, 0.5)), rnorm2 = hex(rnorm(3)))
QN <- list(q = hex(qnorm(unhex(O$qnorm$p))))
meta <- list(R = R.version.string, platform = R.version$platform, generator = "make_plot_rma_gosh_qq_platform.R")
tag <- paste0(tolower(Sys.info()[["sysname"]]), "_", R.version$arch)
writeLines(toJSON(list(meta = meta, rng = RNG, qnorm = QN), auto_unbox = TRUE, digits = NA),
           paste0("plot_rma_gosh_qq_", tag, ".json"))
cat("wrote plot_rma_gosh_qq_", tag, ".json\n", sep = "")
