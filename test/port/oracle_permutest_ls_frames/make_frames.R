# Oracle for test/port/runtests_permutest_ls_frames.jl: the data frames of permutest.rma.ls() (R's names(out$alpha.perm) etc.) on BCG, live R.
# usage: Rscript make_frames.R <out.tsv>
# Output (tab separated): kind, case, element, column, i, value;  kind "data": the data (17 digits); kind "frame": a data-frame element
# (one row per cell: column name and 1-based row); kind "vec": a plain vector element (QM.perm, QS.perm); kind "flag": skip.beta / skip.alpha.
suppressMessages(library(metafor))
args <- commandArgs(TRUE); out <- args[1]
dat <- escalc("RR", ai = tpos, bi = tneg, ci = cpos, di = cneg, data = dat.bcg)
rows <- list()
add <- function(kind, case, el, col, i, v) rows[[length(rows) + 1]] <<- data.frame(kind = kind, case = case, element = el, column = col, i = i,
                                                                                   value = sprintf("%.17g", v), stringsAsFactors = FALSE)
for (nm in c("yi", "vi", "ablat", "year")) for (i in seq_along(dat[[nm]])) add("data", "bcg", nm, "", i, dat[[nm]][i])
cases <- list(
  P1 = list(fit = list(mods = ~1, scale = ~ablat, method = "REML"), pt = list(iter = 50, seed = 3)),
  P2 = list(fit = list(mods = ~ablat, scale = ~year, method = "ML"), pt = list(iter = 40, seed = 5)),
  P3 = list(fit = list(mods = ~ablat + year, scale = ~ablat + year, method = "ML"), pt = list(iter = 30, seed = 7, btt = 2, att = 3)),
  P4 = list(fit = list(mods = ~ablat, scale = ~year, method = "ML"), pt = list(iter = 30, seed = 9, skip.alpha = TRUE)),
  P5 = list(fit = list(mods = ~ablat, scale = ~year, method = "ML"), pt = list(iter = 30, seed = 9, skip.beta = TRUE)))
for (id in names(cases)) {
  cs <- cases[[id]]
  res <- do.call(rma, c(list(yi = dat$yi, vi = dat$vi, data = dat), cs$fit))
  pr <- suppressWarnings(suppressMessages(do.call(permutest, c(list(res), cs$pt))))
  add("flag", id, "skip.beta", "", 1, as.numeric(pr$skip.beta)); add("flag", id, "skip.alpha", "", 1, as.numeric(pr$skip.alpha))
  for (el in c("beta.perm", "zval.perm", "alpha.perm", "zval.alpha.perm")) {
    d <- pr[[el]]; stopifnot(is.data.frame(d))
    for (cn in names(d)) for (i in seq_len(nrow(d))) add("frame", id, el, cn, i, d[[cn]][i])
  }
  for (el in c("QM.perm", "QS.perm")) for (i in seq_along(pr[[el]])) add("vec", id, el, "", i, pr[[el]][i])
}
d <- do.call(rbind, rows)
d$value[d$value == "NA"] <- "NaN"
write.table(d, out, sep = "\t", quote = FALSE, row.names = FALSE)
