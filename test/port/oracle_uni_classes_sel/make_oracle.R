# Oracle for selmodel() of a trimfill() result (metafor 5.3-4): the class and the printed text. Run from this directory with
# R 5.3-4's library first in R_LIBS: Rscript make_oracle.R. Writes oracle.txt, used by test/port/runtests_uni_classes_sel.jl.
suppressMessages(library(metafor))
stopifnot(as.character(packageVersion("metafor")) == "5.3.4")
options(width = 80)
invisible(setmfopt(theme = "default", style = FALSE)); options(crayon.enabled = FALSE, cli.num_colors = 1)
dat <- escalc(measure = "RR", ai = tpos, bi = tneg, ci = cpos, di = cneg, data = dat.bcg)
con <- file("oracle.txt", "w", encoding = "UTF-8")
for (m in c("FE", "ML", "REML")) {        # REML: selmodel() refits the model with ML, and the class of the trimfill() result is lost
  x <- selmodel(trimfill(rma(yi, vi, data = dat, method = m), estimator = if (m == "FE") "R0" else "L0"), type = "stepfun", steps = 0.5)
  writeLines(c(paste("##", m, "class"), anova(x, btt = 1)$class, paste("##", m, "print"), capture.output(print(x)),
               paste("##", m, "summary"), capture.output(print(summary(x)))), con)
}
close(con)
