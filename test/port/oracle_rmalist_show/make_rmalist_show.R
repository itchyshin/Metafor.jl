# R 5.3-4 oracle for runtests_rmalist_show.jl: print() of ranef.rma.mv results (a plain list of data frames).
# Run: Rscript make_rmalist_show.R (from this folder); R_LIBS = the metafor 5.3-4 library.
library(metafor)
dk <- read.csv("../data/dat.konstantopoulos2011.csv")
d <- dk[dk$district %in% c(11, 12, 18), ]
res <- rma.mv(yi, vi, random = ~ 1 | district/school, data = d)
x <- ranef(res, vcov = TRUE)
sink("ranef_plain.txt");  print(ranef(res));        sink()
sink("ranef_vcov_pred.txt"); try(print(x), silent = TRUE); sink()   # stops in R 5.3-4 at $vcov (print.vcovmat on a list); the text before it is kept
sink("ranef_vcov_mats.txt"); print(unclass(x$vcov)); sink()
