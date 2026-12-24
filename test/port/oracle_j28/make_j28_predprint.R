# Oracle for runtests_j28_predprint.jl (R 4.6 / metafor 5.3-4): print(predict(...)) column names with addx and tau2.levels.
suppressPackageStartupMessages(library(metafor))
con <- file("oracle_j28/oracle-j28-predprint.txt", "w")
emit <- function(tag, p) { writeLines(paste0("### ", tag), con); writeLines(capture.output(print(p)), con) }
d <- dat.berkey1998
V <- vcalc(v1i, cluster=author, type=outcome, rho=0.5, data=d)
x <- rma.mv(yi, V, mods=~0+outcome, random=~outcome|trial, struct="UN", data=d)
emit("un_levels", predict(x, newmods=diag(2), tau2.levels=c("PD","AL")))
emit("un_levels_addx", predict(x, newmods=diag(2), tau2.levels=c("PD","AL"), addx=TRUE))
b <- escalc("RR", ai=tpos, bi=tneg, ci=cpos, di=cneg, data=dat.bcg)
emit("uni_int_addx", predict(rma(yi, vi, data=b), addx=TRUE))
emit("uni_nointcpt_addx", predict(rma(yi, vi, mods=~ablat-1, data=b), addx=TRUE))
emit("uni_two_addx", predict(rma(yi, vi, mods=~ablat, data=b), newmods=c(20,30), addx=TRUE))
emit("ls_scaleonly_addx", predict(rma(yi, vi, scale=~ablat, data=b), addx=TRUE))
emit("ls_two_addx", predict(rma(yi, vi, mods=~ablat, scale=~ablat, data=b), newmods=c(20,30), newscale=c(20,30), addx=TRUE))
close(con)
