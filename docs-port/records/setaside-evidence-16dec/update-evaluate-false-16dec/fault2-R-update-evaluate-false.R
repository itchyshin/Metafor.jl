suppressMessages(library(metafor))
es <- escalc("RR", ai=tpos, bi=tneg, ci=cpos, di=cneg, data=dat.bcg)
dat <- data.frame(es, ablat=dat.bcg$ablat, year=dat.bcg$year)
yi <- es$yi; vi <- es$vi
uM <- rma.uni(yi, vi, mods=~ ablat + year, method="DL", data=dat)
cl <- update(uM, ~ . - year, evaluate=FALSE); print(cl); print(class(cl))
yi[1] <- 99; print(update(uM, ~ . - year, evaluate=FALSE))
