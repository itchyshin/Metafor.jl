# emmprep(): the slots of R's emmGrid that depend on metafor (bhat, V, df, sigma, tran) for fresh fits
.libPaths(c("/Users/z3437171/metafor-work/Rlib-5.3-4", .libPaths()))
suppressMessages({library(metafor); library(emmeans)}); library(jsonlite)
hx <- function(x) sprintf("%a", as.numeric(x))
dump <- function(d, cols) { d <- d[, cols, drop=FALSE]; lapply(d, function(z) if (is.numeric(z)) { v <- sprintf("%a", z); v[is.na(z)] <- "NaN"; v } else as.character(z)) }
bcg <- escalc(measure="RR", ai=tpos, bi=tneg, ci=cpos, di=cneg, data=dat.bcg)
bcg$alloc <- factor(bcg$alloc)
rb <- dat.raudenbush1985
mo <- escalc(measure="ZCOR", ri=ri, ni=ni, data=dat.molloy2014); mo <- mo[complete.cases(mo[, c("yi","vi","meanage")]), ]
pl <- escalc(measure="PLO", xi=xi, ni=ni, data=dat.pritz1997); pl <- pl[complete.cases(pl[,c("yi","vi")]),]
as2 <- dat.assink2016; as2$yrc <- (as2$year - 1990) / 10
O <- list(data=list(bcg=dump(bcg, c("yi","vi","ablat","alloc","year")), rb=dump(rb, c("yi","vi","year","weeks")),
                    mo=dump(mo, c("yi","vi","meanage")), pl=dump(pl, c("yi","vi")),
                    as2=dump(as2, c("study","esid","yi","vi","yrc","deltype"))))
cases <- list(
 e1=quote(rma(yi, vi, mods=~ablat + alloc, data=bcg)),
 e2=quote(rma(yi, vi, mods=~ablat + alloc, data=bcg, test="knha", method="ML")),
 e3=quote(rma(yi, vi, mods=~I(year-1976), scale=~I(weeks), data=rb)),
 e4=quote(rma(yi, vi, mods=~I(meanage-30), data=mo, method="DL")),
 e5=quote(rma(yi, vi, data=pl, test="t")),
 e6=quote(rma.mv(yi, vi, mods=~yrc + deltype, random=~1|study/esid, data=as2, test="t")),
 e7=quote(rma(yi, vi, data=rb, method="FE")),
 e8=quote(rma(yi, vi, mods=~ablat, data=bcg, method="EB", test="adhoc")))
O$cases <- list()
for (id in names(cases)) { r <- eval(cases[[id]]); g <- emmprep(r)
  O$cases[[id]] <- list(bhat=hx(g@bhat), V=hx(g@V), vnames=names(g@bhat), df=if (is.finite(g@dfargs$df)) hx(g@dfargs$df) else "Inf",
     sigma=hx(g@misc$sigma), tran=if (is.null(g@misc$tran)) NULL else if (is.character(g@misc$tran)) g@misc$tran else g@misc$tran$name,
     class=class(g), nrow_grid=nrow(g@grid), grid_names=names(g@grid), linfct=hx(g@linfct)) }
write_json(O, "oracle-emmprep.json", auto_unbox=TRUE, digits=NA, null="null")
for (id in names(O$cases)) cat(id, O$cases[[id]]$tran, O$cases[[id]]$df, paste(O$cases[[id]]$vnames, collapse=","), "\n")
