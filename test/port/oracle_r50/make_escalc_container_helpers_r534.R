.libPaths(c("/Users/z3437171/metafor-work/Rlib-5.3-4", .libPaths()))  # R 5.3-4 private library first
suppressMessages(library(metafor)); stopifnot(packageVersion("metafor") == "5.3.4", startsWith(find.package("metafor"), "/Users/z3437171/metafor-work/Rlib-5.3-4"))
# R 5.3-4 cross-check oracle: escalc container helpers (simulated data only)
suppressMessages({library(metafor); library(jsonlite)})
set.seed(50)
k <- 6
dat <- data.frame(ai=rbinom(k,40,.3), bi=NA, ci=rbinom(k,40,.4), di=NA,
                  study=paste0("s",1:k), cl=rep(1:3, each=2))
dat$bi <- 40-dat$ai; dat$di <- 40-dat$ci
dat$n1 <- 40L; dat$n2 <- 40L
es <- escalc(measure="RR", ai=ai, bi=bi, ci=ci, di=di, data=dat, slab=study)
info <- function(x) {
  a <- attributes(x)
  list(names=names(x), nrow=nrow(x), class=class(x), row_names=as.character(attr(x,"row.names")),
       measure=attr(x$yi,"measure"), ni=as.numeric(attr(x$yi,"ni")),
       slab=as.character(attr(x$yi,"slab")), digits=as.list(a$digits),
       yi_names=a$yi.names, vi_names=a$vi.names, yi=as.numeric(x$yi), vi=as.numeric(x$vi))
}
es2 <- escalc(measure="RR", ai=ai, bi=bi, ci=ci, di=di, data=dat, slab=study, digits=3)
cp <- es; cp$yi[1] <- 99  # R copy-on-modify: original unchanged
out <- list(
  new_escalc = list(RR=info(es), RR_digits3=info(es2)),
  copy_escalc = list(original_after_modify=info(es), copy_modified=info(cp)),
  escalc_info = list(subset_rows_2_4=info(es[c(2,4),]), subset_drop_cols=info(es[,c("yi","vi")]),
                     rbind=info(rbind(es[1:3,], es[4:6,])),
                     cbind=info(cbind(es, extra=1:k)),
                     aggregate=info(aggregate(es, cluster=cl, struct="ID")),
                     summary_names=names(summary(es))),
  default_digits = as.list(es$yi |> attr("digits") |> (\(d) if(is.null(d)) attributes(es)$digits else d)())
)
out <- list(r_version=paste(R.version$major, R.version$minor, sep="."),
            metafor_version=as.character(packageVersion("metafor")),
            label="R 5.3-4 cross-check",
            inputs=list(seed=50, k=k, measure="RR", data=as.list(dat)),
            outputs=out)
write_json(out, "escalc_container_helpers_r534.json", auto_unbox=TRUE, digits=NA, null="null", na="null")
