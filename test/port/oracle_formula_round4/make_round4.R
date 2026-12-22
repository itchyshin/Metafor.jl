# Generator of round4_R.tsv: live R metafor 5.3-4. Run from this folder: Rscript make_round4.R
suppressMessages(library(metafor))
d <- read.csv("data.csv", stringsAsFactors=FALSE, na.strings=c("","NA")); d$b<-as.logical(d$b)
d$g<-factor(d$g,levels=c("a","b","c","u")); d$h<-factor(d$h); d$droplevels<-factor(d$droplevels,levels=c("m","n","o","pp"))
cs <- read.table("cases.txt", sep="\t", quote="", comment.char="", stringsAsFactors=FALSE, col.names=c("ctx","f"))
hx <- function(v) paste(sprintf("%a", v), collapse=";")
out <- file("round4_R.tsv", "w")
for (j in seq_len(nrow(cs))) { options(na.action="na.omit")
  fo <- as.formula(paste("~", cs$f[j]))
  r <- tryCatch(suppressWarnings(suppressMessages({
    if (cs$ctx[j]=="uni") { fit <- rma(yi, vi, mods=fo, data=d, method="REML"); c("ok", paste(rownames(fit$beta), collapse="|"), hx(fit$beta[,1]), hx(fit$se)) }
    else { fit <- rma(yi, vi, mods=~x, scale=fo, data=d, method="REML"); c("ok", paste(rownames(fit$alpha), collapse="|"), hx(fit$alpha[,1]), hx(fit$se.alpha)) } })),
    error=function(e) c("err", conditionMessage(e), "", ""))
  cat(paste(c(j, r), collapse="\t"), "\n", sep="", file=out) }
close(out)
