# SPDX-License-Identifier: GPL-2.0-only
# Fresh R cases (metafor 5.3-4) for four points found by a second independent check:
#   1. funnel() and plot() of rma.mh / rma.peto fits made with 'subset'
#   2. forest(fonts=) with a family the pdf device does not know, or one of its CID families: R measures the height of a
#      line of text with an ascent of 0.88 em
#   3. funnel() of a trim-and-fill result with filled-in studies when the fit was made with 'subset': 'pch' has
#      x$k.all entries and is read with a shorter logical index, which R recycles
#      (and, for the record, how many studies R loses from funnel() of a trim-and-fill result with no study filled in)
#   4. escalc(measure="UCOR") on dat.cohen1981, with gsl::hyperg_2F1() values for the two hypergeometric factors
# The harness (every graphics call is recorded, and par("family") / par("font") for text) is read from
# ../oracle_jlfix3/make_jlfix3.R. All inputs of the fits are stored in the JSON.
# Run from this folder:  ORACLE_LIB=/path/to/Rlib-5.3-4 Rscript make_jlfix4.R
.libPaths(c(Sys.getenv("ORACLE_LIB"), .libPaths()))
suppressMessages(library(metafor)); stopifnot(as.character(packageVersion("metafor")) == "5.3.4")
suppressMessages(library(jsonlite))
src <- readLines("../oracle_jlfix3/make_jlfix3.R")
i1 <- grep("^num <- function", src)[1]; i2 <- grep("^# -+ fits", src)[1] - 1
eval(parse(text=src[i1:i2]))                     # num, conv, FORM, mk_env, E, cases, thin, add, est, ests
nas <- function(v) lapply(v, function(z) if (is.na(z)) NULL else z)      # NA -> null
FN <- "funnel.rma"; F <- "forest.rma"

# ------------------------------------------------------------------ data and fits
eg <- dat.egger2001                                                    # k = 16
bc <- dat.bcg; bc$slab <- paste(bc$author, bc$year)                    # k = 13
y9 <- dat.yusuf1985[dat.yusuf1985$table == "9",]                       # k = 28
y10 <- dat.yusuf1985[dat.yusuf1985$table == "10",]                     # k = 24
bd <- dat.bangertdrowns2004; hk <- dat.hackshaw1998; mc <- dat.mcdaniel1994[1:60,]
bdy <- as.numeric(bd$yi); bdv <- as.numeric(bd$vi); hky <- as.numeric(hk$yi); hkv <- as.numeric(hk$vi)
hsl <- paste(hk$author, hk$year)
DATA <- list(eg=list(ai=eg$ai, n1i=eg$n1i, ci=eg$ci, n2i=eg$n2i, study=eg$study),
             bc=list(tpos=bc$tpos, tneg=bc$tneg, cpos=bc$cpos, cneg=bc$cneg, slab=bc$slab, random=bc$alloc == "random"),
             y9=list(ai=nas(y9$ai), n1i=nas(y9$n1i), ci=nas(y9$ci), n2i=nas(y9$n2i), trial=y9$trial),
             y10=list(ai=nas(y10$ai), n1i=nas(y10$n1i), ci=nas(y10$ci), n2i=nas(y10$n2i), trial=y10$trial),
             bd=list(yi=bdy, vi=bdv), hk=list(yi=hky, vi=hkv, slab=hsl), mc=list(ri=mc$ri, ni=mc$ni))
W <- suppressWarnings
eMs <- rma.mh(measure="OR", ai=ai, n1i=n1i, ci=ci, n2i=n2i, data=eg, slab=study, subset=3:14)
eMl <- rma.mh(measure="RR", ai=ai, n1i=n1i, ci=ci, n2i=n2i, data=eg, subset=n1i > 100)
eMn <- rma.mh(measure="RD", ai=ai, n1i=n1i, ci=ci, n2i=n2i, data=eg, slab=study, subset=-c(1, 16))
ePs <- rma.peto(ai=ai, n1i=n1i, ci=ci, n2i=n2i, data=eg, slab=study, subset=c(2:9, 11:16))
bMs <- rma.mh(measure="OR", ai=tpos, bi=tneg, ci=cpos, di=cneg, data=bc, slab=slab, subset=alloc == "random")
bPs <- rma.peto(ai=tpos, bi=tneg, ci=cpos, di=cneg, data=bc, slab=slab, subset=-c(2, 7))
y9M <- W(rma.mh(measure="OR", ai=ai, n1i=n1i, ci=ci, n2i=n2i, data=y9, slab=trial, subset=3:26))
y9P <- W(rma.peto(ai=ai, n1i=n1i, ci=ci, n2i=n2i, data=y9, slab=trial, subset=-(1:2)))
y10M <- W(rma.mh(measure="RR", ai=ai, n1i=n1i, ci=ci, n2i=n2i, data=y10, slab=trial, subset=c(1:10, 13:24)))
y10P <- W(rma.peto(ai=ai, n1i=n1i, ci=ci, n2i=n2i, data=y10, subset=2:23))
mhe <- function(g) list(beta=num(g$beta), k=g$k, k.f=g$k.f, k.yi=g$k.yi, k.all=g$k.all)
for (nm in c("eMs","eMl","eMn","ePs","bMs","bPs","y9M","y9P","y10M","y10P")) ests[[nm]] <- mhe(get(nm))

# ------------------------------------------------------------------ 1. funnel() / plot() of rma.mh / rma.peto fits with 'subset'
add("S.eMs", FN, eMs)
add("S.eMs.label", FN, eMs, label="all", legend=TRUE)
add("S.eMs.vec", function() E$funnel.rma(eMs, pch=c(21:25, 21:25, 21:25, 21), col=rep(c("red", "blue"), 8), bg=rep(c("gray80", "white", "gold", "pink"), 4), label=3))
add("S.eMs.slab", function() E$funnel.rma(eMs, slab=paste("T", 1:16), label="all", yaxis="vi"))
add("S.eMs.ni", FN, eMs, yaxis="ni")
add("S.eMs.wi", FN, eMs, yaxis="wi")
add("S.eMl", FN, eMl)
add("S.eMl.lni", FN, eMl, yaxis="lni", label="out")
add("S.eMl.seinv", FN, eMl, yaxis="seinv", atransf=exp)
add("S.eMn", FN, eMn)
add("S.eMn.ninv", FN, eMn, yaxis="ninv", label=2)
add("S.ePs", FN, ePs)
add("S.ePs.sqrtni.vec", function() E$funnel.rma(ePs, yaxis="sqrtni", pch=1:16, col=rep(c("darkgreen", "black"), 8), legend=TRUE))
add("S.ePs.vinv", FN, ePs, yaxis="vinv")
add("S.bMs", FN, bMs)
add("S.bMs.vec", function() E$funnel.rma(bMs, pch=1:13, bg=rep("gray50", 13), col=c(rep("red", 6), rep("blue", 7)), label="all"))
add("S.bPs", FN, bPs)
add("S.bPs.sqrtninv", FN, bPs, yaxis="sqrtninv", level=c(90, 95, 99), shade=c("white", "gray55", "gray75"))
add("S.y9M", FN, y9M)
add("S.y9M.ni.label", FN, y9M, yaxis="ni", label="all")
add("S.y9M.vec", function() E$funnel.rma(y9M, pch=rep(c(21, 22, 23, 24), 7), col=rep(c("red", "blue"), 14), bg=rep(c("gray80", "white"), 14), legend=TRUE))
add("S.y9P", FN, y9P)
add("S.y9P.lni.slab", function() E$funnel.rma(y9P, yaxis="lni", slab=paste0("s", 1:28), label="all"))
add("S.y10M", FN, y10M)
add("S.y10M.ninv", FN, y10M, yaxis="ninv")
add("S.y10P", FN, y10P)
add("S.y10P.vec.ni", function() E$funnel.rma(y10P, yaxis="ni", pch=1:24, col=rep(c("red", "blue", "black"), 8), label=4))
add("SP.eMs", "plot.rma.mh", eMs)
add("SP.bMs.qq", "plot.rma.mh", bMs, qqplot=TRUE)
add("SP.ePs", "plot.rma.peto", ePs)
add("SP.y9M", "plot.rma.mh", y9M)
add("SP.y9P.qq", "plot.rma.peto", y9P, qqplot=TRUE)
add("SP.y10M.qq", "plot.rma.mh", y10M, qqplot=TRUE)
add("SP.y10P", "plot.rma.peto", y10P)

# ------------------------------------------------------------------ 2. a font family that is not in the table of the pdf device
bdD <- rma(bdy, bdv, method="DL")                                          # k = 48
mcC <- rma(measure="COR", ri=ri, ni=ni, data=mc, method="HE")              # k = 60
hS <- rma(hky, hkv, method="DL", slab=hsl)                                 # k = 37
for (nm in c("bdD","mcC","hS")) ests[[nm]] <- est(get(nm))
W(add("FT.k48.unknown", F, bdD, fonts="No Such Font"))
W(add("FT.k48.unknown.bold", F, bdD, fonts=c("Some Other Family"=2)))
W(add("FT.k48.japan1", F, bdD, fonts="Japan1"))
W(add("FT.k48.korea1.italic.sans", F, bdD, fonts=c(Korea1=3, sans=1)))
W(add("FT.k60.gb1", F, mcC, fonts="GB1"))
W(add("FT.k60.cns1.bold", F, mcC, fonts=c(CNS1=2)))
W(add("FT.k37.unknown", F, hS, fonts="xyz", addpred=TRUE))
W(add("FTD.k48.japan1heimin", "forest.default", bdy, bdv, fonts="Japan1HeiMin"))
W(add("FTC.k37.unknown", function() E$forest.cumul.rma(cumul(hS), fonts="Not A Font")))
W(add("FT.mfrow22.k37.unknown", function() { par(mfrow=c(2, 2)); E$forest.rma(hS, fonts="No Such Font") }))
# the ascent itself, for the families used above and for known ones
pdf(NULL)
ASC <- lapply(c("No Such Font", "Some Other Family", "Japan1", "Japan1HeiMin", "Japan1GothicBBB", "Japan1Ryumin", "Korea1", "Korea1deb",
                "CNS1", "GB1", "xyz", "Not A Font", "sans", "serif", "mono"),
              function(fam) list(family=fam, ascent=sapply(1:4, function(face) W({ par(family=fam, font=face); round(strheight("O", units="inches") * 72 / 12, 10) }))))
dev.off()

# ------------------------------------------------------------------ 3. trim and fill of a fit made with 'subset', studies filled in
hSs <- rma(hky, hkv, method="DL", slab=hsl, subset=c(1:30, 33:37))
bdS <- rma(bdy, bdv, method="DL", subset=5:48)
bdyNA <- bdy; bdyNA[c(7, 20)] <- NA
bdSN <- W(rma(bdyNA, bdv, method="DL", subset=-(1:3)))
mcZs <- rma(measure="ZCOR", ri=ri, ni=ni, data=mc, method="DL", subset=ni > 40)
tfh <- trimfill(hSs, side="left"); tfb <- trimfill(bdS, side="left"); tfbn <- trimfill(bdSN, side="left"); tfm <- trimfill(mcZs, side="right")
tfe <- function(g) c(est(g), list(k0=g$k0, k.all=g$k.all, npch=NULL))
for (nm in c("tfh","tfb","tfbn","tfm")) ests[[nm]] <- tfe(get(nm))
stopifnot(tfh$k0 > 0, tfb$k0 > 0, tfbn$k0 > 0, tfm$k0 > 0)
add("TF.h", FN, tfh)
add("TF.h.label.legend", FN, tfh, label="all", legend=TRUE)
add("TF.h.pch", FN, tfh, pch=22, pch.fill=4, col=c("blue", "red"), bg=c("gray70", "white"))
add("TF.h.pchvec", function() E$funnel.rma(tfh, pch=seq_len(tfh$k.all)))
add("TF.h.pchvec.short", function() E$funnel.rma(tfh, pch=seq_len(tfh$k.f)))               # an error in R
add("TF.b", FN, tfb)
add("TF.b.vi", FN, tfb, yaxis="vi", label=3)
add("TF.b.pchvec", function() E$funnel.rma(tfb, pch=rep(c(1, 2, 3), length.out=tfb$k.all), yaxis="seinv"))
add("TF.bn", FN, tfbn)
add("TF.bn.legend", FN, tfbn, legend=TRUE)
add("TF.bn.pchvec", function() E$funnel.rma(tfbn, pch=seq_len(tfbn$k.all)))
add("TF.m", FN, tfm)
add("TF.m.ni", FN, tfm, yaxis="ni")
add("TF.m.lni.pchvec", function() E$funnel.rma(tfm, yaxis="lni", pch=seq_len(tfm$k.all), label="all"))

# ------------------------------------------------------------------ 3b. trim and fill with no study filled in: how many studies R loses
# R reads 'fill' (length k) with 'not.na' (length k.f): one study is lost for each missing study among the first k rows
bcna <- function(rows) { d <- bc; d$tpos[rows] <- NA; W(rma(measure="OR", ai=tpos, bi=tneg, ci=cpos, di=cneg, data=d, method="DL", slab=slab)) }
NAROWS <- list(mid2=c(5, 9), mixed=c(3, 13), mid3=c(2, 5, 9), last1=13, last2=c(12, 13), last3=c(11, 12, 13))
TF0 <- list()
for (nm in names(NAROWS)) {
  g <- bcna(NAROWS[[nm]])
  side <- c("left", "right")[sapply(c("left", "right"), function(s) trimfill(g, side=s)$k0 == 0)][1]   # a side on which nothing is filled in
  tf <- trimfill(g, side=side); stopifnot(tf$k0 == 0)
  ests[[paste0("tf0.", nm)]] <- c(est(g), list(k0=tf$k0))
  add(paste0("TF0.", nm, ".fit"), FN, g)
  add(paste0("TF0.", nm), FN, tf)
  TF0[[nm]] <- list(rows=as.list(NAROWS[[nm]]), side=side, lost=sum(sapply(cases[[paste0("TF0.", nm)]]$ret$fill, identical, "NA")))
}

# ------------------------------------------------------------------ 4. escalc(measure="UCOR") on dat.cohen1981
co <- dat.cohen1981
eL <- escalc(measure="UCOR", ri=ri, ni=ni, data=co); eU <- escalc(measure="UCOR", ri=ri, ni=ni, data=co, vtype="UB")
h17 <- function(x) sprintf("%.17g", x)
UCOR <- list(ri=co$ri, ni=co$ni, yi=h17(eL$yi), vi=h17(eL$vi), vi_ub=h17(eU$vi),
             F1=h17(gsl::hyperg_2F1(1/2, 1/2, (co$ni - 2)/2, 1 - co$ri^2)), F2=h17(gsl::hyperg_2F1(1, 1, co$ni/2, 1 - co$ri^2)),
             gsl=as.character(packageVersion("gsl")))

meta <- list(metafor=as.character(packageVersion("metafor")), R=R.version.string, generator="make_jlfix4.R")
writeLines(toJSON(list(meta=meta, data=DATA, est=ests, cases=cases, ascent=ASC, tf0=TF0, ucor=UCOR), auto_unbox=TRUE, digits=NA, null="null"), "oracle-jlfix4.json")
cat(length(cases), "cases;", sum(sapply(cases, function(c) !is.null(c$error))), "R errors\n")
