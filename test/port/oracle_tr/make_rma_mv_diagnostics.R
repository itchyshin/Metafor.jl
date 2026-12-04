suppressMessages(library(metafor, lib.loc="~/metafor-work/Rlib-5.3-4"))
set.seed(11)
k <- 30
study <- rep(1:10, each=3)
species <- rep(c("a","b","c","d","e","f"), length.out=k)[sample(k)]
outcome <- rep(c("o1","o2","o3"), times=10)
region <- rep(c("n","s"), each=15)
lon <- round(runif(k, 0, 10), 3); lat <- round(runif(k, 0, 10), 3)
x1 <- round(rnorm(k), 3)
x2 <- round(0.7*x1 + rnorm(k, 0, 0.5), 3)
tm <- rep(1:3, times=10)
vi <- round(runif(k, 0.02, 0.12), 4)
spe <- c(a=0.35,b=-0.3,c=0.4,d=-0.2,e=0.25,f=-0.45)
yi <- round(0.3 + 0.2*x1 + spe[species] + rnorm(10, 0, 0.2)[study] + rnorm(k, 0, 0.15) + rnorm(k,0,sqrt(vi)), 4)
dat <- data.frame(yi, vi, study, species, outcome, region, lon, lat, x1, x2, tm)
Rm <- matrix(0.3, 6, 6); diag(Rm) <- 1
Rm[1:3,1:3] <- 0.6; diag(Rm) <- 1
rownames(Rm) <- colnames(Rm) <- letters[1:6]

# ---- serializer: Julia literal
num <- function(v) ifelse(is.na(v), "NaN", ifelse(is.infinite(v), ifelse(v>0,"Inf","-Inf"), formatC(v, digits=17, format="g")))
tojl <- function(x) {
  if (is.null(x)) return("nothing")
  if (is.data.frame(x)) x <- as.list(x)
  if (is.list(x)) {
    nm <- names(x)
    items <- sapply(seq_along(x), function(i) paste0("\"", nm[i], "\" => ", tojl(x[[i]])))
    return(paste0("Dict{String,Any}(", paste(items, collapse=", "), ")"))
  }
  if (is.matrix(x)) return(paste0("reshape(Float64[", paste(num(as.vector(x)), collapse=", "), "], ", nrow(x), ", ", ncol(x), ")"))
  if (is.character(x) || is.factor(x)) return(paste0("String[", paste0("\"", as.character(x), "\"", collapse=", "), "]"))
  if (is.logical(x)) return(paste0("Bool[", paste(ifelse(x, "true", "false"), collapse=", "), "]"))
  paste0("Float64[", paste(num(x), collapse=", "), "]")
}

out <- list(data=as.list(dat), Rm=Rm)
fr <- function(d) list(intrcpt=d$intrcpt, se=d$se, pi_lb=d$pi.lb, pi_ub=d$pi.ub, rownames=rownames(d))
rl <- function(r) lapply(r, fr)
cd <- function(f, cluster, re) { 
  v <- if (missing(cluster)) cooks.distance(f, reestimate=re) else cooks.distance(f, cluster=cluster, reestimate=re)
  list(val=as.vector(v), names=names(v)) }
db <- function(f, cluster, re) {
  v <- if (missing(cluster)) dfbetas(f, reestimate=re) else dfbetas(f, cluster=cluster, reestimate=re)
  list(val=as.matrix(v), names=rownames(v)) }
vc <- function(f) list(sigma2=f$sigma2, tau2=f$tau2, rho=f$rho, gamma2=f$gamma2, phi=f$phi)

# ---- A: R argument
fA <- rma.mv(yi, vi, mods=~x1, random=list(~1|species, ~1|study), R=list(species=Rm), data=dat)
fAp <- rma.mv(yi, vi, mods=~x1, random=list(~1|species, ~1|study), R=list(species=Rm), data=dat, sigma2=fA$sigma2)
out$A <- list(vc=vc(fA), ranef=rl(ranef(fAp)),
              cook_cl=cd(fAp, dat$study, FALSE), dfb_cl=db(fAp, dat$study, FALSE),
              cook_re=cd(fA, dat$study, TRUE), dfb_re=db(fA, dat$study, TRUE), beta=fA$beta,
              cook_row=cd(fAp, re=FALSE))
rv <- ranef(fAp, vcov=TRUE); out$A$vcov_species <- as.matrix(rv$vcov$species)

# ---- B: GEN
fB <- rma.mv(yi, vi, mods=~x1, random=~ x1 | study, struct="GEN", data=dat)
fBp <- rma.mv(yi, vi, mods=~x1, random=~ x1 | study, struct="GEN", data=dat, tau2=fB$tau2, rho=fB$rho)
rb <- ranef(fBp)
out$B <- list(vc=vc(fB), ranef=unclass(rb)[,], rn=rownames(rb), cn=colnames(rb),
              cook=cd(fBp, dat$study, FALSE), dfb=db(fBp, dat$study, FALSE),
              cook_re=cd(fB, dat$study, TRUE))
pb <- predict(fBp)
out$B$pred <- list(pred=pb$pred, se=pb$se, ci_lb=pb$ci.lb, ci_ub=pb$ci.ub)
# GDIAG
fB2 <- rma.mv(yi, vi, mods=~x1, random=~ x1 || study, struct="GDIAG", data=dat)
fB2p <- rma.mv(yi, vi, mods=~x1, random=~ x1 || study, struct="GDIAG", data=dat, tau2=fB2$tau2)
rb2 <- ranef(fB2p)
out$B2 <- list(vc=vc(fB2), ranef=unclass(rb2)[,], rn=rownames(rb2), cn=colnames(rb2), cook=cd(fB2p, dat$study, FALSE))

# ---- C: spatial
fC <- rma.mv(yi, vi, mods=~x1, random=~ lon + lat | region, struct="SPEXP", data=dat)
fCp <- rma.mv(yi, vi, mods=~x1, random=~ lon + lat | region, struct="SPEXP", data=dat, tau2=fC$tau2, rho=fC$rho)
out$C <- list(vc=vc(fC), ranef=rl(ranef(fCp)), cook=cd(fCp, dat$study, FALSE), dfb=db(fCp, dat$study, FALSE),
              cook_re=cd(fC, dat$study, TRUE))
rvC <- ranef(fCp, vcov=TRUE); out$C$vcov <- as.matrix(rvC$vcov[[1]])

# ---- D: CAR
fDp <- rma.mv(yi, vi, mods=~x1, random=~ tm | study, struct="CAR", data=dat, tau2=0.04, rho=0.6)
out$D <- list(ranef=rl(ranef(fDp)), cook=cd(fDp, dat$study, FALSE), dfb=db(fDp, dat$study, FALSE))

# ---- E: two inner | outer terms
fE <- rma.mv(yi, vi, mods=~x1, random=list(~ outcome | study, ~ outcome | region), struct=c("CS","ID"), data=dat)
fEp <- rma.mv(yi, vi, mods=~x1, random=list(~ outcome | study, ~ outcome | region), struct=c("CS","ID"), data=dat,
              tau2=fE$tau2, rho=fE$rho, gamma2=fE$gamma2)
out$E <- list(vc=vc(fE), ranef=rl(ranef(fEp)), cook=cd(fEp, dat$study, FALSE), dfb=db(fEp, dat$study, FALSE),
              cook_re=cd(fE, dat$study, TRUE), dfb_re=db(fE, dat$study, TRUE))
pe <- predict(fEp); out$E$pred <- list(pred=pe$pred, se=pe$se, ci_lb=pe$ci.lb, ci_ub=pe$ci.ub, pi_lb=pe$pi.lb, pi_ub=pe$pi.ub)
pe2 <- predict(fEp, newmods=c(-1, 0, 0.5), newvi=c(0, 0.02, 0.05))
out$E$pred_new <- list(pred=pe2$pred, pi_lb=pe2$pi.lb, pi_ub=pe2$pi.ub, pi_se=pe2$pi.se)

# ---- F: intercept-only, HCS / HCS (multiple tau2 and gamma2) and predtypes
fF <- rma.mv(yi, vi, random=list(~ outcome | study, ~ outcome | region), struct=c("HCS","HCS"), data=dat,
             control=list(optimizer="nlminb", rel.tol=1e-10))
fFp <- rma.mv(yi, vi, random=list(~ outcome | study, ~ outcome | region), struct=c("HCS","HCS"), data=dat,
              tau2=fF$tau2, rho=fF$rho, gamma2=fF$gamma2, phi=fF$phi)
pf <- predict(fFp)
out$F <- list(vc=vc(fF), pred=list(pred=pf$pred, se=pf$se, pi_lb=pf$pi.lb, pi_ub=pf$pi.ub, t2=pf$tau2.level, g2=pf$gamma2.level))
pf2 <- predict(fFp, tau2.levels=c("o1","o3"), gamma2.levels=c("o2","o2"))
out$F$pred2 <- list(pred=pf2$pred, pi_lb=pf2$pi.lb, pi_ub=pf2$pi.ub, t2=pf2$tau2.level, g2=pf2$gamma2.level)

# ---- G: pi_type variants, test="t"
fG <- rma.mv(yi, vi, mods=~x1, random=list(~1|species, ~1|study), data=dat, test="t", dfs="contain")
fGp <- rma.mv(yi, vi, mods=~x1, random=list(~1|species, ~1|study), data=dat, test="t", dfs="contain", sigma2=fG$sigma2)
out$G <- list(vc=vc(fG))
for (pt in c("riley","t","t7","simple","default")) {
  p <- predict(fGp, newmods=c(-1,0,1), pi.type=pt, newvi=0.01)
  out$G[[pt]] <- list(pred=p$pred, pi_lb=p$pi.lb, pi_ub=p$pi.ub, pi_se=p$pi.se, pi_ddf=if (is.null(p$pi.ddf)) numeric(0) else p$pi.ddf, ddf=p$ddf)
}
fG0 <- rma.mv(yi, vi, random=list(~1|species, ~1|study), data=dat)
fG0p <- rma.mv(yi, vi, random=list(~1|species, ~1|study), data=dat, sigma2=fG0$sigma2)
out$G$vc0 <- vc(fG0)
for (pt in c("riley","t3")) { p <- predict(fG0p, pi.type=pt); out$G[[paste0("z_", pt)]] <- list(pred=p$pred, pi_lb=p$pi.lb, pi_ub=p$pi.ub, pi_ddf=p$pi.ddf) }

# ---- H: vif
fH <- rma.mv(yi, vi, mods=~x1+x2, random=~1|study, data=dat)
fHp <- rma.mv(yi, vi, mods=~x1+x2, random=~1|study, data=dat, sigma2=fH$sigma2)
v0 <- vif(fHp); v1 <- vif(fHp, reestimate=TRUE)
out$H <- list(vc=vc(fH), vif=v0$vifs, vif_re=v1$vifs)
v2 <- vif(fHp, sim=15, seed=42, progbar=FALSE); out$H$sim <- unclass(v2$sim)[,]; out$H$prop <- v2$prop
v3 <- vif(fHp, sim=10, seed=7, reestimate=TRUE, progbar=FALSE); out$H$sim_re <- unclass(v3$sim)[,]; out$H$prop_re <- v3$prop
v4 <- vif(fH, reestimate=TRUE); out$H$vif_re_est <- v4$vifs
# rma.uni with sim + reestimate
fU <- rma(yi, vi, mods=~x1+x2, data=dat)
v5 <- vif(fU, sim=10, seed=3, reestimate=TRUE, progbar=FALSE); out$H$uni_sim_re <- unclass(v5$sim)[,]; out$H$uni_prop_re <- v5$prop; out$H$uni_vif_re <- v5$vifs
writeLines(paste0("const ORACLE = ", tojl(out)), "rma_mv_diagnostics_oracle.jl")
cat("done\n")
