# Edge cases of rma() fits and their predict(), anova() and confint() (zero degrees of freedom, k <= p, ...; data as hexadecimal doubles). R 4.6.0, metafor 5.3-4, macOS arm64.
# Run from this folder: Rscript make_uni4.R   (writes oracle_uni4.json, read by the runtests_uni4_*.jl suites)
suppressPackageStartupMessages({library(metafor); library(jsonlite)})
C <- fromJSON("uni4_cases.json", simplifyVector=FALSE); outfile <- "oracle_uni4.json"
ishex <- function(s) is.character(s) && length(s)==1 && grepl("^-?0x", s)
dec <- function(v) { if (length(v)==0) return(numeric(0)); o <- rep(NA_real_, length(v)); nn <- !vapply(v, is.null, TRUE); o[nn] <- as.numeric(unlist(v[nn])); o }
dcol <- function(v) { nn <- !vapply(v, is.null, TRUE); if (any(nn) && is.character(v[nn][[1]]) && !ishex(v[nn][[1]])) { o <- rep(NA_character_, length(v)); o[nn] <- unlist(v[nn]); o } else dec(v) }
rows2m <- function(r) do.call(rbind, lapply(r, dec))
hexv <- function(v) { if (is.null(v)) return(NULL); if (is.data.frame(v)) v <- as.matrix(v); if (is.list(v)) v <- unlist(v); if (is.logical(v)) v <- v+0
  if (!is.numeric(v)) return(NULL); if (is.matrix(v)) v <- as.vector(t(v)); v <- as.numeric(v)
  lapply(v, function(z) if (is.na(z)) NULL else if (is.infinite(z)) (if (z>0) "Inf" else "-Inf") else sprintf("%a", z)) }
pick <- function(x, f) { r <- list(); for (n in f) { v <- tryCatch(x[[n]], error=function(e) NULL); h <- hexv(v); if (!is.null(v) && !is.null(h)) r[[n]] <- h }; r }
OUT <- list()
run <- function(id, expr) { w <- character()
  r <- tryCatch(withCallingHandlers({ setTimeLimit(elapsed=60, transient=TRUE); expr }, warning=function(c) { w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning") }),
                error=function(e) { if (nzchar(Sys.getenv("RDBG"))) print(conditionMessage(e)); print(conditionCall(e)); list(`__error__`=substr(conditionMessage(e), 1, 300)) })
  setTimeLimit(elapsed=Inf); if (length(w)) r[["__warnings__"]] <- as.list(unique(substr(w, 1, 200))); OUT[[id]] <<- r; r }
FIT <- c("beta","se","zval","pval","ci.lb","ci.ub","tau2","se.tau2","QE","QEp","QM","QMp","I2","H2","R2","vb","k","p","dfs","ddf")
LS <- c("alpha","se.alpha","zval.alpha","pval.alpha","ci.lb.alpha","ci.ub.alpha","va","QS","QSp")
for (cs in C) { id <- cs$id; options(na.action="na.omit")
  df <- as.data.frame(lapply(cs$data, dcol), stringsAsFactors=FALSE)
  spec <- function(s) if (is.null(s)) NULL else if (!is.null(s$formula)) as.formula(s$formula) else as.matrix(df[, unlist(s$cols), drop=FALSE])
  o <- list(); for (n in names(cs$opt)) { v <- cs$opt[[n]]; o[[n]] <- if (n == "control") v else if (n %in% c("weights","tau2")) dec(if (is.list(v)) v else list(v)) else if (is.list(v)) unlist(v) else v }
  box <- list()
  run(id, { yi <- dec(cs$yi); vi <- dec(cs$vi); args <- c(list(yi=yi, vi=vi), o)
    if (!is.null(cs$mods)) { args$mods <- spec(cs$mods); args$data <- df }
    if (!is.null(cs$scale)) { args$scale <- spec(cs$scale); args$data <- df }
    fit <- do.call(rma, args); box$fit <- fit
    r <- pick(fit, c(FIT, if (inherits(fit, "rma.ls")) LS)); r$logLik <- hexv(as.numeric(logLik(fit))); r })
  for (j in seq_along(cs$ops)) { op <- cs$ops[[j]]; oid <- paste0(id, "#", j, ":", op$op)
    if (is.null(box$fit)) { OUT[[oid]] <- list(`__nofit__`=TRUE); next }
    fit <- box$fit; ao <- list(); for (n in names(op$opt)) { v <- op$opt[[n]]
      ao[[n]] <- if (n %in% c("newmods","newscale","X")) rows2m(v) else if (n=="transf") exp else if (is.list(v)) unlist(v) else v }
    run(oid, switch(op$op,
      predict = { p <- do.call(predict, c(list(fit), ao)); r <- pick(p, c("pred","se","ci.lb","ci.ub","pi.lb","pi.ub")); if (!is.null(ao$addx) && ao$addx) r$X <- hexv(p$X); r },
      fitstats = list(fs=hexv(as.numeric(fitstats(fit)))),
      confint = { cc <- do.call(confint, c(list(fit), ao)); r <- list(random=hexv(cc$random)); if (!is.null(cc$fixed)) r$fixed <- hexv(cc$fixed); r },
      anova = { an <- do.call(anova, c(list(fit), ao)); pick(an, c("QM","QMdf","QMp","QS","QSdf","QSp","zval","pval","Xb","se")) })) }
}
writeLines(toJSON(OUT, auto_unbox=TRUE, null="null"), outfile); cat("n results", length(OUT), "\n")
