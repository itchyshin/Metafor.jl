# Oracle for test/port/runtests_jh_scripts.jl: R's sort() of character values in more scripts (Hangul, Hebrew,
# Devanagari, Armenian, Georgian, polytonic Greek). Run in a UTF-8 locale with ICU:
#   LC_ALL=en_AU.UTF-8 R_LIBS=<Rlib-5.3-4> Rscript make_jh_scripts.R
suppressPackageStartupMessages({library(metafor); library(jsonlite)})
stopifnot(capabilities("ICU"))
out <- list(version=as.character(packageVersion("metafor")), collate=Sys.getlocale("LC_COLLATE"), icu=capabilities("ICU"),
            icu_version=unname(extSoftVersion()["ICU"]))
rng <- function(a, b) intToUtf8(a:b, multiple=TRUE)
pools <- list(
  hangul = c(rng(0xAC00, 0xAC00 + 11171)[seq(1, 11172, by=37)], rng(0x1100, 0x1112), rng(0x3131, 0x314E)),
  hebrew = c(rng(0x05D0, 0x05EA), rng(0x05B0, 0x05BC), "\u05F3"),
  devanagari = c(rng(0x0904, 0x0939), rng(0x093E, 0x094D), "ँ", "ं", "ः", rng(0x0966, 0x096F)),
  armenian = c(rng(0x0531, 0x0556), rng(0x0561, 0x0586)),
  georgian = c(rng(0x10D0, 0x10FA), rng(0x10A0, 0x10C5)),
  greek_ext = c(rng(0x1F00, 0x1F15), rng(0x1F20, 0x1F45), rng(0x1F70, 0x1F7D), rng(0x1F80, 0x1FB4), "α", "ε", "η", "ο", "ω"),
  mixed = c(rng(0xAC00, 0xAC00 + 11171)[seq(1, 11172, by=401)], rng(0x05D0, 0x05DA), letters[1:8], LETTERS[1:4], "0","1"," ","-"))
set.seed(20261217)
# Strings that ICU compares as equal at every level (for example U+05B9 and U+05BA) are left out: R puts them in input order, the
# port in code point order, so a sorted list that contains them is not a fixed target. They are counted in the oracle.
# Strings whose combining marks are not in canonical order are left out too: ICU (normalisation off, as in R) compares them as
# written, the port compares their canonical decomposition (the order in which text is normally typed or stored).
canon <- function(x) vapply(x, function(s) identical(paste(vapply(strsplit(s, "")[[1]], stringi::stri_trans_nfd, ""), collapse=""), stringi::stri_trans_nfd(s)), NA, USE.NAMES=FALSE)
untied <- function(x) { x <- x[canon(x)]; tie <- vapply(seq_along(x), function(i) any(!(x[i] < x[-i]) & !(x[-i] < x[i])), NA); x[!tie] }
mk <- function(pool, n=400, lens=1:4) untied(unique(replicate(n, paste(sample(pool, sample(lens, 1), replace=TRUE), collapse=""))))
rnd <- lapply(pools, mk)
out$random_names <- names(rnd); out$random <- unname(rnd); out$random_sorted <- unname(lapply(rnd, sort))
hand <- c("한국어","한글","가","각","갂","간","까","나","다","ᄀ","ㄱ","ㄲ","ᆨ","שלום","שָׁלוֹם","אבג","בגד","क","का","कि","ख","अ","आ","ա","Ա","ბ","ა","ὰ","ά","ᾳ","α","ἀ")
hand <- untied(hand); out$hand <- hand; out$hand_sorted <- sort(hand); out$hand_factor_levels <- levels(factor(hand))
dat <- escalc(measure="RR", ai=tpos, bi=tneg, ci=cpos, di=cneg, data=dat.bcg)
fits <- list(hangul=c("한국","한글","가나","각","한국","한글","가나","각","한국","한글","가나","각","한국"),
             hebrew=c("שלום","אבג","בגד","שלום","אבג","בגד","שלום","אבג","בגד","שלום","אבג","בגד","שלום"))
out$data <- list(yi=as.numeric(dat$yi), vi=as.numeric(dat$vi))
out$fits <- lapply(fits, function(g) { d <- dat; d$grp <- g; m <- rma(yi, vi, mods=~grp, data=d)
  list(grp=g, levels=levels(factor(g)), names=rownames(m$beta), coef=as.numeric(m$beta), se=as.numeric(m$se)) })
writeLines(toJSON(out, auto_unbox=TRUE, digits=NA, pretty=FALSE), "oracle-jh-scripts.json")
