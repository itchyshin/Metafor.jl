# Oracle for test/port/runtests_jh_kana.jl: R's sort() of Japanese character values (ICU collation) and the order of
# factor levels in a meta-regression. Run in a UTF-8 locale with ICU (R's default on macOS):
#   LC_ALL=en_AU.UTF-8 R_LIBS=<Rlib-5.3-4> Rscript make_jh_kana.R
suppressPackageStartupMessages({library(metafor); library(jsonlite)})
stopifnot(capabilities("ICU"))
out <- list(version=as.character(packageVersion("metafor")), collate=Sys.getlocale("LC_COLLATE"), icu=capabilities("ICU"),
            icu_version=unname(extSoftVersion()["ICU"]))
hira <- intToUtf8(c(0x3041:0x3093, 0x3095:0x3096, 0x309D:0x309E), multiple=TRUE)
kata <- intToUtf8(c(0x30A1:0x30F6, 0x30FD:0x30FE), multiple=TRUE)
hand <- c(hira, kata, "ー", "ヴ", "ゔ", "ヷ", "ヺ", "ｱ","ｲ","ｳ","ｶ","ｶﾞ","ｶﾞｸ","ﾊﾟ","ｰ", "ア","イ","ウ","カ","ガ","ガク","パ",
  "ラーメン","らあめん","ラアメン","らーめん","ラ-メン","コーヒー","こおひい","コオヒイ","ケーキ","けいき","スーパー","すうぱあ",
  "、","。","・","「","」","『","』","〜","～","…","‥","〃","々","〆","〇","　","！","？","（","）","＋","＝","＄","％","＆","０","１","９",
  "Ａ","Ｂ","ａ","ｂ","Ａア","ａあ","ＡＢＣ","ABC","abc","1","a","A","b","B","あa","aあ","アa","a1あ","1あ","あ1","あ-","あ。","あ、","あ・い","あい","あ い",
  "㈱","㌀","㍿","ヽ","ヾ","ゝ","ゞ","〱","ㇰ","ㇱ","ク","ｸ","ぐ","グ")
hand <- unique(hand)
out$hand <- hand
out$hand_sorted <- sort(hand)
out$hand_factor_levels <- levels(factor(hand))
# random strings from pools: kana, kana with Latin, punctuation, half-width and full-width
set.seed(20261217)
mk <- function(pool, n=400, lens=1:4) unique(replicate(n, paste(sample(pool, sample(lens, 1), replace=TRUE), collapse="")))
pools <- list(
  kana  = c(hira, kata),
  mixed = c(hira[1:30], kata[1:30], letters[1:6], LETTERS[1:4], "0","1","2"," ","-"),
  punct = c("、","。","・","「","」","〜","ー","…","（","）","！","？","a","b","あ","ア"),
  width = c("ｱ","ｲ","ｳ","ｶ","ﾞ","ﾟ","ｰ","ア","イ","ウ","カ","ガ","Ａ","Ｂ","ａ","ａ","０","１","a","A","1"),
  vowel = c("あ","い","う","え","お","ア","イ","ウ","エ","オ","ー","ら","ラ","め","メ","ん","ン","か","カ"))
rnd <- lapply(pools, mk)
out$random <- unname(rnd); out$random_names <- names(rnd)
out$random_sorted <- unname(lapply(rnd, sort))
# meta-regressions on a Japanese character moderator
dat <- escalc(measure="RR", ai=tpos, bi=tneg, ci=cpos, di=cneg, data=dat.bcg)
fits <- list(
  hirakata = c("ウ","が","ガ","う","か","カ","ウ","が","ガ","う","か","カ","ウ"),
  vowel    = c("ラーメン","らあめん","ラアメン","ラーメン","らあめん","ラアメン","ラーメン","らあめん","ラアメン","ラーメン","らあめん","ラアメン","ラーメン"),
  width    = c("ｱ","ア","あ","ｱ","ア","あ","ｱ","ア","あ","ｱ","ア","あ","ｱ"),
  punct    = c("、","。","a","、","。","a","、","。","a","、","。","a","、"),
  mixed    = c("あA","aあ","アa","Aア","あA","aあ","アa","Aア","あA","aあ","アa","Aア","あA"))
out$data <- list(yi=as.numeric(dat$yi), vi=as.numeric(dat$vi))
out$fits <- lapply(fits, function(g) {
  d <- dat; d$grp <- g
  m <- rma(yi, vi, mods=~grp, data=d)
  list(grp=g, levels=levels(factor(g)), names=rownames(m$beta), coef=as.numeric(m$beta), se=as.numeric(m$se),
       text=capture.output(print(m)))
})
writeLines(toJSON(out, auto_unbox=TRUE, digits=NA, pretty=FALSE), "oracle-jh-kana.json")
