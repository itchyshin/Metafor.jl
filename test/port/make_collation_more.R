# More scripts for the ICU root collation table (src/port/collation_root_more.jl). Same method as make_collation_ja.R, for:
# Armenian U+0530-058F, Hebrew U+0590-05EF and U+05F3-05F4, Devanagari U+0900-097F, Georgian U+10A0-10FF, Hangul jamo
# U+1100-11FF (precomposed Hangul syllables U+AC00-D7A3 decompose canonically into these), Greek extended U+1F00-1FFF,
# Hangul compatibility jamo U+3130-318F. Not included: Thai and Lao (ICU reorders their prefix vowels), Arabic (ICU gives
# the hamza and madda carriers U+0622-0626 their own primary weights through contractions of the decomposed letters, which
# the port does not have) and the Hebrew ligatures U+05F0-05F2 (two collation elements that share a lead byte, so the
# weights ICU writes for them are compressed).
# Run: R_LIBS_SITE= R_LIBS=<lib with stringi> Rscript make_collation_more.R   (writes table_more.txt)
library(stringi)
oc <- stri_opts_collator(locale="root")
key <- function(s) as.integer(charToRaw(stri_sort_key(s, opts_collator=oc)))
split_levels <- function(k) { i <- which(k == 1L); list(p=k[seq_len(i[1]-1)], s=k[(i[1]+1):(i[2]-1)][seq_len(max(0,i[2]-i[1]-1))], t=k[-(1:i[2])]) }
dec <- function(b, lo, mid, hi) { out <- integer(0); for (x in b) { if (x >= 5 && x < mid) out <- c(out, rep(5L, x-4)) else if (x >= mid && x <= hi) out <- c(out, rep(5L, hi+1-x)) else out <- c(out, x) }; out }
# A secondary weight whose lead byte is E2 or higher is two bytes long (ICU writes the high byte, then the low byte); the low byte
# can lie in the range of the common-weight counts and must not be read as one (the Hebrew points and Arabic marks).
dsec <- function(b) { out <- integer(0); i <- 1
  while (i <= length(b)) { x <- b[i]
    if (x >= 0xE2) { out <- c(out, b[i:min(i+1, length(b))]); i <- i + 2 }
    else { out <- c(out, dec(x, 5, 0x25, 0x45)); i <- i + 1 } }
  out }
dter <- function(b) dec(b, 5, 0x65, 0xC5)
cps <- c(0x0530:0x058F, 0x0590:0x05EF, 0x05F3:0x05F4, 0x0900:0x097F, 0x10A0:0x10FF, 0x1100:0x11FF, 0x1F00:0x1FFF, 0x3130:0x318F)
ch <- intToUtf8(cps, multiple=TRUE)
keep <- !stri_detect_regex(ch, "^\\p{Cn}$") & !stri_detect_regex(ch, "^\\p{Cs}$")
cps <- cps[keep]; ch <- ch[keep]
nfd <- stri_trans_nfd(ch)
atomic <- nfd == ch
hx <- function(v) if (length(v)) paste(sprintf("%02X", v), collapse="") else ""
# A character that expands to several collation elements has a primary weight in which ICU has already compressed a
# repeated lead byte (and ends a compressed run with the byte 03); the port joins the weights of single characters
# without that compression. For such a character (compatibility decomposition of two or more characters with the same
# primary weights as the key of the whole) the primary weight is rebuilt from the single characters.
oc1 <- stri_opts_collator(locale="root", strength=1)
k1 <- function(s) { k <- as.integer(charToRaw(stri_sort_key(s, opts_collator=oc1))); k[-length(k)] }
pcp <- function(cp) hx(split_levels(key(intToUtf8(cp)))$p)
lines <- character(0)
for (j in which(atomic)) {
  L <- split_levels(key(ch[j]))
  p <- hx(L$p)
  pc <- utf8ToInt(stri_trans_nfkd(ch[j]))
  if (length(pc) >= 2 && identical(k1(ch[j]), k1(stri_trans_nfkd(ch[j])))) p <- paste(sapply(pc, pcp), collapse="")
  lines <- c(lines, sprintf("%04X|%s|%s|%s", cps[j], p, hx(dsec(L$s)), hx(dter(L$t))))
}
writeLines(lines, "table_more.txt")
cat("atomic", sum(atomic), "decomposable", sum(!atomic), "\n")
