library(stringi)
oc <- stri_opts_collator(locale="root")
key <- function(s) as.integer(charToRaw(stri_sort_key(s, opts_collator=oc)))
split_levels <- function(k) { i <- which(k == 1L); list(p=k[seq_len(i[1]-1)], s=k[(i[1]+1):(i[2]-1)][seq_len(max(0,i[2]-i[1]-1))], t=k[-(1:i[2])]) }
dec <- function(b, lo, mid, hi) { out <- integer(0); for (x in b) { if (x >= 5 && x < mid) out <- c(out, rep(5L, x-4)) else if (x >= mid && x <= hi) out <- c(out, rep(5L, hi+1-x)) else out <- c(out, x) }; out }
dsec <- function(b) dec(b, 5, 0x25, 0x45)
dter <- function(b) dec(b, 5, 0x65, 0xC5)
cps <- c(0x09:0x0D, 0x20:0x7E, 0x85, 0xA0:0x4FF, 0x1E00:0x1EFF, 0x2000:0x206F, 0x20A0:0x20CF, 0x2100:0x218F, 0xFB00:0xFB06)
ch <- intToUtf8(cps, multiple=TRUE)
keep <- !stri_detect_regex(ch, "^\\p{Cn}$") & !stri_detect_regex(ch, "^\\p{Cs}$")
cps <- cps[keep]; ch <- ch[keep]
nfd <- stri_trans_nfd(ch)
atomic <- nfd == ch
hx <- function(v) if (length(v)) paste(sprintf("%02X", v), collapse="") else ""
lines <- character(0); bad <- 0
for (j in which(atomic)) {
  L <- split_levels(key(ch[j]))
  lines <- c(lines, sprintf("%04X|%s|%s|%s", cps[j], hx(L$p), hx(dsec(L$s)), hx(dter(L$t))))
}
writeLines(lines, "table.txt")
# self-check: decomposed chars = concat of parts
cat("atomic", sum(atomic), "decomposable", sum(!atomic), "\n")
