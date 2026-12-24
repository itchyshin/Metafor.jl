# j29: the printed form of fmtt() (and the other fmt*() results). R prints a noquote character vector as `[1] z = 2.5000, ...`,
# a quoted one as `[1] "z = 2.5000, ..."`, with R's index labels, width-80 wrapping, names and matrix layout.
# Output: oracle-j29-fmtt-show.json = list(case -> character vector of printed lines, trailing blanks kept).
# Run (from this folder): R_LIBS_SITE= R_LIBS=/Users/z3437171/metafor-work/Rlib-5.3-4 Rscript make_j29_fmtt_show.R
suppressMessages({library(metafor); library(jsonlite)})
options(width=80)
pr <- function(x) capture.output(print(x))
out <- list()
out$fmtt_base <- pr(fmtt(2.5, "z", pval=0.012))
out$fmtt_quote <- pr(fmtt(2.5, "z", pval=0.012, quote=TRUE))
out$fmtt_df <- pr(fmtt(2.5, "t", df=12, pval=0.012))
out$fmtt_F <- pr(fmtt(2.5, "F", df1=2, df2=10, pval=0.012, digits=2, pname="p"))
out$fmtt_long <- pr(fmtt(123456.789, "a rather long test statistic name that goes on and on", df=12, pval=1e-8, digits=3, sep=FALSE))
out$fmtp_vec <- pr(fmtp(c(0.5, 0.0123, 0.00001, NA, 0.9999)))
out$fmtp_vec_quote <- pr(fmtp(c(0.5, 0.0123, 0.00001, NA, 0.9999), quote=TRUE))
out$fmtp_long <- pr(fmtp(seq(0.001, 0.999, length.out=31), pname="p", equal=TRUE, sep=TRUE))   # wraps over several lines
out$fmtp_long12 <- pr(fmtp(seq(0.001, 0.999, length.out=12)))                                 # index labels [1], [10]
out$fmtp_named <- pr(fmtp(c(a=0.5, bb=0.0123, ccc=0.00001)))
out$fmtp_named_quote <- pr(fmtp(c(a=0.5, bb=0.0123, ccc=0.00001), quote=TRUE))
out$fmtp_named_long <- { x <- seq(0.01, 0.99, length.out=25); names(x) <- paste0("study", seq_along(x)); pr(fmtp(x)) }
m <- matrix(c(0.5, 0.0123, 0.00001, 0.7, NA, 0.2), 3, 2, dimnames=list(c("r1", "row2", "r3"), c("A", "colB")))
out$fmtp_matrix <- pr(fmtp(m))
out$fmtp_matrix_quote <- pr(fmtp(m, quote=TRUE))
out$fmtp_matrix_nodimnames <- pr(fmtp(matrix(c(0.5, 0.0123, 0.00001, 0.7, 0.3, 0.2), 3, 2)))
out$fmtp_matrix_wide <- pr(fmtp(matrix(seq(0.001, 0.999, length.out=60), 3, 20, dimnames=list(NULL, paste0("column", 1:20)))))
out$fmtx_vec <- pr(fmtx(c(1.0002, 2.0001, 3)))
out$fmtx_vec_neg <- pr(fmtx(c(-1, 1), flag=" "))
out$fmtx_matrix <- pr(fmtx(matrix(c(1.5, 2.25, 3, 4), 2, 2, dimnames=list(NULL, c("x", "y"))), digits=2))
out$fmtp2_vec <- pr(fmtp2(c(0.5, 0.0123, 0.00001)))
out$fmtx_right_vec <- pr(fmtx(c(10.5, 2, NA, 333.25), digits=1))                    # noquote(right = TRUE): padded on the left
out$fmtx_right_named <- pr(fmtx(c(a=1, bb=22.5)))
out$fmtx_right_matrix <- pr(fmtx(matrix(c(10.5, 2, 3, 444.25), 2, 2, dimnames=list(c("r1", "row2"), c("x", "yy"))), digits=1))
out$fmtx_quote <- pr(fmtx(c(10.5, 2), digits=1, quote=TRUE))
out$vec_boundary <- pr(noquote(rep("0123456789", 8)))                              # 3 + 7 * 11 = 80 per line: exactly 80 fits a vector line
out$mat_boundary <- pr(noquote(matrix(strrep("x", 18), 1, 4)))                      # 4 + 4 * 19 = 80: a matrix block needs width < 80
out$mat_boundary_right <- pr(noquote(matrix(strrep("x", 18), 1, 4), right=TRUE))
out$empty <- pr(noquote(character(0)))
out$empty_named <- pr(noquote(c(a="x")[0]))
out$empty_matrix_cn <- pr(noquote(matrix(character(0), 0, 2, dimnames=list(NULL, c("x", "y")))))
out$empty_matrix <- pr(noquote(matrix(character(0), 0, 2)))
out$quote_escape <- pr(c("a\"b", "c\\d"))
out$single_wide <- pr(noquote(strrep("w", 100)))
# matrices WITHOUT row names: labels `[i,]` right-aligned to width IndexWidth(nr + 1) + 3 (a 9-row matrix has a leading space); without column names `[,j]`
x9 <- matrix(seq(0.01, 0.9, length.out=18), 9, 2); x12 <- matrix(seq(0.01, 0.9, length.out=24), 12, 2)
out$fmtp_matrix_9 <- pr(fmtp(x9))
out$fmtp_matrix_12 <- pr(fmtp(x12))
out$fmtx_matrix_9 <- pr(fmtx(x9, digits=2))
out$fmtx_matrix_12 <- pr(fmtx(x12, digits=2))
out$fmtx_matrix_rn_nocn <- pr(fmtx(matrix(c(1.5, 2.25, 3, 4), 2, 2, dimnames=list(c("a", "bbbbbb"), NULL)), digits=2))
out$fmtp_matrix_nocn_quote <- pr(fmtp(matrix(c(0.5, 0.0123, 0.00001, 0.7), 2, 2), quote=TRUE))
out$fmtx_matrix_12cols <- pr(fmtx(matrix(1:12 + 0.5, 1, 12), digits=1))                 # `[,10]` .. `[,12]` labels, right-aligned
out$fmtp_matrix_12cols <- pr(fmtp(matrix(seq(0.1, 0.9, length.out=12), 1, 12)))
writeLines(toJSON(out, auto_unbox=FALSE), "oracle-j29-fmtt-show.json")
