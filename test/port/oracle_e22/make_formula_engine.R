# SPDX-License-Identifier: GPL-2.0-only
# Oracle for the formula engine: R's model.matrix() (as rma.uni() calls it, with na.action = "na.pass") on generated
# formulas and data sets. Simulated data only. Values are written as hexadecimal doubles.
# Run: Rscript make_formula_engine.R   (writes formula_engine.json next to this file)
library(jsonlite)
set.seed(20261222)
k <- 12
mk <- function(na) {
   x  <- c(-1, 2, 0.5, 1, -2, 3, -1.5, 2, 1, -3, 0.25, 4)
   z  <- c(1, 2, 3, 4, 5, 6, 7, 8, 9, 11, 2.5, 0.5)
   n  <- c(1, 2, 3, 1, 2, 3, 1, 2, 3, 1, 2, 3)
   m  <- c(10, 10, 20, 20, 10, 20, 10, 20, 10, 20, 20, 10)
   h  <- c(0.5, 1.5, 0.5, 1.5, 2.5, 2.5, 0.5, 1.5, 2.5, 0.5, 1.5, 2.5)
   b  <- c(TRUE, FALSE, TRUE, FALSE, TRUE, FALSE, TRUE, FALSE, TRUE, TRUE, FALSE, FALSE)
   a  <- c(TRUE, TRUE, FALSE, FALSE, TRUE, TRUE, FALSE, FALSE, TRUE, FALSE, TRUE, FALSE)
   s  <- c("lo", "hi", "mid", "lo", "hi", "mid", "lo", "hi", "mid", "lo", "hi", "mid")
   g  <- c("B", "a", "B", "a", "c", "c", "a", "B", "c", "a", "B", "c")
   f  <- factor(c("p", "q", "r", "p", "q", "r", "r", "q", "p", "p", "q", "r"), levels = c("r", "p", "zz", "q"))
   o  <- factor(c("s", "m", "l", "s", "m", "l", "l", "m", "s", "s", "m", "l"), levels = c("s", "m", "l"), ordered = TRUE)
   one <- rep("only", k)
   n1  <- rep(1, k)
   tt  <- rep(TRUE, k)
   # w: zeros and negative values (log(0), 1/0, sqrt(-1)); u: numbers whose as.character() is not the plain decimal;
   # i: an integer column; d: digit strings; e: a factor with two declared levels of which one is used; e3: a factor
   # with one used level and two empty ones; q: a string column that is constant once the missing rows are set aside
   w  <- c(0, 1, -1, 2, 0, 4, -2, 1, 2, 4, 1, 0)
   u  <- c(1e5, 1e-5, 0.1 + 0.2, 123456.7, 1e5, 1e-5, 0.1 + 0.2, 123456.7, 1e15, 1e15, 1/3, 1/3)
   i  <- c(10L, 9L, 2L, 10L, 9L, 2L, 100000L, 100000L, 2L, 9L, 10L, 2L)
   d  <- c("10", "9", "2", "10", "9", "2", "2", "9", "10", "10", "9", "2")
   e  <- factor(rep("a", k), levels = c("a", "b"))
   e3 <- factor(rep("v", k), levels = c("u", "v", "w"))
   q  <- rep("same", k)
   if (na != "clean") {
      mis <- if (na == "nan") NaN else NA
      x[3] <- mis; n[4] <- mis; b[5] <- NA; s[6] <- NA; f[7] <- NA; o[8] <- NA; h[2] <- mis; u[9] <- mis; i[1] <- NA; d[12] <- NA
      w[11] <- mis; q[2] <- NA; a[10] <- NA
   }
   data.frame(x = x, z = z, n = n, m = m, h = h, b = b, a = a, s = s, g = g, f = f, o = o, one = one, n1 = n1, tt = tt,
              w = w, u = u, i = i, d = d, e = e, e3 = e3, q = q, stringsAsFactors = FALSE)
}
dsets <- list(clean = mk("clean"), na = mk("na"), nan = mk("nan"))

num  <- c("x", "z")
cat2 <- c("n", "b", "s", "f", "o", "a", "g", "m")           # used as plain terms
wrap <- c("factor(n)", "as.factor(n)", "factor(m)", "factor(h)", "factor(b)", "factor(s)", "factor(f)", "as.factor(f)", "factor(o)",
          "factor(n, levels = c(3, 2, 1))", "factor(n, levels = c(1, 2))", "factor(n, levels = 1:4)",
          "factor(n, ordered = TRUE)", "factor(n, labels = c(\"a\", \"b\", \"c\"))", "factor(n, exclude = 2)",
          "factor(s, levels = c(\"mid\", \"lo\", \"hi\"))", "factor(s, levels = c(\"mid\", \"lo\"))", "factor(n, c(2, 3, 1))",
          "factor(n, levels = c(1, 2, 3), labels = c(\"u\", \"v\", \"u\"))", "factor(n, labels = \"L\")", "factor(f, ordered = TRUE)",
          "factor(o, ordered = FALSE)", "factor(s, levels = c(\"hi\", \"lo\", \"mid\"), ordered = TRUE)", "factor(x)",
          "factor(n, levels = c(3, 3, 1))", "factor(n, labels = c(\"a\", \"b\"))", "factor(n, exclude = NULL)", "factor(b, levels = c(TRUE, FALSE))",
          "factor(m, levels = c(20, 10))", "factor(g, exclude = \"c\")", "factor(n, exclude = c(1, 2))", "factor(n, levels = 2)",
          "factor(u)", "factor(i)", "as.factor(i)", "factor(d)", "factor(w)", "factor(e3, levels = c(\"w\", \"v\"))", "factor(a)",
          "factor(n, levels = c(4, 3, 2, 1))", "factor(n, levels = 3:1, ordered = TRUE)", "factor(n, 1:3, c(\"x\", \"y\", \"z\"))",
          "factor(s, exclude = c(\"lo\", NA))", "factor(n, ordered = FALSE)", "factor(n, levels = c(1, 2), labels = c(\"p\", \"q\"))",
          "factor(i, levels = c(2, 9, 10))", "factor(b, labels = c(\"no\", \"yes\"))", "factor(n, levels = c(1, 2, 3, NA))",
          "factor(x = n)", "factor(n, levels = c(\"3\", \"1\", \"2\"))", "factor(n, nmax = 3)", "factor(o, levels = c(\"l\", \"m\", \"s\"))")
fun  <- c("I(x^2)", "log(z)", "sqrt(z)", "exp(x)", "abs(x)", "I(x * z)", "poly(z, 2)", "poly(z, 2, raw = TRUE)", "I(b)", "I(x/z)",
          "I(z - 5)", "log(z, 2)", "I(n)", "poly(z, degree = 3)", "log10(z)", "I(-x)", "log(w)", "sqrt(w)", "I(1/w)", "I(0/w)", "I(w^0.5)",
          "I(x^2.5)", "I(2^x)", "abs(b)", "I(b * 1)", "I(a)", "log2(z)", "I((x + z)^2)", "I(x + 1e-3)", "exp(-x)", "i", "w", "u", "d",
          "poly(x, 2)", "poly(x, 2, raw = TRUE)", "poly(x, degree = 2, raw = TRUE)", "I(z^-1)", "I(-z^2)", "I(x - -1)")
bad  <- c("one", "n1", "tt", "factor(n1)", "factor(one)", "factor(tt)", "e", "factor(e)", "as.factor(e)", "e3", "factor(e3)", "q", "factor(q)")
pool <- c(num, cat2, wrap, fun)
T1 <- c("~ A", "~ 0 + A", "~ A - 1", "~ -1 + A", "~ A + 0", "~ 1 + A")
T2 <- c("~ A + B", "~ A:B", "~ A*B", "~ A + A:B", "~ 0 + A:B", "~ 0 + A + A:B", "~ A*B - A", "~ A/B", "~ 0 + A + B", "~ A:B - 1",
        "~ B + A:B", "~ 0 + A*B", "~ A*B - B - 1", "~ A + B - A", "~ 0 + A/B", "~ A:B + A")
T3 <- c("~ (A + B + C)^2", "~ A*B*C", "~ A:B:C", "~ A*B*C - A:B:C", "~ A + B:C", "~ A:B + A:C", "~ 0 + A:B + A:C", "~ A/B/C", "~ (A + B)/C",
        "~ A*B + C", "~ 0 + A + B:C", "~ A + B + C + A:B:C", "~ (A + B + C)^3 - 1", "~ A:B:C - 1", "~ A*(B + C)", "~ A + B*C - B")
sub <- function(tpl, v) { for (i in seq_along(v)) tpl <- gsub(LETTERS[i], v[i], tpl, fixed = TRUE); tpl }
forms <- c("~ 0", "~ 1", "~ -1", "~ 0 + 1", "~ 1 - 1", "~ x + x", "~ x - x", "~ n + s - s", "~ s + one - one",
           "~ x - 0", "~ +x", "~ 0 + x + 1", "~ 1 + x - 1 + 1", "~ x:x", "~ s:s", "~ b:b", "~ x*x", "~ (x)", "~ ((x + s))", "~ x^2", "~ s^2",
           "~ (x + z)^2", "~ (x + z + s)^2 - x:z", "~ x/s", "~ s/x", "~ b/x", "~ x/b", "~ x %in% s", "~ s + x %in% s", "~ s/g", "~ s/b/x",
           "~ a:b", "~ 0 + a + b", "~ 0 + a:b", "~ a*b*n", "~ a*b*s", "~ b + I(b)", "~ b + I(b * 1)", "~ poly(z, 2):s", "~ poly(z, 2)*b",
           "~ b:x + b", "~ b:x + x", "~ x:b", "~ 0 + x:b", "~ 0 + b:x + b", "~ b:s", "~ s:b", "~ 0 + b:s", "~ b:s + s", "~ b:s + b",
           "~ b:x:z", "~ b:s:x", "~ b*s*x - b", "~ b*x - x", "~ b*x - b", "~ tt:x", "~ tt + x", "~ tt*x", "~ 0 + tt", "~ tt:b",
           "~ x + offset(z)", "~ .", "~ x + .", "~ I(s == \"lo\")", "~ s == \"lo\"", "~ n == 2", "~ !b", "~ b + !b", "~ x > 0", "~ I(x > 0)",
           "~ scale(x)", "~ x + `z`", "~ log(x + 3)", "~ x + (1)", "~ x - (1)", "~ x + (0)", "~ -x", "~ x + -z", "~ 1 + (x - 1)", "~ 0:x",
           "~ x:1", "~ 1:x", "~ x*1", "~ x*0", "~ 0 + 0", "~ 1 + 1", "~ 2", "~ x + 2", "~ x - 2", "~ ifelse(b, 1, 2)", "~ as.numeric(b)",
           "~ as.numeric(s == \"lo\")", "~ factor(b):x", "~ factor(n > 1)", "~ factor(n):factor(m)", "~ 0 + factor(n):factor(m)",
           "~ e + x", "~ e:x", "~ x:e", "~ e3:x", "~ x + q", "~ q:x", "~ x:one", "~ one:x", "~ 0 + one", "~ 0 + e", "~ 0 + one:x",
           "~ f:o", "~ 0 + o", "~ 0 + o:x", "~ o:x", "~ x:o", "~ o:s", "~ 0 + o + s", "~ 0 + s + o", "~ s %in% g", "~ g/s - g",
           "~ x + s + g + x:s:g", "~ (s + g + b)^2", "~ (s + g + b)^3", "~ s*g*b - s:g:b", "~ s:g:b", "~ 0 + s:g:b", "~ x:z:w", "~ 0 + x:z:w",
           "~ x:0", "~ 0*x", "~ 1*x", "~ x/1", "~ 1/x", "~ z + x:0", "~ z + x*0", "~ z*(x - 1)", "~ z:(x - 1)", "~ z:(x + 0)", "~ (z + 1):x",
           "~ (z + 0)*x", "~ (z - 1)/x", "~ (z + x - 1)^2", "~ s*(b - 1)", "~ (s - 1):x", "~ (s + 0)/x", "~ x - (z - 1)", "~ x + z - (z + 1)",
           "~ 0 + x*1", "~ (x + s - 1)^2", "~ -1 + s*x", "~ s*x + 0", "~ (0 + s)*x", "~ I(-x^2)", "~ I(-x*z)", "~ I(-(x^2))", "~ I(2^-x)",
           "~ I(-x:z)", "~ I(x^2^0.5)",
           # spellings that R deparses into its own form for the column names
           "~ I(x + 100000)", "~ I(x+1e5)", "~ I(x*1e-3)", "~ I(x + 1e-5)", "~ I(x + 123456.7)", "~ factor(n,levels=c(3,2,1))",
           "~ factor(s, levels = c('mid', 'lo', 'hi'))", "~ I( x ^ 2 )", "~ x:z + I(x*z)", "~ poly(z,2)", "~ poly(z,degree=2,raw=TRUE)",
           "~ I(z/2)", "~ I((z))", "~ I(z*(x+1))", "~ I(z-x-1)", "~ I(z-(x-1))", "~ I(z/(x*2))", "~ I(-(z))", "~ I(+z)", "~ I(2*z)", "~ I(.5*z)",
           "~ I(5e-1*z)", "~ I(z^2^2)", "~ I((z^2)^2)", "~ I(z^(1/2))", "~ log(z+1)", "~ exp(-(x^2)/2)", "~ factor(n , levels = c( 3 , 2 , 1 ))",
           "~ I(x + 1e15)", "~ I(x + 1e-15)", "~ I(x + 0.1234567890123456)", "~ I(x * 1000000)", "~ I(x + 2.50)", "~ I(x + 1E2)", "~ I(z %/% 2)",
           "~ factor(n,levels=3:1)", "~ factor(n, levels = c(1e0, 2, 3))", "~ factor(m, levels = c(1e1, 20))", "~ factor(n,labels=c('a','b','c'))",
           "~x", "~x+s", "~ x+s -1", "~0+s", "~ s*x-1", "~ I(-2^2 + x)", "~ x - (z + 0)", "~ x + z - (1 + z)", "~ 0 + x + z - (z + 1)", "~ I(z - 1 - 1)", "~ I(z/2/2)", "~ I(z - (1 - 1))", "~ I(z^2 * -1)")
for (tpl in T1) for (v in c(pool, bad)) forms <- c(forms, sub(tpl, v))
light <- c(num, cat2, "factor(n)", "factor(n, levels = c(3, 2, 1))", "I(x^2)", "factor(n, ordered = TRUE)", "factor(m)", "log(z)",
           "d", "i", "factor(i)", "w", "e", "factor(n, levels = c(1, 2))", "I(b)", "b", "a")
for (tpl in T2) for (r in 1:22) { v <- sample(light, 2); forms <- c(forms, sub(tpl, v)) }
for (tpl in T2) for (r in 1:3) { v <- c(sample(bad, 1), sample(light, 1))[sample(2)]; forms <- c(forms, sub(tpl, v)) }
for (tpl in T3) for (r in 1:14) { v <- sample(light, 3); forms <- c(forms, sub(tpl, v)) }
forms <- unique(forms)

hex <- function(v) ifelse(is.na(v), "NA", sprintf("%a", v))
cases <- list(); nsame <- 0; ndiff <- character(0)
for (fs in forms) {
   prev <- NULL
   for (dn in names(dsets)) {
      dat <- dsets[[dn]]
      options(na.action = "na.pass")
      res <- tryCatch({
         M <- suppressWarnings(model.matrix(as.formula(fs), data = dat))
         list(ok = TRUE, names = I(as.character(colnames(M))), nrow = nrow(M), ncol = ncol(M), x = I(hex(c(M))))
      }, error = function(e) list(ok = FALSE, error = conditionMessage(e)))
      # the data set "nan" (NaN where "na" has NA in a number) is not part of the oracle: a Julia number has no NA, so the
      # port reads NaN as NA. Only the count of formulas for which R tells the two apart is kept (R's factor() makes
      # "NaN" a level of its own).
      if (dn == "nan") {
         if (identical(res[names(res) != "error"], prev[names(prev) != "error"])) nsame <- nsame + 1 else ndiff <- c(ndiff, fs)
         next
      }
      prev <- res
      cases[[length(cases) + 1]] <- c(list(data = dn, formula = fs), res)
   }
}
cols <- function(dat) lapply(names(dat), function(nm) {
   v <- dat[[nm]]
   ty <- if (is.ordered(v)) "ord" else if (is.factor(v)) "fct" else if (is.logical(v)) "lgl" else if (is.character(v)) "chr" else "num"
   if (ty == "num" && is.integer(v)) ty <- "int"
   list(name = nm, type = ty, values = I(if (is.factor(v)) as.character(v) else if (ty == "num") hex(v) else v),
        levels = I(if (is.factor(v)) levels(v) else character(0)))
})
out <- list(meta = list(R = R.version.string, collate = Sys.getlocale("LC_COLLATE"), k = k, n_formulas = length(forms), n_cases = length(cases),
                        n_nan_same_as_na = nsame, n_nan_differs_from_na = length(ndiff), nan_differs_examples = I(head(ndiff, 5))),
            data = lapply(dsets[c("clean", "na")], cols), cases = cases)
writeLines(toJSON(out, auto_unbox = TRUE, na = "null", digits = NA), "formula_engine.json")
cat("formulas", length(forms), "cases", length(cases), "R errors", sum(!sapply(cases, function(c) c$ok)), "\n")
