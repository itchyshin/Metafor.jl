.libPaths(c("/Users/z3437171/metafor-work/Rlib-5.3-4", .libPaths()))  # R 5.3-4 private library first
suppressMessages(library(metafor)); stopifnot(packageVersion("metafor") == "5.3.4", startsWith(find.package("metafor"), "/Users/z3437171/metafor-work/Rlib-5.3-4"))
# Oracle: base-R container behaviour (data.frame, list, array, factor, named vector).
# Private-library metafor 5.3-4 labels the run: "R 5.3-4 cross-check". All data simulated.
suppressMessages(library(jsonlite))
suppressMessages(library(metafor))
set.seed(20260101)
cap <- function(x) capture.output(print(x))
k <- 8
df <- data.frame(study = paste0("s", 1:k), yi = round(rnorm(k, 0.2, 0.3), 4),
                 vi = round(runif(k, 0.01, 0.1), 4),
                 grp = factor(sample(c("a", "b", "c"), k, TRUE), levels = c("c", "b", "a")),
                 stringsAsFactors = FALSE, row.names = paste0("r", 1:k))
attr(df, "measure") <- "SMD"
attr(df$yi, "label") <- "effect"
lst <- list(a = 1:3, b = "x", c = list(d = 2.5, e = c(TRUE, NA)))
arr <- array(round(rnorm(12), 3), dim = c(2, 3, 2),
             dimnames = list(c("r1", "r2"), c("c1", "c2", "c3"), c("k1", "k2")))
fac <- factor(c("lo", "hi", NA, "mid", "hi"), levels = c("lo", "mid", "hi"))
nv <- c(tau2 = 0.1234, QE = 12.5, I2 = 55.25)
df2 <- df; attr(df2, "tag") <- "t1"
wd <- c("a", "bb", "ééé", "", NA)

fdesc <- function(f) list(levels = levels(f), codes = as.integer(f), class = class(f),
                          n = length(f), print = cap(f), nlevels = nlevels(f))
outputs <- list(
  RFrame = list(nrow = nrow(df), ncol = ncol(df), names = names(df), rownames = rownames(df),
                class = class(df), dim = dim(df), col_classes = vapply(df, function(c) class(c)[1], ""),
                factor_levels = levels(df$grp), print = cap(df), str_row_names = row.names(df)),
  RList = list(length = length(lst), names = names(lst), class = class(lst),
               classes = vapply(lst, function(x) class(x)[1], ""), nested_names = names(lst$c),
               print = cap(lst)),
  RArray = list(dim = dim(arr), dimnames = dimnames(arr), class = class(arr), length = length(arr),
                values_colmajor = as.vector(arr), print = cap(arr), slice_k1 = cap(arr[, , 1])),
  RFactor = fdesc(fac),
  NamedVec = list(values = unname(nv), names = names(nv), print = cap(nv), class = class(nv),
                  length = length(nv)),
  head = list(default = cap(head(df)), n3 = cap(head(df, 3)), n0 = cap(head(df, 0)),
              nrow_n3 = nrow(head(df, 3)), neg2_nrow = nrow(head(df, -2)),
              vec = head(nv, 2), vec_print = cap(head(nv, 2)), n_gt = nrow(head(df, 100))),
  ncol = list(df = ncol(df), df_empty = ncol(df[, 0, drop = FALSE]), arr_dim2 = dim(arr)[2]),
  nrow = list(df = nrow(df), df_empty = nrow(df[0, ]), arr_dim1 = dim(arr)[1]),
  rownames = list(df = rownames(df), default = rownames(data.frame(x = 1:3)),
                  arr = rownames(arr), vec = rownames(as.matrix(nv))),
  colattrs = list(yi = attributes(df$yi), vi = attributes(df$vi) , grp = attributes(df$grp),
                  study = attributes(df$study)),
  attr = list(measure = attr(df, "measure"), missing = attr(df, "nope"),
              names = attr(df, "names"), class = attr(df, "class"), row_names = attr(df, "row.names"),
              dim_arr = attr(arr, "dim"), levels = attr(fac, "levels")),
  `setattr!` = list(before = attr(df, "tag"), after = attr(df2, "tag"),
                    names_after = names(df2), print_unchanged = identical(cap(df), cap(df2)),
                    all_attr_names = names(attributes(df2))),
  rclass = list(df = class(df), list = class(lst), arr = class(arr), mat = class(matrix(1:4, 2)),
                factor = class(fac), numeric = class(nv), int = class(1:3), chr = class("a"),
                lgl = class(TRUE), rma = class(rma(yi, vi, data = df))),
  rwidth = list(width_option = getOption("width"), nchar_chars = nchar(wd),
                nchar_width = nchar(wd, type = "width"), nchar_bytes = nchar(wd, type = "bytes"),
                formatC_pad = formatC(c("a", "bb"), width = 5), format_pad = format(c("a", "bb"), width = 5))
)
for (nm in c("Python RFrame", "Python RList", "Python RArray", "Python RFactor", "Python NamedVec")) NULL
inputs <- list(df = list(names = names(df), rownames = rownames(df), study = df$study, yi = df$yi,
                         vi = df$vi, grp = as.character(df$grp), grp_levels = levels(df$grp),
                         attrs = list(measure = "SMD"), col_attrs = list(yi = list(label = "effect"))),
               list = lst, array = list(dim = dim(arr), dimnames = dimnames(arr), values_colmajor = as.vector(arr)),
               factor = list(values = as.character(fac), levels = levels(fac)),
               named_vec = list(values = unname(nv), names = names(nv)), width_strings = wd, seed = 20260101)
res <- list(label = "R 5.3-4 cross-check", r_version = R.version.string,
            metafor_version = as.character(packageVersion("metafor")),
            functions = c("Python RFrame", "Python RList", "Python RArray", "Python RFactor", "Python NamedVec",
                          "Julia RFrame", "Julia RList", "Julia RArray", "Julia RFactor", "Julia NamedVec",
                          "head", "ncol", "nrow", "rownames", "colattrs", "attr", "setattr!", "rclass", "rwidth"),
            inputs = inputs, outputs = outputs)
res$outputs$Python <- res$outputs[c("RFrame", "RList", "RArray", "RFactor", "NamedVec")]
writeLines(toJSON(res, auto_unbox = TRUE, digits = NA, na = "string", null = "null", force = TRUE, pretty = TRUE),
           "r_style_frame_and_vector_containers_r534.json")
