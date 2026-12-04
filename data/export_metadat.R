# Export metadat datasets to CSV + JSON codebooks (+ Newick trees, matrix CSVs) from the installed package.
# Usage: Rscript export.R <outdir>
.libPaths(c("/Users/z3437171/metafor-work/Rlib-5.3-4", .libPaths()))
args <- commandArgs(TRUE); out <- args[1]
dir.create(out, showWarnings = FALSE, recursive = TRUE)
stopifnot(requireNamespace("jsonlite"), requireNamespace("ape"))

VERSION <- as.character(packageDescription("metadat")$Version)
LICENCE <- packageDescription("metadat")$License
EXCLUDED <- list(
  "dat.crede2010" = "Rd gives the source as 'personal communication' (data obtained via personal communication), not a published table",
  "dat.landenberger2005" = "source is 'personal communication'",
  "dat.lopez2019" = "source is 'personal communication'",
  "dat.hannum2020" = "source is a web dashboard plus GitHub tracker (COVID-19 Smell Loss Prevalence Tracker); the Rd does not state the upstream repo's licence")

db <- tools::Rd_db("metadat")
unknown <- character()
tg <- function(x) { t <- attr(x, "Rd_tag"); if (is.null(t)) "" else t }
BR <- "\001"  # hard line break placeholder

latex2txt <- function(s) { s <- gsub("\\\\(mathrm|text|textrm|mathit|operatorname)\\{([^}]*)\\}", "\\2", s); gsub("\\\\([a-zA-Z]+)", "\\1", s) }
rdtxt <- function(x) {
  t <- tg(x)
  if (t == "USERMACRO") return("")
  if (t %in% c("TEXT")) { s <- as.character(x); s <- gsub("---", "—", s, fixed = TRUE); s <- gsub("--", "–", s, fixed = TRUE); return(s) }
  if (t %in% c("RCODE", "VERB", "COMMENT")) return(if (t == "COMMENT") "" else as.character(x))
  if (is.character(x) && !is.list(x)) return(paste(x, collapse = ""))
  kids <- function(y) paste(vapply(y, rdtxt, ""), collapse = "")
  if (t == "") return(kids(x))
  switch(t,
    "\\bold" = , "\\emph" = , "\\code" = , "\\pkg" = , "\\link" = , "\\verb" = , "\\url" = , "\\email" = , "\\strong" = ,
    "\\samp" = , "\\file" = , "\\var" = , "\\env" = , "\\option" = , "\\command" = , "\\acronym" = , "\\dfn" = , "\\cite" = , "\\kbd" = ,
    "\\special" = , "\\preformatted" = kids(x),
    "\\sQuote" = paste0("'", kids(x), "'"),
    "\\dQuote" = paste0("\"", kids(x), "\""),
    "\\eqn" = , "\\deqn" = if (length(x) >= 2) rdtxt(x[[2]]) else latex2txt(rdtxt(x[[1]])),
    "\\ifelse" = rdtxt(x[[3]]),
    "\\if" = { f <- paste(unlist(x[[1]]), collapse = ""); if (grepl("text", f)) rdtxt(x[[2]]) else "" },
    "\\Sexpr" = , "\\out" = , "USERMACRO" = , "\\newcommand" = , "\\renewcommand" = "",
    "\\enc" = rdtxt(x[[1]]),
    "\\href" = paste0(rdtxt(x[[2]]), " (", rdtxt(x[[1]]), ")"),
    "\\cr" = BR, "\\tab" = " | ",
    "\\ldots" = , "\\dots" = "...", "\\R" = "R",
    "\\tabular" = paste0(BR, kids(x[[2]]), BR),
    "\\itemize" = , "\\enumerate" = {
      s <- ""; i <- 0
      for (y in x) { if (tg(y) == "\\item") { i <- i + 1; s <- paste0(s, BR, if (t == "\\enumerate") paste0(i, ". ") else "- ") } else s <- paste0(s, rdtxt(y)) }
      paste0(s, BR) },
    "\\describe" = {
      s <- ""
      for (y in x) if (tg(y) == "\\item") s <- paste0(s, BR, rdtxt(y[[1]]), ": ", rdtxt(y[[2]])) else s <- paste0(s, rdtxt(y))
      paste0(s, BR) },
    "\\subsection" = paste0(BR, BR, rdtxt(x[[1]]), ":", BR, rdtxt(x[[2]])),
    "\\item" = kids(x),
    { unknown <<- c(unknown, t); kids(x) })
}
clean <- function(s) {
  s <- enc2utf8(s)
  paras <- strsplit(s, "\n[ \t]*\n")[[1]]
  paras <- vapply(paras, function(p) { p <- gsub("[ \t\n]+", " ", p); p <- gsub(paste0(" *", BR, " *"), BR, p); trimws(p) }, "")
  paras <- paras[nzchar(gsub(BR, "", paras))]
  s <- paste(paras, collapse = "\n\n")
  s <- gsub(paste0(BR, "+"), "\n", s); s <- gsub("\n\n\n+", "\n\n", s)
  trimws(gsub(" +\n", "\n", gsub("\n +", "\n", s)))
}
section <- function(rd, tag) { s <- Filter(function(z) tg(z) == tag, rd); if (length(s)) s[[1]] else NULL }
sectext <- function(rd, tag) { s <- section(rd, tag); if (is.null(s)) NULL else clean(rdtxt(s)) }
rawrd <- function(sec) trimws(paste(as.character(structure(list(sec), class = "Rd")), collapse = ""))

# rows of a \tabular: list(names=, rd_type=, description=)
tabrows <- function(tab) {
  rows <- list(); cells <- list(); cur <- list()
  flush_cell <- function() { cells[[length(cells) + 1]] <<- cur; cur <<- list() }
  flush_row <- function() { flush_cell(); rows[[length(rows) + 1]] <<- cells; cells <<- list() }
  for (y in tab[[2]]) { t <- tg(y); if (t == "\\tab") flush_cell() else if (t == "\\cr") flush_row() else cur[[length(cur) + 1]] <- y }
  flush_row()
  res <- list()
  for (r in rows) {
    if (length(r) < 3) next
    txt <- vapply(r, function(cl) clean(paste(vapply(cl, rdtxt, ""), collapse = "")), "")
    nms <- trimws(strsplit(txt[1], "[, ]+")[[1]]); nms <- nms[nzchar(nms)]
    res[[length(res) + 1]] <- list(names = nms, rd_type = txt[2], description = paste(txt[-(1:2)], collapse = " | "))
  }
  res
}
alltabs <- function(x) { out <- list(); w <- function(y) { if (tg(y) == "\\tabular") out[[length(out) + 1]] <<- y else if (is.list(y)) for (z in y) w(z) }; w(x); out }
rows_of <- function(x) do.call(c, lapply(alltabs(x), tabrows))

fmtnum <- function(v) {
  s <- sprintf("%.15g", v); bad <- !is.na(v) & is.finite(v) & suppressWarnings(as.numeric(s)) != v
  s[bad] <- sprintf("%.17g", v[bad])
  s[is.nan(v)] <- "NaN"; s[!is.nan(v) & is.infinite(v)] <- ifelse(v[!is.nan(v) & is.infinite(v)] > 0, "Inf", "-Inf")
  s[is.na(v) & !is.nan(v)] <- ""; s
}
q <- function(s) paste0("\"", gsub("\"", "\"\"", s, fixed = TRUE), "\"")
colcsv <- function(v) {
  if (is.factor(v)) v <- as.character(v)
  if (is.character(v)) { s <- q(enc2utf8(v)); s[is.na(v)] <- ""; return(s) }
  if (is.logical(v)) { s <- ifelse(v, "TRUE", "FALSE"); s[is.na(v)] <- ""; return(s) }
  if (is.integer(v)) { s <- as.character(v); s[is.na(v)] <- ""; return(s) }
  if (is.double(v)) return(fmtnum(as.vector(v)))
  stop("unsupported column class: ", paste(class(v), collapse = "/"))
}
write_df <- function(df, path) {
  cols <- lapply(df, colcsv)
  lines <- c(paste(q(names(df)), collapse = ","), if (nrow(df)) do.call(paste, c(unname(cols), sep = ",")))
  con <- file(path, "wb"); writeLines(enc2utf8(lines), con, sep = "\n", useBytes = TRUE); close(con)
}
csvtype <- function(v) if (is.factor(v) || is.character(v)) "string" else if (is.logical(v)) "logical" else if (is.integer(v)) "integer" else "double"
rclass <- function(v) if (is.ordered(v)) "ordered factor" else paste(class(v), collapse = "/")

colbook <- function(df, rows, dsname, where) {
  lapply(names(df), function(cn) {
    v <- df[[cn]]
    hit <- Filter(function(r) cn %in% r$names, rows)
    if (!length(hit)) { cat("NOTE no Rd description:", dsname, where, cn, "\n"); nodesc <<- c(nodesc, paste0(dsname, if (nzchar(where)) paste0("$", where), ": ", cn)) }
    e <- list(name = cn, r_class = rclass(v), csv_type = csvtype(v),
              rd_type = if (length(hit)) hit[[1]]$rd_type else NULL,
              description = if (length(hit)) hit[[1]]$description else NULL,
              n_missing = sum(is.na(v)))
    if (!length(hit)) e$description_note <- "this column is not listed in the \\format table of the Rd file"
    if (is.factor(v)) { e$levels <- I(levels(v)); e$ordered <- is.ordered(v) }
    if (!is.null(attr(v, "measure"))) e$escalc_measure <- attr(v, "measure")
    e[!vapply(e, is.null, NA)]
  })
}
dfinfo <- function(df, dsname, where) {
  info <- list(nrow = nrow(df), ncol = ncol(df))
  rn <- rownames(df)
  if (!identical(rn, as.character(seq_len(nrow(df))))) info$row_names <- I(rn)
  if (!is.null(attr(df, "yi.names"))) info$escalc <- list(yi.names = I(attr(df, "yi.names")), vi.names = I(attr(df, "vi.names")),
                                                         digits = if (!is.null(attr(df, "digits"))) as.list(attr(df, "digits")) else NULL)
  info
}
write_tree <- function(tr, path) {
  bl <- tr$edge.length; d <- 15
  if (!is.null(bl) && any(as.numeric(sprintf("%.15g", bl)) != bl)) d <- 17
  ape::write.tree(tr, file = path, digits = d)
  back <- ape::read.tree(path)
  ok <- isTRUE(all.equal(back, tr, use.edge.length = TRUE, use.tip.label = TRUE)) && identical(sort(back$tip.label), sort(tr$tip.label))
  if (!ok) cat("WARN tree round-trip differs:", path, "\n")
  list(n_tips = length(tr$tip.label), n_nodes = tr$Nnode, has_branch_lengths = !is.null(bl), rooted = ape::is.rooted(tr),
       ultrametric = if (!is.null(bl)) ape::is.ultrametric(tr) else NULL)
}

items <- data(package = "metadat")$results[, "Item"]
aliasmap <- list(); for (rn in names(db)) for (z in db[[rn]]) if (tg(z) == "\\alias") aliasmap[[paste(unlist(z), collapse = "")]] <- rn
index <- list(); excluded <- list(); nodesc <- character(); rdextra <- character()
for (n in items) {
  if (n %in% names(EXCLUDED)) { excluded[[length(excluded) + 1]] <- list(name = n, reason = EXCLUDED[[n]]); next }
  e <- new.env(); data(list = n, package = "metadat", envir = e); x <- get(n, e)
  rd <- db[[paste0(n, ".Rd")]]; if (is.null(rd)) { rd <- db[[aliasmap[[n]]]]; cat("NOTE", n, "documented in", aliasmap[[n]], "\n") }; stopifnot(!is.null(rd))
  fmt <- section(rd, "\\format")
  cb <- list(name = n, title = sectext(rd, "\\title"), description = sectext(rd, "\\description"),
             r_class = I(class(x)))
  concepts <- unlist(lapply(Filter(function(z) tg(z) == "\\concept", rd), function(z) clean(rdtxt(z))))
  files <- character()
  if (is.data.frame(x)) {
    f <- paste0(n, ".csv"); write_df(x, file.path(out, f)); files <- f
    cb$kind <- "data.frame"; cb$file <- f
    cb <- c(cb, dfinfo(x, n, ""))
    rr <- rows_of(fmt); cb$columns <- colbook(x, rr, n, "")
    un <- setdiff(unlist(lapply(rr, `[[`, "names")), names(x)); if (length(un)) { cb$rd_rows_without_column <- I(un); rdextra <- c(rdextra, paste0(n, ": ", paste(un, collapse = ", "))) }
    # format text without the column table
    ftxt <- clean(paste(vapply(Filter(function(z) tg(z) != "\\tabular", fmt), rdtxt, ""), collapse = ""))
    if (nzchar(ftxt)) cb$format_note <- ftxt
  } else {
    cb$kind <- "list"
    # element-specific descriptions from \describe, else shared tables
    desc <- list(); dtabs <- list()
    for (y in fmt) if (tg(y) == "\\describe") for (it in y) if (tg(it) == "\\item") {
      en <- clean(rdtxt(it[[1]]))
      desc[[en]] <- clean(paste(vapply(Filter(function(z) tg(z) != "\\tabular", it[[2]]), rdtxt, ""), collapse = ""))
      dtabs[[en]] <- rows_of(it[[2]])
    }
    shared <- if (length(dtabs)) list() else rows_of(fmt)
    ftxt <- clean(paste(vapply(Filter(function(z) !(tg(z) %in% c("\\tabular", "\\describe")), fmt), rdtxt, ""), collapse = ""))
    if (nzchar(ftxt)) cb$format_note <- ftxt
    cb$list_note <- paste0("The R object is a list of ", length(x), " elements (", paste(names(x), collapse = ", "),
                           "). Each element is stored in its own file named <dataset>.<element>.<ext>: data frames and numeric vectors as CSV, ",
                           "matrices as CSV with row names in the first column and column names in the header, phylogenetic trees (class phylo) as Newick (.nwk). ",
                           "In R the object is accessed as ", n, "$<element>.")
    els <- list()
    for (en in names(x)) {
      v <- x[[en]]; el <- list(name = en, r_class = I(class(v)))
      if (!is.null(desc[[en]])) el$description <- desc[[en]]
      if (is.data.frame(v)) {
        f <- paste0(n, ".", en, ".csv"); write_df(v, file.path(out, f))
        el$kind <- "data.frame"; el$file <- f; el <- c(el, dfinfo(v, n, en))
        el$columns <- colbook(v, if (!is.null(dtabs[[en]])) dtabs[[en]] else shared, n, en)
      } else if (inherits(v, "phylo")) {
        f <- paste0(n, ".", en, ".nwk"); el$kind <- "phylo"; el$file <- f; el$format <- "Newick (ape::write.tree)"
        el <- c(el, write_tree(v, file.path(out, f)))
      } else if (is.matrix(v)) {
        f <- paste0(n, ".", en, ".csv"); el$kind <- "matrix"; el$file <- f
        stopifnot(is.numeric(v), !is.null(rownames(v)), !is.null(colnames(v)))
        lines <- c(paste(q(c("", colnames(v))), collapse = ","),
                   vapply(seq_len(nrow(v)), function(i) paste(c(q(rownames(v)[i]), fmtnum(v[i, ])), collapse = ","), ""))
        con <- file(file.path(out, f), "wb"); writeLines(enc2utf8(lines), con, sep = "\n", useBytes = TRUE); close(con)
        el$nrow <- nrow(v); el$ncol <- ncol(v); el$symmetric <- isSymmetric(unname(v))
        el$layout <- "first column = row names (header cell empty); header = column names"
      } else if (is.atomic(v) && is.null(dim(v))) {
        f <- paste0(n, ".", en, ".csv"); el$kind <- "vector"; el$file <- f
        df <- if (is.null(names(v))) data.frame(x = as.vector(v)) else data.frame(name = names(v), x = as.vector(v))
        names(df)[ncol(df)] <- en
        write_df(df, file.path(out, f)); el$length <- length(v); el$csv_type <- csvtype(v); el$n_missing <- sum(is.na(v))
        el$layout <- paste0("one column named '", en, "'", if (!is.null(names(v))) " plus a 'name' column with the vector names" else "")
        if (!is.null(attr(v, "measure"))) el$escalc_measure <- attr(v, "measure")
      } else stop("unhandled element ", n, "$", en)
      a <- setdiff(names(attributes(v)), c("names", "row.names", "class", "dim", "dimnames", "levels", "yi.names", "vi.names", "digits", "measure", "ni", "order"))
      if (length(a)) el$other_r_attributes <- I(a)
      files <- c(files, f); els[[length(els) + 1]] <- el
    }
    cb$elements <- els
  }
  if (length(concepts)) cb$concepts <- I(concepts)
  det <- sectext(rd, "\\details"); if (!is.null(det)) cb$details <- det
  src <- section(rd, "\\source")
  cb$source <- if (!is.null(src)) clean(rdtxt(src)) else NULL
  cb$source_rd <- if (!is.null(src)) rawrd(src) else NULL
  cb$metadat_version <- VERSION
  cb$licence <- LICENCE
  cb$licence_note <- "Data redistributed from the R package metadat (licence GPL (>= 2)); cite the original source given in 'source'."
  cb$export <- list(encoding = "UTF-8", na = "empty unquoted field", strings = "always double-quoted (so \"\" is an empty string, not NA)",
                    factors = "written as their level labels (strings); levels listed in the codebook", numbers = "shortest of %.15g / %.17g that reproduces the R double exactly",
                    exported_with = paste0(R.version.string, ", metadat ", VERSION, ", ape ", packageVersion("ape")))
  cb <- cb[!vapply(cb, is.null, NA)]
  jf <- paste0(n, ".json")
  writeLines(enc2utf8(jsonlite::toJSON(cb, auto_unbox = TRUE, pretty = TRUE, null = "null", digits = NA)), file.path(out, jf), useBytes = TRUE)
  files <- c(files, jf)
  ent <- list(name = n, title = cb$title, kind = cb$kind, codebook = jf, files = I(setdiff(files, jf)),
              bytes = sum(file.size(file.path(out, files))))
  if (is.data.frame(x)) { ent$nrow <- nrow(x); ent$ncol <- ncol(x) } else ent$elements <- I(names(x))
  index[[length(index) + 1]] <- ent
}
idx <- list(source_package = "metadat", metadat_version = VERSION, licence = LICENCE,
            n_datasets = length(index), n_tabular = sum(vapply(index, function(z) z$kind == "data.frame", NA)),
            n_list = sum(vapply(index, function(z) z$kind == "list", NA)),
            datasets = index, excluded = excluded,
            excluded_note = "Not bundled: the source rights of these datasets are doubtful (personal communication or an upstream licence not stated). Load them from the R package metadat.")
writeLines(enc2utf8(jsonlite::toJSON(idx, auto_unbox = TRUE, pretty = TRUE, digits = NA)), file.path(out, "index.json"), useBytes = TRUE)
cat("datasets:", length(index), " excluded:", length(excluded), "\n")
cat("COLUMNS WITHOUT RD ROW:\n"); cat(nodesc, sep = "\n"); cat("RD ROWS WITHOUT COLUMN:\n"); cat(rdextra, sep = "\n")
cat("unknown Rd tags:", unique(unknown), "\n")
