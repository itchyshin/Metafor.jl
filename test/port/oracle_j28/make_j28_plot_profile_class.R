# Oracle: R's error text for plot.profile.rma(1). Run: R_LIBS_SITE= R_LIBS=/Users/z3437171/metafor-work/Rlib-5.3-4 Rscript make_j28_plot_profile_class.R
suppressMessages(library(metafor))
pdf(NULL)
for (obj in list(1, list(a = 1), "x")) {
  msg <- tryCatch({plot(structure(obj, class = if (is.list(obj)) "list" else NULL)); NA}, error = function(e) conditionMessage(e))
  m2 <- tryCatch({metafor:::plot.profile.rma(obj); NA}, error = function(e) conditionMessage(e))
  cat(m2, "\n", sep = "")
}
