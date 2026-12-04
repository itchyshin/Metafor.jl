# Writes the real dat.assink2016 to a git-ignored local file for the LOCAL-ONLY test in
# ../runtests_paper_equalto_regression.jl. Never commit the output. Run on this machine only:
#   Rscript make_local_assink2016.R
suppressMessages(library(metadat))
here <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1])))
dir.create(file.path(here, "local_only"), showWarnings = FALSE)
d <- dat.assink2016
write.csv(d[, c("study", "esid", "yi", "vi")], file.path(here, "local_only", "dat.assink2016.csv"), row.names = FALSE, quote = FALSE)
