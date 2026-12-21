# R 4.6.0 and metafor 5.3-4. Read the same serialized inputs as the Julia test.
suppressPackageStartupMessages(library(metafor))
stopifnot(packageVersion("metafor") == "5.3.4")
args <- commandArgs(TRUE)
fixture <- jsonlite::fromJSON(args[1])
model <- selmodel(rma.uni(fixture$yi, fixture$vi, method = "ML"), type = "beta")
values <- as.numeric(confint(model, delta = 1)$random)
numeric_array <- function(x) paste0("[", paste(sprintf("%.17g", x), collapse = ","), "]")
writeLines(paste0('{"yi":', numeric_array(fixture$yi), ',"vi":', numeric_array(fixture$vi),
                  ',"random":', numeric_array(values), '}'), args[2])
