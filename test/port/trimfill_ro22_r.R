# R 4.6.0, metafor 5.3-4. Values of runtests_trimfill_ro22.jl (k0 and the pooled estimate of the refitted model, as hexadecimal doubles).
suppressMessages(library(metafor)); options(na.action = "na.omit")
cases <- list(list(c(.375, 1.609375, -1.390625), c(.125, 16, .125), "DL"),
              list(c(-.265625, .421875, -1.40625), c(.125, 16, .125), "EE"))
for (cs in cases) for (est in c("L0", "R0", "Q0")) {
  r <- tryCatch({t <- trimfill(rma(cs[[1]], cs[[2]], method = cs[[3]]), estimator = est)
                 sprintf("%s %s k0=%d b=%a", cs[[3]], est, t$k0, coef(t)[1])},
                error = function(e) paste(cs[[3]], est, "ERR", conditionMessage(e)))
  cat(r, "\n")
}
