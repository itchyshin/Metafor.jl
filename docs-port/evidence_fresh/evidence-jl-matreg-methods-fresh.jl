# SPDX-License-Identifier: GPL-2.0-only
# FRESH evidence records for coef, vcov, sigma, AIC, BIC of matreg fits of the Julia port, in the format of Metafor.jl-m2/docs-port/evidence.jl
# (struct Ev). WRITTEN BY gen-evidence.py (5 Dec 2026); do not edit by hand, rerun the script.
# Every number is read from results-jl-matreg-methods.json (run-jl-matreg-methods.jl on the current source) against oracle-jl-matreg-methods.json
# (make-jl-matreg-methods.R: real R 4.6.0, metafor 5.3.4, arm64). Same inputs on both sides (17 significant digits).
# Case set, record assignment and tolerance (rtol 1e-10 + atol 1e-12) were written in the two scripts before the first run.

struct Ev
    id::String
    title::String
    names::Vector{String}
    loose::Vector{String}
    rcases::String
    julia::String
    gaps::String
    source::String
    note::String
end
Ev(id, title, names, loose, rcases, julia, gaps, source; note="") = Ev(id, title, names, loose, rcases, julia, gaps, source, note)

const EVIDENCE_FRESH = Ev[
    Ev("matreg_coef_fresh", "coef on matreg fits",
       ["matreg_coef"], String[],
       "18 (fresh R 5.3-4 calls of coef() on matreg fits: 18 fits from correlation or covariance matrices with n or V, ztor, nearpd, means, formulas, levels; 0 of them are R errors); rtol 1e-10 (plus atol 1e-12) for every numeric value",
       "17 of 18 matched (fresh run, same inputs both sides; Julia fits every model itself). 17 of 18 successful R results within the tolerance (largest relative gap among the matching cases 1e-15).",
       "1 case does not match. (1) 1 case, an ill-conditioned input: matreg with nearpd = TRUE on a correlation matrix that is not positive definite gives coefficients near 5e7 and variances near 2e13 (negative), which differ by 4.5e-9 and 9.0e-9 relative; the same fit is the one unmatched case of the matreg record (cause from that record's report, not rerun here). Case id and first recorded difference: cor-nearpd/coef: matreg coef numeric: values coef[1]: got 4.72061993855301e7, R 4.72061991739322e7 (abs gap 0.21159789711236954, rel 4.4824175810624526e-9) ; matreg coef numeric: value....",
       "fresh run 5 Dec 2026 (oracle of 5 Dec 2026): planning/w5/jl-matreg-methods/results-jl-matreg-methods.json",
       note="One case is one call. Exact: length and dimension, whether R returns NULL (Julia: nothing), the text of every R warning; for a table from several fits the df column, the name of the criterion column and the row names. Not compared: names of the coef vector and dimnames of the vcov matrix (Julia returns plain arrays). The fits are the 18 matreg() calls of the matreg record that succeed in R, none left out. Before the fixes of 5 Dec 2026 78 of the 119 cases of this run matched (results-jl-matreg-methods.before-fix.json)."),
    Ev("matreg_vcov_fresh", "vcov on matreg fits",
       ["matreg_vcov"], String[],
       "18 (fresh R 5.3-4 calls of vcov() on matreg fits: the same 18 fits; 0 of them are R errors); rtol 1e-10 (plus atol 1e-12) for every numeric value",
       "17 of 18 matched (fresh run, same inputs both sides; Julia fits every model itself). 17 of 18 successful R results within the tolerance (largest relative gap among the matching cases 3.2e-15).",
       "1 case does not match. (1) 1 case, an ill-conditioned input: matreg with nearpd = TRUE on a correlation matrix that is not positive definite gives coefficients near 5e7 and variances near 2e13 (negative), which differ by 4.5e-9 and 9.0e-9 relative; the same fit is the one unmatched case of the matreg record (cause from that record's report, not rerun here). Case id and first recorded difference: cor-nearpd/vcov: matreg vcov numeric: values vcov[1]: got -2.297345633687888e13, R -2.297345613092563e13 (abs gap 205953.25, rel 8.964835278865893e-9) ; matreg vcov numeric: values vco....",
       "fresh run 5 Dec 2026 (oracle of 5 Dec 2026): planning/w5/jl-matreg-methods/results-jl-matreg-methods.json",
       note="One case is one call. Exact: length and dimension, whether R returns NULL (Julia: nothing), the text of every R warning; for a table from several fits the df column, the name of the criterion column and the row names. Not compared: names of the coef vector and dimnames of the vcov matrix (Julia returns plain arrays). The fits are the 18 matreg() calls of the matreg record that succeed in R, none left out. Before the fixes of 5 Dec 2026 78 of the 119 cases of this run matched (results-jl-matreg-methods.before-fix.json)."),
    Ev("matreg_sigma_fresh", "sigma on matreg fits",
       ["matreg_sigma"], String[],
       "23 (fresh R 5.3-4 calls of sigma() on matreg fits: the same 18 fits with the default, and REML = FALSE on five of them; 0 of them are R errors; in 8 of them R gives a warning and returns NULL); rtol 1e-10 (plus atol 1e-12) for every numeric value",
       "23 of 23 matched (fresh run, same inputs both sides; Julia fits every model itself). 23 of 23 successful R results within the tolerance (largest relative gap among the matching cases 0).",
       "none",
       "fresh run 5 Dec 2026 (oracle of 5 Dec 2026): planning/w5/jl-matreg-methods/results-jl-matreg-methods.json",
       note="One case is one call. Exact: length and dimension, whether R returns NULL (Julia: nothing), the text of every R warning; for a table from several fits the df column, the name of the criterion column and the row names. Not compared: names of the coef vector and dimnames of the vcov matrix (Julia returns plain arrays). The fits are the 18 matreg() calls of the matreg record that succeed in R, none left out. Before the fixes of 5 Dec 2026 78 of the 119 cases of this run matched (results-jl-matreg-methods.before-fix.json)."),
    Ev("matreg_AIC_fresh", "AIC on matreg fits",
       ["matreg_AIC"], String[],
       "36 (fresh R 5.3-4 calls of AIC() on matreg fits: the same 18 fits with the default; REML = TRUE, correct = TRUE and both on five of them; three calls with two fits (a table) and one with two fits made with V; 0 of them are R errors; in 11 of them R gives a warning and returns NULL); rtol 1e-10 (plus atol 1e-12) for every numeric value",
       "34 of 36 matched (fresh run, same inputs both sides; Julia fits every model itself). 34 of 36 successful R results within the tolerance (largest relative gap among the matching cases 0).",
       "2 cases do not match. (1) 2 cases, a fault of the comparison program, not a difference between R and Julia: the program asks whether the returned table has a property called crit, and Julia's table type (ICTable) lists that column under its own name (AIC, AICc, BIC), so the table is counted as missing and its df, column name, row names and values are not compared. The program was not changed after the result was seen. The same three tables are compared with R's values (to 1e-12) by a test in the package. Case id and first recorded difference: cor-n+cor-n-x1/AIC-two: matreg AIC: table returned: R returns a data frame (df, AIC), the port returned ICTable; cor-n+cor-n-x1/AIC-two-correct: matreg AIC: table returned: R returns a data frame (df, AICc), the port returned ICTable.",
       "fresh run 5 Dec 2026 (oracle of 5 Dec 2026): planning/w5/jl-matreg-methods/results-jl-matreg-methods.json",
       note="One case is one call. Exact: length and dimension, whether R returns NULL (Julia: nothing), the text of every R warning; for a table from several fits the df column, the name of the criterion column and the row names. Not compared: names of the coef vector and dimnames of the vcov matrix (Julia returns plain arrays). The fits are the 18 matreg() calls of the matreg record that succeed in R, none left out. Before the fixes of 5 Dec 2026 78 of the 119 cases of this run matched (results-jl-matreg-methods.before-fix.json)."),
    Ev("matreg_BIC_fresh", "BIC on matreg fits",
       ["matreg_BIC"], String[],
       "24 (fresh R 5.3-4 calls of BIC() on matreg fits: the same 18 fits with the default; REML = TRUE on five of them; one call with two fits (a table); 0 of them are R errors; in 8 of them R gives a warning and returns NULL); rtol 1e-10 (plus atol 1e-12) for every numeric value",
       "23 of 24 matched (fresh run, same inputs both sides; Julia fits every model itself). 23 of 24 successful R results within the tolerance (largest relative gap among the matching cases 0).",
       "1 case does not match. (1) 1 case, a fault of the comparison program, not a difference between R and Julia: the program asks whether the returned table has a property called crit, and Julia's table type (ICTable) lists that column under its own name (AIC, AICc, BIC), so the table is counted as missing and its df, column name, row names and values are not compared. The program was not changed after the result was seen. The same three tables are compared with R's values (to 1e-12) by a test in the package. Case id and first recorded difference: cor-n+cor-n-x1/BIC-two: matreg BIC: table returned: R returns a data frame (df, BIC), the port returned ICTable.",
       "fresh run 5 Dec 2026 (oracle of 5 Dec 2026): planning/w5/jl-matreg-methods/results-jl-matreg-methods.json",
       note="One case is one call. Exact: length and dimension, whether R returns NULL (Julia: nothing), the text of every R warning; for a table from several fits the df column, the name of the criterion column and the row names. Not compared: names of the coef vector and dimnames of the vcov matrix (Julia returns plain arrays). The fits are the 18 matreg() calls of the matreg record that succeed in R, none left out. Before the fixes of 5 Dec 2026 78 of the 119 cases of this run matched (results-jl-matreg-methods.before-fix.json)."),
]
