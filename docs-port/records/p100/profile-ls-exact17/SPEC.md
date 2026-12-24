# Rerun of the 5 profile.rma.ls cases of the argument sweep with identical inputs (lane jl-p100-profile2, 20 Dec 2026)

Written before the Julia side was run. Why: record argsweep_profile_fresh has 8 rows of profile.rma.ls (fitted, alpha, steps, progbar, plot
in the base case; lltol; parallel; ncpus) that differ from R. R ran on its own escalc() doubles, the port read them from
data-jl-argsweep.json, which holds 15 significant digits, and R run on the port's 15-digit values returns the port's values
(planning/w5/jl-p100-profile-20dec/NOTES.md and the reviewer's r1 check). So the inputs were not identical.

What changes: only the port's input file. data-jl-argsweep-exact17.json is data-jl-argsweep.json with yi, vi and sei (top level and in
the frame dat) replaced by R's own doubles (exact-inputs.R writes them in hexadecimal and with 17 digits; exact-inputs.tsv; 72 of the 78
values change in their last digits). Everything else is unchanged: the R results (oracle-profile-ls.json = the 5 profile.rma.ls cases of
oracle-jl-argsweep.json, sha256 bbdcc6111d05c96c4ef7a8fa30d7fe1c4eeee8d150b91016cef78a9d255460f3, copied unchanged), the case list and
rows (spec-profile.json), the runner (run-profile-ls17.jl: run-profile.jl of lane jl-p100-profile with only the source path and the data
file name changed) and the comparison script and its tolerances (compare-profile.py, unchanged copy).
Cases: profile.rma.ls::(base), ::xlim, ::lltol, ::parallel, ::ncpus. Rows: the 12 rows of profile.rma.ls in spec-profile.json.
A row passes when the comparison script says match. No tolerance is changed.
