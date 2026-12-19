# Builds the record file evidence-jl-anova-more-models-19dec-fresh.jl from results-anova-more-models.json (run-anova-more-models.jl) and
# oracle-anova-more-models.json (make-oracle.R). Every count is read from those two files. 19 Dec 2026.
import json, sys
R = json.load(open('results-anova-more-models.json')); O = json.load(open('oracle-anova-more-models.json'))
commit = sys.argv[1]
cases = R['cases']; oc = {c['id']: c for c in O['cases']}
assert set(cases) == set(oc), "case ids differ"
n = len(cases); p = sum(1 for v in cases.values() if v['pass']); nerr = sum(1 for c in oc.values() if c.get('error') is not None)
okerr = sum(1 for k, c in oc.items() if c.get('error') is not None and cases[k]['pass'])
nwarn = sum(1 for c in oc.values() if c.get('warnings')); grp = {}
for k in cases: grp[k[0]] = grp.get(k[0], 0) + 1
assert grp == {'A': 6, 'B': 6, 'C': 2, 'D': 3, 'E': 7, 'F': 1, 'G': 1, 'H': 1, 'I': 1, 'J': 2}, grp
fails = sorted(k for k, v in cases.items() if not v['pass'])
gap = "none" if not fails else "; ".join(f"{k}: {cases[k]['issue'][:200]}" for k in fails)
meta = O['meta']; gapmax = R['meta']['largest_relative_gap']
q = lambda s: '"' + s.replace('\\', '\\\\').replace('"', '\\"').replace('$', '\\$') + '"'
rc = (f"{n} (live {meta['R'].split(' (')[0]}, metafor 5.3-4 calls on the BCG log risk ratios; R matches further models given by position to the arguments btt, X, att, Z, rhs, adjust, digits of anova: "
      f"three rma.uni models fitted by ML in all six orders ({grp['A']}); three models fitted by REML, by REML with refit = TRUE, as FE and DL models, with mixed methods, and with test = \"Wald\" ({grp['B']}); "
      f"four models ({grp['C']}); five, six and eight rma.uni models, where R stops ({grp['D']}); rma.mv models (three, in two orders) and location-scale models (three, five, six, seven and eight) ({grp['E']}); "
      f"a third model of another class ({grp['F']}); a third model given by name as btt ({grp['G']}); nine models ({grp['H']}); the same model twice among the first two ({grp['I']}); "
      f"the printed output of two of the calls ({grp['J']}); {nerr} of them are R errors and {nwarn} give an R warning); rtol 1e-8 (plus atol 1e-10) for every numeric value "
      f"(the fit statistics of both models, parameter counts, LRT, p-value, QE, tau2, R2; QM, its degrees of freedom and p-value for the Wald test), NA and NaN told apart; "
      f"type, method, warning text, error text and printed lines must be equal")
ju = (f"{p} of {n} matched (fresh run of {meta['date']}, same inputs both sides: Julia gets R's own yi and vi as 17-digit numbers). "
      f"With three or more models R returns the comparison of the first two, and so does Julia. {nerr} R errors: Julia stopped with R's exact message in {okerr} of {nerr}. "
      f"Largest relative difference of a matched number: {gapmax:.1e}.")
src = (f"fresh run of {meta['date']} (R {meta['R'].split(' ')[2]}, metafor 5.3-4, macOS arm64; Julia local commit {commit}): docs-port/records/port-records-19dec/anova-more-models/results-anova-more-models.json")
note = ("Comparison of 19 December 2026 (anova with more than two models). The case list, the compared elements and the tolerance were written before the Julia side was run (SPEC.md of the comparison) and were not changed. "
        "It is a post-fix comparison, not blind: at the commit before the change Julia had no method for more than two models and 29 of the 30 cases stopped; the method was then written to follow R's source, and the Julia side was run four times "
        "(two repairs of the comparison script, both in the printed cases: line width and the empty last line; REPAIRS.md). The R results were made once. A negative control (one R number changed in the fourth digit, one R error text reworded) fails exactly those two cases. "
        "Not compared: the digits element of the result. Where a fit with one coefficient is given in the place of digits R goes on with a broken digits list; Julia uses the digits of the first model there (no case of this record). "
        "No independent check is recorded. Measured on macOS arm64 only. The location-scale and rma.mv models are fitted there with R's order of arithmetic (the default on that system); "
        "with those paths switched off the same 30 of 30 match with the same largest difference (run-paths-off.out.txt), so the result does not rest on that default.")
out = f'''# SPDX-License-Identifier: GPL-2.0-only
# FRESH evidence record: anova with more than two models given by position. In the format of docs-port/evidence.jl (struct Ev). WRITTEN BY gen-evidence.py; do not edit by hand.
# Numbers from results-anova-more-models.json against oracle-anova-more-models.json (docs-port/records/port-records-19dec/anova-more-models). Tolerances in SPEC.md there.

struct Ev
    id::String
    title::String
    names::Vector{{String}}
    loose::Vector{{String}}
    rcases::String
    julia::String
    gaps::String
    source::String
    note::String
end
Ev(id, title, names, loose, rcases, julia, gaps, source) = Ev(id, title, names, loose, rcases, julia, gaps, source, "")

const EVIDENCE_FRESH = Ev[
    Ev("anova_more_models_fresh", "anova with more than two models (R matches them to btt, X, att, Z, rhs, adjust, digits)",
       ["anova"], String[],
       {q(rc)},
       {q(ju)},
       {q(gap)},
       {q(src)},
       {q(note)}),
]
'''
open('evidence-jl-anova-more-models-19dec-fresh.jl', 'w').write(out)
print(n, p, nerr, okerr, nwarn, gap)
