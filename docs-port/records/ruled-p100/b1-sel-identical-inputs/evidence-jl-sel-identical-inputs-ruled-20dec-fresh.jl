# SPDX-License-Identifier: GPL-2.0-only
# FRESH evidence record: the two selection-model cases of owner ruling B1 (20 Dec 2026), compared with identical exact inputs on both sides.
# In the format of docs-port/evidence.jl (struct Ev). WRITTEN BY make_record.py (docs-port/records/ruled-p100/b1-sel-identical-inputs); do not edit by hand.
# Numbers from J-out.txt against R-out.txt (oracle-sel-identical-inputs.json, record-sel-identical-inputs.json, equality-table.tsv in that folder).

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
Ev(id, title, names, loose, rcases, julia, gaps, source) = Ev(id, title, names, loose, rcases, julia, gaps, source, "")

const EVIDENCE_FRESH = Ev[
    Ev("selmodel_identical_inputs_fresh", "selmodel(): confint of the negative exponential power model and profile of the half-normal model, with identical inputs on both sides",
       ["selmodel", "RmaUniSelmodel", "profile"], String[],
       "4 (live R 4.6.0, metafor 5.3-4 calls on the BCG log odds ratios: selmodel(rma(yi, vi), type = \"negexppow\") with its fit elements and confint(); selmodel(rma(yi, vi), type = \"halfnorm\") with its fit elements and profile(steps = 6); both sides read the same file of R's own escalc() values written exactly (hexadecimal)); rtol 1e-6 (plus atol 1e-8) for every numeric element, NA positions exact, text and logical elements exact",
       "4 of 4 matched (fresh run of 2026-12-20, identical inputs both sides: R and Julia read the same file of R's own doubles). 105 of 105 values within the tolerance, 81 of them bit for bit; largest relative gap 2.2e-13. Both sides return NA for the two upper limits of the random-effects part of confint() of the negative exponential power model (R warns that it cannot obtain the upper bound).",
       "none",
       "fresh run of 2026-12-20 (R 4.6.0, metafor 5.3-4, macOS arm64; Julia local commit 468436e0, whose Julia source is that of 5fedd0e0): docs-port/records/ruled-p100/b1-sel-identical-inputs/record-sel-identical-inputs.json",
       "New comparison of 20 December 2026, made under the owner ruling B1 of that day. Why: in the older comparison of all fits (record of the fits comparison, cases S_negexppow/confint and S_halfnorm/profile) R ran on its own values of the data while Julia was given the same values written with 15 significant digits; 12 of the 13 yi and 10 of the 13 vi differ there by up to 4e-15 relative. For these two fits that is enough to change the result: R itself, given the 15-digit values, returns 0.877 and 0.937 where it returned NA, and its profile limits move by up to 3.7e-2 relative, which is exactly what Julia returned. What was compared: the same two cases with both sides given the identical numbers (R's own doubles, written exactly in hexadecimal), every element the older cases compared (fit elements; the three confint() tables with ci.null and the bound signs; for both profile components the grid, log-likelihoods, coefficients, limits, comps, ylim, vc, maxll and method). Result: every value matches, NA where R gives NA. The older oracle and record are not changed and keep their own figures; the two older cases are shown as replaced by this comparison, not set aside. The case list and tolerance are those of the older comparison. A negative control (one R limit changed by 0.1 percent, one R bound sign changed) fails exactly those two cases. It is a post-fix comparison, not blind: the cause was found first (lane J4 of 20 December 2026, records/evidence-p100/sel-inputs). No independent check is recorded. Measured on macOS arm64 only."),
]
