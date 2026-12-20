# B1 new comparison (lane jl-p100-ruled, 20 Dec 2026; owner ruling B1 of 20 Dec 2026): oracle, per-value record, equality table and the
# evidence record (format of docs-port/evidence.jl, struct Ev) from R-out.txt (run-R.R) and J-out.txt (run-port.jl), both run on bcg-R-exact-hex.tsv.
# Tolerance as in the old comparison (run-jl-fits.jl of the fits comparison, kind "opt"): |port - R| <= 1e-8 or <= 1e-6 |R|; NA positions exact;
# text and logical values exact. Not changed. Includes a negative control (two R values altered in memory must fail exactly their two cases).
import json, hashlib
sha = lambda f: hashlib.sha256(open(f, 'rb').read()).hexdigest()
def rd(f):
    hdr, d = None, []
    for l in open(f):
        if l.startswith('#'): hdr = l[2:].strip(); continue
        c, e, i, h, dec = l.rstrip('\n').split('\t'); d.append(dict(case=c, element=e, index=int(i), value=h, dec=dec))
    return hdr, d
def judge(p, r):
    if p == r: return True, 0.0
    if p.startswith('s:') or r.startswith('s:') or 'NA' in (p, r): return False, None
    a, b = float.fromhex(p), float.fromhex(r); g = abs(a - b) / abs(b) if b else abs(a)
    return (g <= 1e-6 or abs(a - b) <= 1e-8), g
def compare(R, J):
    Rm = {(x['case'], x['element'], x['index']): x['value'] for x in R}
    Jm = {(x['case'], x['element'], x['index']): x['value'] for x in J}
    assert set(Rm) == set(Jm), set(Rm) ^ set(Jm)
    rows = []
    for x in R:
        k = (x['case'], x['element'], x['index']); ok, g = judge(Jm[k], Rm[k])
        rows.append(dict(case=k[0], element=k[1], index=k[2], port=Jm[k], R=Rm[k], rel_gap=g, bit_equal=Jm[k] == Rm[k], match=ok))
    return rows
hR, R = rd('R-out.txt'); hJ, J = rd('J-out.txt')
rows = compare(R, J)
cases = list(dict.fromkeys(r['case'] for r in rows))
per = {c: [r for r in rows if r['case'] == c] for c in cases}
summ = {c: '%d of %d values match (%d bit-equal)' % (sum(r['match'] for r in v), len(v), sum(r['bit_equal'] for r in v)) for c, v in per.items()}
# negative control: alter one R number in the 4th significant digit and one R text value; exactly those two cases must fail
R2 = [dict(x) for x in R]
for x in R2:
    if (x['case'], x['element'], x['index']) == ('S_halfnorm/profile', '[[1]]$ci.lb', 4): x['value'] = float.hex(float.fromhex(x['value']) * 1.001)
    if (x['case'], x['element'], x['index']) == ('S_negexppow/confint', '[[2]]$ub.sign', 1): x['value'] = 's:<'
neg = compare(R2, J); negfail = sorted({r['case'] for r in neg if not r['match']})
assert negfail == ['S_halfnorm/profile', 'S_negexppow/confint'], negfail
assert all(r['match'] for r in rows)
num = [r for r in rows if not r['R'].startswith('s:') and r['R'] != 'NA']
worst = max(r['rel_gap'] for r in num)
inp = [l.rstrip('\n').split('\t') for l in open('bcg-R-exact-hex.tsv')]
oracle = dict(made='20 Dec 2026, lane jl-p100-ruled, macOS arm64, one BLAS thread', ruling='owner ruling B1 of 20 Dec 2026: a new comparison with identical exact inputs on both sides; the old oracle (oracle-jl-fits.json of the fits comparison) is not touched',
    r=hR, inputs=dict(source='escalc("OR", ai = tpos, bi = tneg, ci = cpos, di = cneg, data = dat.bcg) in R; the doubles written with sprintf("%a") (exact); made by records/evidence-p100/sel-inputs/inputs.R',
                      file='bcg-R-exact-hex.tsv', sha256=sha('bcg-R-exact-hex.tsv'), yi_hex=[r[0] for r in inp], vi_hex=[r[1] for r in inp]),
    chain='rma(yi, vi) [REML] -> selmodel(type = "negexppow") -> confint(); rma(yi, vi) [REML] -> selmodel(type = "halfnorm") -> profile(steps = 6)',
    script='run-R.R', script_sha256=sha('run-R.R'), values=[dict(case=x['case'], element=x['element'], index=x['index'], value=x['value'], dec=x['dec']) for x in R])
json.dump(oracle, open('oracle-sel-identical-inputs.json', 'w'), indent=1)
rec = dict(port=hJ, port_script='run-port.jl', port_script_sha256=sha('run-port.jl'), oracle='oracle-sel-identical-inputs.json', oracle_sha256=sha('oracle-sel-identical-inputs.json'),
    tolerance='|port - R| <= 1e-8 or <= 1e-6 |R| for every number (kind "opt" of the old comparison, unchanged); NA positions exact; text and logical values exact',
    summary=summ, worst_rel_gap=worst, negative_control=dict(altered=['S_halfnorm/profile [[1]]$ci.lb[4] times 1.001', 'S_negexppow/confint [[2]]$ub.sign set to "<"'], cases_failing=negfail), rows=rows)
json.dump(rec, open('record-sel-identical-inputs.json', 'w'), indent=1)
with open('equality-table.tsv', 'w') as f:
    f.write('case\telement\tindex\tport\tR\trel_gap\tbit_equal\tmatch\n')
    for r in rows: f.write('\t'.join(str(r[k]) for k in ('case', 'element', 'index', 'port', 'R', 'rel_gap', 'bit_equal', 'match')) + '\n')
nv = len(rows); nb = sum(r['bit_equal'] for r in rows); nt = len(rows) - len(num)
print(summ, 'worst', worst, 'neg', negfail, nv, nb, nt)
J_ = lambda s: json.dumps(s, ensure_ascii=False)
S0 = J_("4 (live R 4.6.0, metafor 5.3-4 calls on the BCG log odds ratios: selmodel(rma(yi, vi), type = \"negexppow\") with its fit elements and confint(); selmodel(rma(yi, vi), type = \"halfnorm\") with its fit elements and profile(steps = 6); both sides read the same file of R's own escalc() values written exactly (hexadecimal)); rtol 1e-6 (plus atol 1e-8) for every numeric element, NA positions exact, text and logical elements exact")
S1 = J_(f"4 of 4 matched (fresh run of 2026-12-20, identical inputs both sides: R and Julia read the same file of R's own doubles). {nv} of {nv} values within the tolerance, {nb} of them bit for bit; largest relative gap {worst:.2g}. Both sides return NA for the two upper limits of the random-effects part of confint() of the negative exponential power model (R warns that it cannot obtain the upper bound).")
S2 = J_("fresh run of 2026-12-20 (R 4.6.0, metafor 5.3-4, macOS arm64; Julia local commit 468436e0, whose Julia source is that of 5fedd0e0): docs-port/records/ruled-p100/b1-sel-identical-inputs/record-sel-identical-inputs.json")
S3 = J_("New comparison of 20 December 2026, made under the owner ruling B1 of that day. Why: in the older comparison of all fits (record of the fits comparison, cases S_negexppow/confint and S_halfnorm/profile) R ran on its own values of the data while Julia was given the same values written with 15 significant digits; 12 of the 13 yi and 10 of the 13 vi differ there by up to 4e-15 relative. For these two fits that is enough to change the result: R itself, given the 15-digit values, returns 0.877 and 0.937 where it returned NA, and its profile limits move by up to 3.7e-2 relative, which is exactly what Julia returned. What was compared: the same two cases with both sides given the identical numbers (R's own doubles, written exactly in hexadecimal), every element the older cases compared (fit elements; the three confint() tables with ci.null and the bound signs; for both profile components the grid, log-likelihoods, coefficients, limits, comps, ylim, vc, maxll and method). Result: every value matches, NA where R gives NA. The older oracle and record are not changed and keep their own figures; the two older cases are shown as replaced by this comparison, not set aside. The case list and tolerance are those of the older comparison. A negative control (one R limit changed by 0.1 percent, one R bound sign changed) fails exactly those two cases. It is a post-fix comparison, not blind: the cause was found first (lane J4 of 20 December 2026, records/evidence-p100/sel-inputs). No independent check is recorded. Measured on macOS arm64 only.")
ev = f'''# SPDX-License-Identifier: GPL-2.0-only
# FRESH evidence record: the two selection-model cases of owner ruling B1 (20 Dec 2026), compared with identical exact inputs on both sides.
# In the format of docs-port/evidence.jl (struct Ev). WRITTEN BY make_record.py (docs-port/records/ruled-p100/b1-sel-identical-inputs); do not edit by hand.
# Numbers from J-out.txt against R-out.txt (oracle-sel-identical-inputs.json, record-sel-identical-inputs.json, equality-table.tsv in that folder).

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
    Ev("selmodel_identical_inputs_fresh", "selmodel(): confint of the negative exponential power model and profile of the half-normal model, with identical inputs on both sides",
       ["selmodel", "RmaUniSelmodel", "profile"], String[],
       {S0},
       {S1},
       "none",
       {S2},
       {S3}),
]
'''
open('evidence-jl-sel-identical-inputs-ruled-20dec-fresh.jl', 'w').write(ev)
