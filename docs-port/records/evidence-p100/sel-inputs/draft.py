# Draft (NOT wired) oracle and record for the B1 new comparison: both sides get R's exact doubles (hex), R outputs stored as hex.
import json, hashlib
def rd(f):
    hdr, d = None, []
    for l in open(f):
        if l.startswith('#'): hdr = l[2:].strip(); continue
        c, e, i, h, dec = l.rstrip('\n').split('\t'); d.append(dict(case=c, element=e, index=int(i), hex=h, dec=dec))
    return hdr, d
inp = [l.rstrip('\n').split('\t') for l in open('bcg-R-exact-hex.tsv')]
sha = lambda f: hashlib.sha256(open(f, 'rb').read()).hexdigest()
hR, R = rd('R-bcg-R-exact-hex.out'); hJ, J = rd('J-bcg-R-exact-hex.out')
oracle = dict(status='DRAFT, not wired; for owner ruling B1', made='20 Dec 2026, lane j4-sel-inputs, macOS arm64', r=hR,
    inputs=dict(source='escalc("OR", ai=tpos, bi=tneg, ci=cpos, di=cneg, data=dat.bcg) in R; doubles written with sprintf("%a") (exact)',
                yi_hex=[r[0] for r in inp], vi_hex=[r[1] for r in inp], file='bcg-R-exact-hex.tsv', sha256=sha('bcg-R-exact-hex.tsv')),
    chain='rma(yi, vi) [REML] -> selmodel(type) -> confint() for negexppow; profile(steps = 6) for halfnorm',
    script='run-R.R', script_sha256=sha('run-R.R'), values=R)
json.dump(oracle, open('oracle-sel-identical-inputs-DRAFT.json', 'w'), indent=1)
Rm = {(x['case'], x['element'], x['index']): x['hex'] for x in R}
rows = []
for x in J:
    k = (x['case'], x['element'], x['index']); r = Rm[k]
    if r == x['hex']: g = 0.0
    elif 'NA' in (r, x['hex']): g = None
    else: a, b = float.fromhex(x['hex']), float.fromhex(r); g = abs(a - b) / abs(b) if b else abs(a)
    ok = g is not None and (g <= 1e-6 or abs(float.fromhex(x['hex']) - float.fromhex(r)) <= 1e-8)
    rows.append(dict(case=k[0], element=k[1], index=k[2], port=x['hex'], R=r, rel_gap=g, match=ok))
per = {}
for r in rows: per.setdefault(r['case'], []).append(r['match'])
rec = dict(status='DRAFT, not wired; for owner ruling B1', port=hJ, oracle='oracle-sel-identical-inputs-DRAFT.json',
    tolerance='opt: rel 1e-6, abs 1e-8 (unchanged from run-jl-fits.jl); NA positions exact',
    summary={c: f'{sum(v)} of {len(v)} numbers match' for c, v in per.items()}, rows=rows)
json.dump(rec, open('record-sel-identical-inputs-DRAFT.json', 'w'), indent=1)
print(rec['summary'])
