# J3 tables. kind B = |port - R| <= 1e-8 + 1e-6 |R| (the record's rule; unchanged). Sources: r-spread.json (optimiser x Hessian grid),
# r-niel-intctrl.json (tight integrate()), cmel-niel-tzero-r-settings.json (lane jl-n-glmm: r4, pracma, calculus), port-cmel.tsv (5fedd0e0).
import json, math
P = {}
for l in open('port-cmel.tsv'):
    if l.startswith('#') or l.startswith('data'): continue
    d, e, v, h = l.rstrip('\n').split('\t'); P[(d, e)] = float.fromhex(h) if h != 'NaN' else math.nan
S = json.load(open('r-spread.json')); I = json.load(open('r-niel-intctrl.json')); O = json.load(open('cmel-niel-tzero-r-settings.json'))
EL = ['beta', 'se', 'zval', 'pval', 'ci.lb', 'ci.ub', 'vb', 'tau2', 'se.tau2', 'ci.lb.tau2', 'ci.ub.tau2', 'QE.Wld', 'QEp.Wld', 'QM', 'QMp', 'logLik']
def g(r, e):
    v = r.get(e); v = v[0] if isinstance(v, list) else v
    return math.nan if v in (None, 'NA', 'NaN') else float(v)
def cols(d):
    c = {}
    for o in ('default', 'bobyqa_tight', 'NM_tight'):
        for h in ('r16', 'r6', 'r8'): c[f'{o}/{h}'] = S[f'{d}|{o}|{h}']
    for s in ('pracma', 'calculus', 'r4'): c[f'default/{s}'] = O[f'{d}_{s}']
    if d == 'niel':
        for i in ('tol1e10', 'tol1e12'):
            for h in ('r16', 'r6', 'r8', 'pracma'): c[f'int-{i}/{h}'] = I[f'niel|{i}|{h}']
    return c
kb = lambda p, r: abs(p - r) <= 1e-8 + 1e-6 * abs(r)
rel = lambda p, r: abs(p - r) / abs(r) if r else abs(p)
SETS = {'A literal R4 trio (default, bobyqa tight, NM tight) x accurate Hessian (r6, r8)': lambda k: k.split('/')[1] in ('r6', 'r8') and not k.startswith('int'),
        'B trio without NM tight (its niel fit is broken: beta 7e-4 off, se 0.06 / 0.015) + tight integrate(), accurate Hessians (r6, r8, pracma, calculus)':
            lambda k: k.split('/')[1] in ('r6', 'r8', 'pracma', 'calculus') and not k.startswith('NM')}
out = []
for d in ('niel', 'tzero'):
    C = cols(d); keys = list(C)
    out.append(f'\n## {d}: every R setting (rows) against the port, element by element\n')
    out.append('| setting | ' + ' | '.join(EL) + ' |'); out.append('|---' * (len(EL) + 1) + '|')
    out.append('| **port 5fedd0e0** | ' + ' | '.join('%.10g' % P[(d, e)] for e in EL) + ' |')
    for k in keys: out.append(f'| {k} | ' + ' | '.join('%.10g' % g(C[k], e) for e in EL) + ' |')
    for sname, sel in SETS.items():
        ks = [k for k in keys if sel(k)]
        out.append(f'\n**{d}, set {sname}** ({len(ks)} values: {", ".join(ks)}). gap = |port - R default/r6|; R4 test: spread > gap and port inside [min, max].\n')
        out.append('| element | port | R default/r6 | kind B vs default/r6 | min | max | spread (rel) | gap (rel) | inside | spread > gap | R4 met |')
        out.append('|---|---|---|---|---|---|---|---|---|---|---|')
        for e in EL:
            p = P[(d, e)]; r6 = g(C['default/r6'], e); vals = [g(C[k], e) for k in ks]; vals = [v for v in vals if not math.isnan(v)]
            if math.isnan(p) or not vals: continue
            lo, hi = min(vals), max(vals); gap = abs(p - r6); spr = hi - lo
            ok = kb(p, r6); ins = lo <= p <= hi; sg = spr > gap
            out.append(f'| {e} | {p:.12g} | {r6:.12g} | {"ok" if ok else "%.2e" % rel(p, r6)} | {lo:.12g} | {hi:.12g} | {(spr / abs(r6)) if r6 else spr:.2e} | {rel(p, r6):.2e} | {"yes" if ins else "NO"} | {"yes" if sg else "NO"} | {"n/a (ok)" if ok else ("yes" if ins and sg else "NO")} |')
open('cmel-tables.md', 'w').write('\n'.join(out) + '\n'); print('\n'.join(out))
