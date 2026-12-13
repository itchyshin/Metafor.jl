# Noise evidence for matreg/cor-nearpd after the fix (rerun results ../results-jl-matreg.json), agreed protocol; writes evidence-matreg-cor-nearpd.tsv.
import json, re, math, os
H = os.path.dirname(os.path.abspath(__file__))
res = json.load(open(os.path.join(H, '../results-jl-matreg.json')))['cases']['matreg/cor-nearpd']
orc = [c for c in json.load(open(os.path.join(H, '../oracle-jl-matreg.json')))['matreg'] if c['id'] == 'cor-nearpd'][0]
def load(s): return {k: (v if isinstance(v, list) else [v]) for k, v in json.load(open(os.path.join(H, f'runs/s{s}.json')))['vals'].items()}   # auto_unbox scalars -> length-1 lists
def f(v): return float('nan') if v in ('NA', 'NaN', None) else float(v)
base = load(0); seeds = [load(s) for s in range(1, 21)]
# seed 0 reproduces the oracle
rep = all(abs(f(a) - b) <= 1e-15 * abs(b) for a, b in zip(base['tab$beta'], orc['tab']['beta'])) and base['printtext'] == orc['print'] \
      and base['summarytext'] == orc['summary'] and base['confinttext'] == orc['confint_print']
numkeys = [k for k in base if not k.endswith('text')]
def locate(rv):   # the oracle JSON holds 15 significant digits: locate R's quantity in the seed-0 run at relative 1e-13 (location only, not a verdict)
    for k in numkeys:
        for i, x in enumerate(base[k]):
            x = f(x)
            if math.isfinite(x) and abs(x - rv) <= 1e-13 * abs(rv): return k, i
    return None
JIT = 'random relative 1e-12 on every non-integer input of the R call, U(-1,1), independent per element'
rows = []; allnoise = True
for iss in res['issues']:
    m = re.search(r'^(.*?): got (\S+), R (\S+) \(abs gap (\S+), rel', iss)
    if not m: continue
    q, got, rv, gap = m.group(1), float(m.group(2)), float(m.group(3)), float(m.group(4))
    loc = locate(rv)
    if loc is None: rows.append([q, f'{gap:.4g}', 'NOT LOCATED', '', '', '', 'NOT NOISE (not located)', 'value']); allnoise = False; continue
    k, i = loc; mv = max(abs(f(s[k][i]) - f(base[k][i])) for s in seeds); nmove = sum(f(s[k][i]) != f(base[k][i]) for s in seeds)
    ok = mv >= gap; allnoise &= ok
    rows.append([q, f'{gap:.4g}', f'{k}[{i+1}]', f'{mv:.4g}', f'{mv/gap:.3g}', f'{nmove} of 20', 'noise' if ok else 'NOT NOISE', 'value'])
port = json.load(open(os.path.join(H, 'port-text.json')))
num = re.compile(r'-?\d+\.\d+')
for key, lab in (('printtext', 'print()'), ('summarytext', 'print(summary())'), ('confinttext', 'print(confint())')):
    P = [l.rstrip() for l in port[key]]; Rb = [l.rstrip() for l in base[key]]
    P = P[:len(P)] ; 
    # align: both start with an empty line; compare line by line over R's lines
    for li, rl in enumerate(Rb):
        pl = P[li] if li < len(P) else '<none>'
        if pl == rl: continue
        nmoved = sum([l.rstrip() for l in s[key]][li] != rl for s in seeds)
        pt, rt = num.findall(pl), num.findall(rl)
        toks = []; tokok = len(pt) == len(rt) and num.sub('#', pl) == num.sub('#', rl)
        for j, (a, b) in enumerate(zip(pt, rt)):
            if a == b: continue
            g = abs(float(a) - float(b)); mvj = max(abs(float(num.findall([l.rstrip() for l in s[key]][li])[j]) - float(b)) for s in seeds)
            toks.append(f'{b}->{a}: gap {g:.4g}, R moves {mvj:.4g}'); tokok &= mvj >= g
        ok = nmoved > 0 and tokok; allnoise &= ok
        rows.append([f'{lab} line {li+1}: port {pl.strip()!r} | R {rl.strip()!r}', 'n/a (text)', f'{key} line {li+1}', '; '.join(toks), '',
                     f'R text changed in {nmoved} of 20', 'noise (R text moves there, every differing number within R movement)' if ok else 'NOT NOISE', 'text'])
hdr = ['name', 'record', 'case id', 'issue (quantity at position, as recorded)', 'port-R abs gap', 'R quantity located in base run (seed 0)', 'max move of R over seeds', 'move/gap', 'seeds moved', 'seeds', 'jitter', 'verdict', 'kind']
with open(os.path.join(H, 'evidence-matreg-cor-nearpd.tsv'), 'w') as fh:
    fh.write('\t'.join(hdr) + '\n')
    for nm in ('matreg', 'Matreg', 'matreg_confint', 'matreg_print', 'matreg_summary'):
        for r in rows:
            fh.write('\t'.join([nm, 'matreg_fresh', 'matreg/cor-nearpd', r[0], r[1], r[2], r[3], r[4], r[5], '20', JIT, r[6], r[7]]) + '\n')
print('seed 0 reproduces oracle:', rep); print('rows', len(rows), 'all noise:', allnoise)
for r in rows: print(r[6], '|', r[0][:110], '|', r[1], r[3][:90], r[4], r[5])
