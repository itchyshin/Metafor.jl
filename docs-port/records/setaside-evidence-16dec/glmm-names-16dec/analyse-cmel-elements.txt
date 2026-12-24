#!/usr/bin/env python3
# R2 evidence table (lane jl-glmm-14dec): port (state given) against R's default CM.EL result (hessianCtrl r = 16) and against R's own results with r = 4..12.
# A failing element (kind B: |port - R16| > 1e-8 + 1e-6 |R16|) is listed with: R16, port, the six R values, whether the port is within kind B of R at every r <= 12 ("agrees with R at r<=12"),
# and the spread of R over r (max - min, all six) against the gap.   usage: analyse-cmel-elements.py <tag>
import json, sys, math
tag = sys.argv[1]
R = json.load(open('cmel-elements.json')); P = json.load(open(f'port-elements-{tag}.json'))
def L(x): return x if isinstance(x, list) else [x]
def f(z): return math.nan if z in (None, 'NA', 'NaN') else float(z)
def tol(r): return 1e-8 + 1e-6 * abs(r)
RS = [4, 6, 8, 10, 12, 16]
print(f'{"case":6s} {"element":11s} {"R(r=16)":>14s} {"port":>14s} {"gap":>9s} | R at r=4,6,8,10,12  | port~R(r<=12)  spread(R over r)>gap')
tot = n12 = nspread = 0; rows = []
for ds in R:
    for el in P[ds]:
        pv = [f(z) for z in P[ds][el]]
        rv = {r: [f(z) for z in L(R[ds][f'r{r}'][el])] if el in R[ds][f'r{r}'] else None for r in RS if 'error' not in R[ds][f'r{r}']}
        if 16 not in rv or rv[16] is None: continue
        for i, a in enumerate(pv):
            b = rv[16][i] if i < len(rv[16]) else math.nan
            if math.isnan(a) and math.isnan(b): continue
            gap = abs(a - b) if not (math.isnan(a) or math.isnan(b)) else math.inf
            if gap <= tol(b): continue
            lo = [rv[r][i] for r in RS[:-1] if r in rv and rv[r] is not None and i < len(rv[r])]
            agree = [abs(a - x) <= tol(x) for x in lo]
            allr = lo + [b]
            sp = max(allr) - min(allr)
            tot += 1; n12 += all(agree) and len(agree) > 0; nspread += sp > gap
            rows.append((ds, el, i + 1, b, a, gap, lo, agree, sp))
            print(f'{ds:6s} {el:11s} {b:14.8g} {a:14.8g} {gap:9.3g} | {" ".join(f"{x:.7g}" for x in lo)} | {"".join("Y" if x else "n" for x in agree)}  {sp:.3g} {sp > gap}')
print(f'failing elements {tot}; port agrees with R at every r<=12 for {n12}; spread of R over r exceeds the gap for {nspread}')
json.dump([list(map(str, r)) for r in rows], open(f'cmel-elements-failing-{tag}.json', 'w'))
