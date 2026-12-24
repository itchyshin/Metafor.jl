# J4 equality table: for each element, bit equality (hex) and relative gap; NA must match NA.
import sys, csv
def rd(f):
    d = {}
    for l in open(f):
        if l.startswith('#'): continue
        c, e, i, h, dec = l.rstrip('\n').split('\t'); d[(c, e, int(i))] = h
    return d
def val(h): return None if h == 'NA' else float.fromhex(h)
def cmp(a, b, label, w):
    A, B = rd(a), rd(b); keys = sorted(set(A) | set(B))
    nbit = nna = 0; worst = (0.0, None); bad = []
    for k in keys:
        ha, hb = A.get(k, 'MISSING'), B.get(k, 'MISSING')
        va, vb = (val(ha) if ha != 'MISSING' else None), (val(hb) if hb != 'MISSING' else None)
        if ha == hb: nbit += 1; g = 0.0
        elif va is None or vb is None: g = float('inf'); nna += 1
        else: g = abs(va - vb) / max(abs(vb), 1e-300) if vb != 0 else abs(va)
        if g > worst[0]: worst = (g, k)
        relok = g <= 1e-6 or (va is not None and vb is not None and abs(va - vb) <= 1e-8)
        if not relok: bad.append(k)
        w.writerow([label, k[0], k[1], k[2], ha, hb, 'bit-equal' if ha == hb else ('NA-mismatch' if g == float('inf') else '%.3g' % g), 'yes' if relok else 'NO'])
    print(f"{label}: {len(keys)} numbers, {nbit} bit-equal, {nna} NA mismatches, worst rel gap {worst[0]:.3g} at {worst[1]}, outside opt tol (1e-6 rel / 1e-8 abs): {len(bad)} {bad[:6]}")
w = csv.writer(open('equality-table.csv', 'w', newline='')); w.writerow(['comparison', 'case', 'element', 'index', 'left_hex', 'right_hex', 'rel_gap', 'within_opt_tol'])
cmp('J-bcg-R-exact-hex.out', 'R-bcg-R-exact-hex.out', 'port(exact) vs R(exact)', w)
cmp('J-bcg-oracle-json-15digit.out', 'R-bcg-oracle-json-15digit.out', 'port(15) vs R(15)', w)
cmp('J-bcg-oracle-json-15digit.out', 'R-bcg-R-exact-hex.out', 'port(15) vs R(exact) [= the published comparison]', w)
cmp('R-bcg-oracle-json-15digit.out', 'R-bcg-R-exact-hex.out', 'R(15) vs R(exact)', w)
cmp('R-bcg-R-17digit.out', 'R-bcg-R-exact-hex.out', 'R(17-digit text read by R; 1 yi off by 1 ulp) vs R(exact)', w)
cmp('J-bcg-R-exact-hex.out', 'J-bcg-oracle-json-15digit.out', 'port(exact) vs port(15)', w)
