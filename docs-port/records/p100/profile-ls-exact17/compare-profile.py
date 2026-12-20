# SPDX-License-Identifier: GPL-2.0-only
# The ONE comparison of lane jl-argsweep-r2 (6 Dec 2026; one rule added against lane jl-argsweep: a trace argument that is a named object on both sides
# is compared by its common names, see SPEC.md): oracle-jl-argsweep.json (R) against port-jl-argsweep.json (Julia port).
# Rules: SPEC.md "Comparison" and TOLERANCE.md (both written before any run). Writes results-jl-argsweep.json, rows-jl-argsweep.tsv,
# per-function-counts.tsv and prints the totals.   Usage: python3 compare-jl-argsweep.py [oracle] [port] [out-prefix]
import json, sys, math, collections, re
ORA = sys.argv[1] if len(sys.argv) > 1 else 'oracle-jl-argsweep.json'
PORT = sys.argv[2] if len(sys.argv) > 2 else 'port-jl-argsweep.json'
PRE = sys.argv[3] if len(sys.argv) > 3 else ''
SPEC = json.load(open('spec-profile.json')); O = json.load(open(ORA)); P = json.load(open(PORT))
RC = {c['id']: c for c in O['cases']}; PC = {c['id']: c for c in P['cases']}; SC = {c['id']: c for c in SPEC['cases']}
TOL = {'A': (1e-10, 1e-12), 'B': (1e-6, 1e-8)}
ws = lambda s: ' '.join(str(s).split())
def aslist(v): return v if isinstance(v, list) else [v]
def dec(z):
    if z is None or z in ('NA', 'NaN'): return math.nan
    if z == 'Inf': return math.inf
    if z == '-Inf': return -math.inf
    if isinstance(z, bool): return 1.0 if z else 0.0
    return float(z)
def numcmp(g, w, kind, label, issues):
    rt, at = TOL[kind]
    if len(g) != len(w):
        issues.append(f'{label}: length {len(g)} vs R {len(w)}'); return False, 0.0
    ok = True; mx = 0.0
    for i, (a, b) in enumerate(zip(g, w)):
        if math.isnan(a) or math.isnan(b):
            if not (math.isnan(a) and math.isnan(b)):
                if ok: issues.append(f'{label}[{i+1}]: port {a}, R {b} (NA position)')
                ok = False
        elif math.isinf(a) or math.isinf(b):
            if a != b:
                if ok: issues.append(f'{label}[{i+1}]: port {a}, R {b}')
                ok = False
        else:
            d = abs(a - b)
            if d <= at + rt * abs(b):
                if b != 0: mx = max(mx, d / abs(b))
            else:
                if ok: issues.append(f'{label}[{i+1}]: port {a!r}, R {b!r} (abs gap {d:.3g}, rel {d / abs(b) if b else d:.3g}, kind {kind})')
                ok = False
    return ok, mx

# ---------------------------------------------------------------- channel "numbers" (leaves of the returned value)
def leafmap(leaves):
    m = collections.OrderedDict()
    for l in leaves or []:
        m.setdefault(l['path'], l)
    return m
def cmp_leaves(rl, pl, kind):
    """returns dict(comparable, ok, n, n_ok, rule, issues, maxgap, r_only, port_only, type_diff)"""
    # r2: the element 'time' of a fit is the elapsed run time in seconds; it is not a result and is left out on both sides
    rl = [l for l in (rl or []) if l['path'].split('/')[-1] != 'time']; pl = [l for l in (pl or []) if l['path'].split('/')[-1] != 'time']
    R = leafmap(rl); Pm = leafmap(pl); issues = []; n = n_ok = 0; mx = 0.0; tdiff = 0
    common = [p for p in R if p in Pm]
    rule = 'paths'
    pairs = [(p, R[p], Pm[p]) for p in common]
    def nums(m): return [(p, l) for p, l in m.items() if 'num' in l]
    if not any(('num' in a and 'num' in b) or ('chr' in a and 'chr' in b) for _, a, b in pairs):
        rn = nums(R); pn = nums(Pm)
        if len(rn) == 1 and len(pn) == 1:
            rule = 'single numeric leaf'; pairs = [(f'{rn[0][0]}|{pn[0][0]}', rn[0][1], pn[0][1])]
        else:
            rv = [z for _, l in rn for z in aslist(l['num'])]; pv = [z for _, l in pn for z in aslist(l['num'])]
            if rn and pn and len(rv) == len(pv):
                rule = 'all numeric leaves concatenated'; pairs = [('(concatenated)', {'num': rv}, {'num': pv})]
            else:
                rc = [(p, l) for p, l in R.items() if 'chr' in l]; pc = [(p, l) for p, l in Pm.items() if 'chr' in l]
                if len(rc) == 1 and len(pc) == 1 and not rn and not pn:
                    rule = 'single text leaf'; pairs = [(f'{rc[0][0]}|{pc[0][0]}', rc[0][1], pc[0][1])]
                else: pairs = []
    for p, a, b in pairs:
        if a.get('nothing') or b.get('nothing'): continue
        if 'num' in a and 'num' in b:
            n += 1; ok, g = numcmp([dec(z) for z in aslist(b['num'])], [dec(z) for z in aslist(a['num'])], kind, p, issues); n_ok += ok; mx = max(mx, g)
        elif 'chr' in a and 'chr' in b:
            n += 1; w = [str(z).rstrip() for z in aslist(a['chr'])]; g = [str(z).rstrip() for z in aslist(b['chr'])]
            ok = g == w; n_ok += ok
            if not ok: issues.append(f'{p}: port text {g[:4]}, R text {w[:4]}')
        else: tdiff += 1
    return dict(comparable=n > 0, ok=(n > 0 and n == n_ok), n=n, n_ok=n_ok, rule=rule, issues=issues[:12], n_issues=len(issues), maxgap=mx,
                r_only=len([p for p in R if p not in Pm]), port_only=len([p for p in Pm if p not in R]), type_diff=tdiff)

# ---------------------------------------------------------------- channel "trace" (rule of jl-plots/run-jl-plots.jl, in Python)
KEYS = ("x", "y", "x0", "y0", "x1", "y1", "xleft", "ybottom", "xright", "ytop", "a", "b", "h", "v", "at", "side", "mat", "xlim", "ylim", "usr", "col", "border", "bg",
        "lty", "pch", "lwd", "adj", "pos", "font", "labels", "text", "legend", "cex", "xlab", "ylab", "main")
LABKEYS = ("labels", "text", "legend", "xlab", "ylab", "main")
def isna(v): return v is None or (isinstance(v, float) and math.isnan(v)) or (isinstance(v, str) and v in ('NA', 'NaN'))
def flatv(v):
    if v is None: return [None]
    if isinstance(v, dict): return [e for x in v.values() for e in flatv(x)]
    if isinstance(v, list): return [e for x in v for e in flatv(x)]
    return [v]
def isnum(v): return isinstance(v, (int, float)) and not isinstance(v, bool)
def tonumber(v): return math.inf if v == 'Inf' else -math.inf if v == '-Inf' else v
def cmp_val(r, p, kind, label=False):
    if isinstance(r, dict) and isinstance(p, dict):       # r2: a named object on both sides (a histogram, a density): its common names, one by one
        common = [k for k in r if k in p]; sk = 0
        if not common: return False, f'named objects without a common name: R {list(r)[:6]} port {list(p)[:6]}', 0
        for k in common:
            ok, m, s_ = cmp_val(r[k], p[k], kind, label); sk += s_
            if not ok: return False, f'{k}: {m}', sk
        return True, '', sk
    rt, at = TOL[kind]; a = [tonumber(z) for z in flatv(r)]; b = [tonumber(z) for z in flatv(p)]; skipped = 0
    if a == [None]: return (all(isna(z) for z in b) or not b), 'NULL in R, port has a value', 0
    if len(a) != len(b): return False, f'length {len(a)} vs {len(b)}', 0
    for i, (u, w) in enumerate(zip(a, b)):
        if isna(u) or isna(w):
            if not (isna(u) and isna(w)): return False, f'NA mismatch at {i+1}: R={u!r} port={w!r}', 0
            continue
        if isnum(u) and isnum(w):
            if u == w: continue
            if math.isinf(u) or math.isinf(w): return False, f'Inf mismatch at {i+1}: R={u} port={w}', 0
            d = abs(u - w)
            if d > rt * abs(u) + at: return False, f'value at {i+1}: R={u!r} port={w!r} (abs gap {d:.3g})', 0
        elif isinstance(u, bool) or isinstance(w, bool):
            if u != w: return False, f'logical mismatch at {i+1}: R={u} port={w}', 0
        else:
            su, sw = str(u), str(w)
            if su != sw:
                if label and su.startswith(('expression(', 'function(', 'c(', 'paste')): skipped += 1
                else: return False, f'string at {i+1}: R={su!r} port={sw!r}', 0
    return True, '', skipped
def cmp_trace(rt_, pt, kind):
    rt_ = [t for t in (rt_ or []) if not (t['fn'] == 'qqnorm' and (t.get('args') or {}).get('plot.it', True) is False)]
    if pt is None: return dict(comparable=False, ok=False, issues=['port result carries no trace'], n=len(rt_))
    msgs = []
    if len(rt_) != len(pt) or any(a['fn'] != b['fn'] for a, b in zip(rt_, pt)):
        return dict(comparable=True, ok=False, n=len(rt_), issues=['sequence of primitives differs: R=' + ','.join(t['fn'] for t in rt_)[:160] + ' port=' + ','.join(t['fn'] for t in pt)[:160]])
    for i, (rc, pc) in enumerate(zip(rt_, pt)):
        ra = rc.get('args') or {}; pa = pc.get('args') or {}
        if isinstance(ra, list): ra = {}
        for k in KEYS:
            if k not in ra: continue
            if k not in pa: msgs.append(f"call {i+1} ({pc['fn']}): key '{k}' missing in port"); continue
            ok, m, _ = cmp_val(ra[k], pa[k], kind, label=(k in LABKEYS))
            if not ok: msgs.append(f"call {i+1} ({pc['fn']}) {k}: {m}")
        if rc.get('usr') is not None:
            ok, m, _ = cmp_val(rc['usr'], pc.get('usr'), kind)
            if not ok: msgs.append(f"call {i+1} ({pc['fn']}) usr: {m}")
    return dict(comparable=True, ok=not msgs, n=len(rt_), issues=msgs[:12], n_issues=len(msgs))

# ---------------------------------------------------------------- does the argument change anything (same side, against the base call)?
def same_side_effect(a, b, mode):
    """True when result a differs from result b in a channel of the mode; None when one of them stopped"""
    if a is None or b is None or 'error' in a or 'error' in b: return None
    if mode in ('value', 'text') and a.get('text') != b.get('text'): return True
    if mode in ('value', 'trace') and json.dumps(a.get('leaves'), sort_keys=True) != json.dumps(b.get('leaves'), sort_keys=True): return True
    if mode == 'trace' and json.dumps(a.get('trace'), sort_keys=True) != json.dumps(b.get('trace'), sort_keys=True): return True
    return False

NOKW = re.compile(r'unsupported keyword argument|got unsupported keyword|does not support all of the given keyword|ARGSWEEP-NOENTRY')
def compare_case(cid):
    s = SC[cid]; r = RC.get(cid); p = PC.get(cid); mode = s['mode']; kind = s['kind']
    out = dict(id=cid, fn=s['fn'], mode=mode, kind=kind)
    if r is None or p is None: out.update(verdict='harness: case missing', issues=['case missing from ' + ('oracle' if r is None else 'port output')]); return out
    rerr = r.get('error'); perr = p.get('error')
    if rerr is not None and perr is not None:
        out.update(verdict='both_stop', error_text_equal=ws(rerr) == ws(perr), r_error=ws(rerr)[:300], port_error=ws(perr)[:300]); return out
    if rerr is not None:
        out.update(verdict='r_stops_port_returns', r_error=ws(rerr)[:300], port_type=p.get('type')); return out
    if perr is not None:
        why = 'setup object failed in the port' if p.get('setup_object_failed') else ('argument not accepted' if NOKW.search(perr) else 'port error')
        out.update(verdict='rejected', rejected_why=why, port_error=ws(perr)[:400], port_error_type=p.get('error_type')); return out
    ch = {}
    if mode in ('value', 'trace'): ch['numbers'] = cmp_leaves(r.get('leaves'), p.get('leaves'), kind)
    if mode in ('value', 'text'):
        rt_, pt = r.get('text'), p.get('text')
        ch['text'] = dict(comparable=rt_ is not None and pt is not None, ok=(rt_ is not None and aslist(rt_) == aslist(pt)))
        if ch['text']['comparable'] and not ch['text']['ok']:
            a, b = aslist(rt_), aslist(pt); j = next((i for i, (x, y) in enumerate(zip(a, b)) if x != y), min(len(a), len(b)))
            ch['text']['issues'] = [f'first difference at line {j+1} (R has {len(a)} lines, port {len(b)}): R {a[j] if j < len(a) else None!r} | port {b[j] if j < len(b) else None!r}']
    if mode == 'trace': ch['trace'] = cmp_trace(r.get('trace'), p.get('trace'), kind)
    out['channels'] = ch
    return out

res = collections.OrderedDict((c['id'], compare_case(c['id'])) for c in SPEC['cases'])
base_of = {}
for row in SPEC['rows']:
    if row['status'] in ('swept', 'in_base'): base_of[row['case']] = row['base']
# verdict of the cases where both sides returned: value mode uses the text channel only when the base call's text equals R's (TOLERANCE.md)
def used_channels(cid):
    c = res[cid]; ch = c.get('channels') or {}; mode = c['mode']; use = []
    for k, v in ch.items():
        if not v.get('comparable'): continue
        if k == 'text' and mode == 'value':
            b = res.get(base_of.get(cid, cid)); bt = ((b or {}).get('channels') or {}).get('text')
            if not (bt and bt.get('comparable') and bt.get('ok')): continue
        use.append(k)
    return use
for cid, c in res.items():
    if 'channels' not in c: continue
    use = used_channels(cid); c['channels_used'] = use
    if not use: c['verdict'] = 'not_comparable'
    else: c['verdict'] = 'match' if all(c['channels'][k]['ok'] for k in use) else 'differs'
    c['maxgap'] = (c['channels'].get('numbers') or {}).get('maxgap', 0.0)
    c['issues'] = [f'{k}: {m}' for k in use if not c['channels'][k]['ok'] for m in (c['channels'][k].get('issues') or [])][:10]
for cid, c in res.items():
    b = base_of.get(cid)
    if b and b != cid:
        c['r_effect'] = same_side_effect(RC.get(cid), RC.get(b), c['mode']); c['port_effect'] = same_side_effect(PC.get(cid), PC.get(b), c['mode'])
        c['base_verdict'] = res[b]['verdict'] if b in res else None

rows = []
for row in SPEC['rows']:
    o = dict(fn=row['fn'], arg=row['arg'], status=row['status'])
    if row['status'] in ('dots', 'not_swept'):
        o.update(verdict='not_swept', why=row['reason'])
    else:
        c = res[row['case']]; o.update(case=row['case'], verdict=c['verdict'], kind=c['kind'], mode=c['mode'])
        for k in ('r_effect', 'port_effect', 'base_verdict', 'rejected_why', 'error_text_equal', 'maxgap'):
            if k in c: o[k] = c[k]
        o['first_issue'] = (c.get('issues') or [c.get('port_error') or c.get('r_error') or ''])[0][:260]
    rows.append(o)
json.dump(dict(cases=list(res.values()), rows=rows, port_setup_errors=P.get('setup_errors'), r_setup_errors=O['meta'].get('setup_errors'),
               port_source_state=P.get('source_state')), open(PRE + 'results-jl-argsweep.json', 'w'), indent=1)
with open(PRE + 'rows-jl-argsweep.tsv', 'w') as f:
    f.write('fn\targ\tstatus\tverdict\tkind\tmode\tr_effect\tport_effect\tbase_verdict\tdetail\n')
    for o in rows:
        f.write('\t'.join(str(x) for x in (o['fn'], o['arg'], o['status'], o['verdict'], o.get('kind', ''), o.get('mode', ''), o.get('r_effect', ''), o.get('port_effect', ''), o.get('base_verdict', ''),
                                           (o.get('why') or o.get('rejected_why', '') + ' ' + o.get('first_issue', '')).replace('\t', ' ').replace('\n', ' ').strip())) + '\n')
VERD = ['match', 'differs', 'rejected', 'both_stop', 'r_stops_port_returns', 'not_comparable', 'not_swept']
tot = collections.Counter(o['verdict'] for o in rows)
per = collections.OrderedDict()
for o in rows: per.setdefault(o['fn'], collections.Counter())[o['verdict']] += 1
with open(PRE + 'per-function-counts.tsv', 'w') as f:
    f.write('function\trows\t' + '\t'.join(VERD) + '\n')
    for fn, c in per.items(): f.write(fn + '\t' + str(sum(c.values())) + '\t' + '\t'.join(str(c.get(v, 0)) for v in VERD) + '\n')
    f.write('TOTAL\t' + str(len(rows)) + '\t' + '\t'.join(str(tot.get(v, 0)) for v in VERD) + '\n')
assert sum(tot.values()) == len(rows) == len(SPEC['rows']); assert set(tot) <= set(VERD), set(tot) - set(VERD)
print('rows', len(rows), {v: tot.get(v, 0) for v in VERD})
ct = collections.Counter(c['verdict'] for c in res.values()); print('cases', len(res), dict(ct))
sw = [o for o in rows if o['status'] == 'swept']
print('swept rows', len(sw), dict(collections.Counter(o['verdict'] for o in sw)))
print('in_base rows', sum(o['status'] == 'in_base' for o in rows), dict(collections.Counter(o['verdict'] for o in rows if o['status'] == 'in_base')))
print('match rows: R effect seen', sum(1 for o in sw if o['verdict'] == 'match' and o.get('r_effect') is True), ' no R effect in the compared output', sum(1 for o in sw if o['verdict'] == 'match' and o.get('r_effect') is False))
print('differs rows: base call also differs', sum(1 for o in sw if o['verdict'] == 'differs' and o.get('base_verdict') == 'differs'), ' only with the argument', sum(1 for o in sw if o['verdict'] == 'differs' and o.get('base_verdict') != 'differs'))
print('rejected rows by cause', dict(collections.Counter(o.get('rejected_why') for o in rows if o['verdict'] == 'rejected')))
print('both_stop rows: error text equal', sum(1 for o in rows if o['verdict'] == 'both_stop' and o.get('error_text_equal')), ' not equal', sum(1 for o in rows if o['verdict'] == 'both_stop' and not o.get('error_text_equal')))
