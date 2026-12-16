# Rule R7 evidence: R against the port for qqnorm(label = "out"), polygon y of the envelope (26 values).
import csv, collections, statistics as st
def rd(f): return list(csv.DictReader(open(f), delimiter='\t'))
print("== labelout: polygon y, 26 values")
def load(f):
    d = collections.defaultdict(lambda: collections.defaultdict(list))
    for r in rd(f): d[r['mode']][int(r['idx'])].append(float(r['y']))
    return d
RL = load('R-labelout.tsv'); JL = load('julia-labelout.tsv')
for s in ('seed1234', 'seed7', 'seed99'):
    m = max(abs(RL[s][i][0] - JL[s][i][0]) for i in RL[s]); print(f"  {s}: max |R - port| over 26 values = {m:.3g}")
inr = 0; n = 0; zs = []
for i in sorted(RL['unseeded']):
    a = RL['unseeded'][i]; b = JL['unseeded'][i]
    sd = st.pstdev(a); n += 1
    inr += (min(a) <= st.mean(b) <= max(a))
    zs.append((st.mean(b) - st.mean(a)) / (sd / 10) if sd > 0 else 0)
print(f"  unseeded 100 runs each: port mean inside R's min..max for {inr}/{n} positions; max |z| of (port mean - R mean)/(R sd/10) = {max(abs(z) for z in zs):.2f}")
print("  R run-to-run sd (positions 1,5,13,26):", [round(st.pstdev(RL['unseeded'][i]), 4) for i in (1, 5, 13, 26)], " port:", [round(st.pstdev(JL['unseeded'][i]), 4) for i in (1, 5, 13, 26)])
print("  R range (max-min) at positions 1,5,13,26:", [round(max(RL['unseeded'][i]) - min(RL['unseeded'][i]), 3) for i in (1, 5, 13, 26)])
