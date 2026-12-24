# Q10 (lane jl-p100-ruled, 20 Dec 2026): the R1 table for robust_fresh M_assmod/CS/vcov=CR3 in the 14-column layout of
# records/setaside-evidence-20dec/r1-n/r1-ratio-table.tsv, written from out/R-cr3-jitter.tsv (R) and out/J-cr3-seed0.txt (port).
# The case has no number on R's side at seed 0 (R stops), so the gap is a stop against a return: 'move/gap' is Inf where R returns at a seed.
import csv
rows = list(csv.DictReader(open('out/R-cr3-jitter.tsv'), delimiter='\t'))
port = open('out/J-cr3-seed0.txt').read().strip()
se = port.split('se = [')[1].rstrip(']').split(', ')
s0 = [r for r in rows if r['seed'] == '0'][0]
rest = [r for r in rows if r['seed'] != '0']
assert len(rest) == 20 and s0['outcome'] == 'STOP' and 'RETURNED' in port
ret = [r['seed'] for r in rest if r['outcome'] == 'RETURN']
vals = '; '.join(('RETURN se ' + r['se'].replace(',', ' ')) if r['outcome'] == 'RETURN' else 'STOP (rcond ' + r['vcovCR_error'].split('= ')[-1] + ')' for r in rest)
hdr = ['name', 'record', 'case id', 'element', 'port value', 'R seed 0 (oracle)', 'port-R abs gap', 'R max move over seeds 1-20', 'move/gap',
       'seeds where R equals the port', "seeds where R's NA status or text changes", 'R values seeds 1..20', 'verdict', 'extra note']
row = ['robust', 'robust_fresh', 'M_assmod/CS/vcov=CR3', 'outcome (stop or return) and se',
       'RETURN se ' + ' '.join('%.8g' % float(x) for x in se), 'STOP: ' + s0['robust_error'], 'stop against return (no number on R\'s side)',
       'R returns at %d of 20 seeds (se %s to %s)' % (len(ret), min(min(float(v) for v in r['se'].split(',')) for r in rest if r['outcome'] == 'RETURN'), max(max(float(v) for v in r['se'].split(',')) for r in rest if r['outcome'] == 'RETURN')),
       'Inf', '-', ';'.join(ret), vals, 'FOUND (R flips between stop and return)',
       "R stops when the smallest reciprocal condition number clubSandwich meets falls below machine epsilon (2.2e-16); at seed 0 it is 1.25e-16. The se R returns at the other seeds (0.061 to 1.70) come from a numerically singular matrix and are not a reference."]
with open('r1-ratio-table.tsv', 'w') as f:
    f.write('# 20 Dec 2026 (lane jl-p100-ruled, owner ruling Q10 of 20 Dec 2026): rule R1 for robust_fresh / M_assmod/CS/vcov=CR3. Live R 4.6.0, metafor 5.3-4, clubSandwich 0.6.1, macOS arm64 (r-cr3-jitter.R; raw table out/R-cr3-jitter.tsv, byte-identical to the 16 Dec run in jb-16dec/).\n')
    f.write('# Seed 0 = unchanged inputs (R stops, as in the stored R result); seeds 1 to 20: yi, vi, rho = 0.6 and the two sigma2 values multiplied by 1 + 1e-12 u, u uniform on (-1, 1), set.seed(10000 + seed).\n')
    f.write('# port value: the port at the lane head on the record\'s oracle inputs (port-cr3-seed0.jl; out/J-cr3-seed0.txt).\n')
    f.write('\t'.join(hdr) + '\n' + '\t'.join(row) + '\n')
print(len(ret), 'returns;', row[4])
