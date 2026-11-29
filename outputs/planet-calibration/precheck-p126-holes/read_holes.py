"""Pass 126: read hole_trace.py's replays against journal 179's rule. Usage: read_holes.py (repo root)."""
import json
from pathlib import Path

R = Path(__file__).resolve().parent/'runs'
C = ('consumed_collision', 'consumed_subducted', 'consumed_ocean', 'older')
YR = 250e6
pool = {c: 0. for c in C}; carry = {'consumed': 0, 'older': 0}
print('seed | holes km3/yr | shares: consumed collision / subducted / ocean | older | consumed total | ledger check | fills, '
      'world node continental | mean fill thickness by class, km | hidden count at fill')
for f in sorted(R.glob('holes_*.json')):
    d = json.loads(f.read_text()); v = d['created_m3']; n = d['count']; T = sum(v.values())
    sh = {c: v[c]/T for c in C}; cons = sh['consumed_collision']+sh['consumed_subducted']+sh['consumed_ocean']
    for c in C:
        pool[c] += v[c]
    carry['consumed'] += cons >= .3; carry['older'] += sh['older'] >= .3
    led = abs(T-d['ledger_holes_m3'])/max(abs(d['ledger_holes_m3']), 1.)
    ex = d['extra']
    mt = ' / '.join(f"{(v[c]/n[c]/1e3/ 1.) if n[c] else 0:.2f}" for c in C)
    print(f"{d['seed']} | {T/1e9/YR:+.3f} | {sh['consumed_collision']:.2f} / {sh['consumed_subducted']:.2f} / "
          f"{sh['consumed_ocean']:.2f} | {sh['older']:.2f} | {cons:.2f} | {led:.1e} | {ex['fills']}, "
          f"{ex['world_cont_nodes']/max(ex['fills'], 1):.2f} | nodes {' / '.join(str(n[c]) for c in C)} | "
          f"{dict(sorted(ex['hidden_count_at_fill'].items(), key=lambda x: int(x[0]))) }")
P = sum(pool.values())
cons = sum(pool[c] for c in C[:3])/P
print(f"\npooled: consumed {cons:.2f} (>= 0.3 on {carry['consumed']} of 6), older {pool['older']/P:.2f} (>= 0.3 on {carry['older']} of 6); "
      + ', '.join(f'{c} {pool[c]/P:.2f}' for c in C))
if cons >= .5 and carry['consumed'] >= 5:
    print('rule: the consumed classes carry the fill (consume-then-refill)')
elif pool['older']/P >= .5 and carry['older'] >= 5:
    print('rule: "older" carries the fill')
else:
    print('rule: neither carries it')
