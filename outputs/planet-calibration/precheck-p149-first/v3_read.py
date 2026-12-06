"""Pass 149: the ledger veto read as pass 139 read it (journal 196): each arm-B seed's crust residual inside the
control's range (whole run, last 40 Myr), else its update share of crystalline erosion inside the control's range
widened by 2 sd.  python v3_read.py <sweep>/reviews/v3_split.txt"""
import re, sys
import numpy as np
arm = None; d = {}
for l in open(sys.argv[1]):
    if not l.startswith(' '):
        arm = l.strip(); continue
    m = re.match(r'\s+(seed\d+) (whole run|last 40)\s*: residual ([-+.\d]+) .* update / crystalline erosion ([-+.\d]+)', l)
    if m:
        d.setdefault(arm, {}).setdefault(m[2], {})[m[1]] = (float(m[3]), float(m[4]))
A, B = list(d)
ok = True
for w in ('whole run', 'last 40'):
    r = np.array([v[0] for v in d[A][w].values()]); s = np.array([v[1] for v in d[A][w].values()])
    lo, hi = s.min()-2*s.std(ddof=1), s.max()+2*s.std(ddof=1)
    print(f"{w}: {A} residual {r.min():+.3f} ... {r.max():+.3f}; update share widened {lo:+.3f} ... {hi:+.3f}")
    for k, (res, sh) in d[B][w].items():
        if r.min() <= res <= r.max():
            v = 'inside the residual range'
        elif lo <= sh <= hi:
            v = f'residual outside, share {sh:+.3f} inside'
        else:
            v = f'FAIL (residual {res:+.3f}, share {sh:+.3f})'; ok = False
        print(f"  {B} {k}: {res:+.3f}: {v}")
print('ledger veto:', 'pass' if ok else 'FAIL')
