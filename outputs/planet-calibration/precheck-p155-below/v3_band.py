"""Pass 155: the ledger veto with its update-share band read over several default-path control sets (journal 214).
Each reference is <sweep>/reviews/v3_split.txt:<arm>.  Per window: the residual range and the update-share range over
all the references' seeds pooled, the share range widened by 2 sd of the pooled shares (ddof 1).  Each seed of the
tested arm passes if its residual lies in the pooled residual range, else if its share lies in the widened band.
python v3_band.py <tested v3_split.txt> <tested arm> <ref1 v3_split.txt>:<arm> [<ref2>:<arm> ...]"""
import re, sys
import numpy as np


def read(path):
    arm, d = None, {}
    for l in open(path):
        if not l.startswith(' '):
            arm = l.strip(); continue
        m = re.match(r'\s+(seed\d+) (whole run|last 40)\s*: residual ([-+.\d]+) .* update / crystalline erosion ([-+.\d]+)', l)
        if m:
            d.setdefault(arm, {}).setdefault(m[2], {})[m[1]] = (float(m[3]), float(m[4]))
    return d


tested = read(sys.argv[1])[sys.argv[2]]
refs = []
for a in sys.argv[3:]:
    path, arm = a.rsplit(':', 1)
    refs.append(read(path)[arm])
ok = True
for w in ('whole run', 'last 40'):
    r = np.array([v[0] for ref in refs for v in ref[w].values()])
    s = np.array([v[1] for ref in refs for v in ref[w].values()])
    sd = s.std(ddof=1)
    lo, hi = s.min()-2*sd, s.max()+2*sd
    print(f"{w}: {len(refs)} reference sets, {len(s)} runs; residual {r.min():+.3f} ... {r.max():+.3f}; "
          f"share {s.min():+.3f} ... {s.max():+.3f}, sd {sd:.3f}, widened {lo:+.3f} ... {hi:+.3f}")
    for k, (res, sh) in tested[w].items():
        if r.min() <= res <= r.max():
            v = 'inside the residual range'
        elif lo <= sh <= hi:
            v = f'residual outside, share {sh:+.3f} inside'
        else:
            v = f'FAIL (residual {res:+.3f}, share {sh:+.3f})'; ok = False
        print(f"  {k}: {res:+.3f}: {v}")
print('ledger veto:', 'pass' if ok else 'FAIL')
