"""Pass 156 (journals 215-216): the ledger's merge and hole terms of tested arms against the range pooled over
default-path control sets, and the merge term's distance from 0 against the sweep's control, seed by seed. One-sided
(gotchas): a term above the pooled maximum is crust made outside the physics and fails; a term below the range is
reported, not failed.
  python v3_terms.py <sweep v3_split.txt> <control arm> <arm> [<arm> ...] -- <ref v3_split.txt>:<arm> ..."""
import re, sys
import numpy as np


def read(path):
    arm, d = None, {}
    for l in open(path):
        if not l.startswith(' '):
            arm = l.strip(); continue
        m = re.match(r'\s+(seed\d+) (whole run|last 40)\s*: residual \S+ = merge ([-+.\d]+) \+ pieces ([-+.\d]+) \+ holes ([-+.\d]+)', l)
        if m:
            d.setdefault(arm, {}).setdefault(m[2], {})[m[1]] = {'merge': float(m[3]), 'holes': float(m[5])}
    return d


cut = sys.argv.index('--')
sw = read(sys.argv[1]); ctrl = sys.argv[2]; arms = sys.argv[3:cut]
refs = [read(p)[a] for p, a in (x.rsplit(':', 1) for x in sys.argv[cut+1:])]
ok = True
for w in ('whole run', 'last 40'):
    for term in ('merge', 'holes'):
        v = np.array([r[w][s][term] for r in refs for s in r[w]])
        lo, hi = v.min(), v.max()
        for arm in arms:
            above = {s: x[term] for s, x in sw[arm][w].items() if x[term] > hi}
            below = {s: x[term] for s, x in sw[arm][w].items() if x[term] < lo}
            ok &= not above
            print(f"{w} {term}: pooled {lo:+.3f} ... {hi:+.3f}; {arm}: {' '.join(f'{x[term]:+.3f}' for x in sw[arm][w].values())}"
                  f" -> {'ABOVE (fails) ' + str(above) if above else 'not above'}{'; below (reported) ' + str(below) if below else ''}")
    for arm in arms:
        n = sum(abs(sw[arm][w][s]['merge']) < abs(sw[ctrl][w][s]['merge']) for s in sw[arm][w])
        print(f"{w}: {arm} merge term nearer 0 than {ctrl} on {n} of {len(sw[arm][w])} seeds "
              f"({' '.join(f'{sw[ctrl][w][s]['merge']:+.3f}>{sw[arm][w][s]['merge']:+.3f}' for s in sw[arm][w])})")
print('event terms:', 'pass' if ok else 'FAIL (above the controls)')
