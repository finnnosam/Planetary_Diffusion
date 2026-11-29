"""Pass 125: read merge_trace.py's replays against journal 178's rule. Usage: read_merge.py (repo root)."""
import json
from pathlib import Path

import numpy as np

R = Path(__file__).resolve().parent/'runs'
YR = 250e6
TERMS = ('hidden', 'ocean', 'sampling', 'fill')
sgn = {'hidden': 1, 'ocean': 1, 'sampling': 1, 'fill': -1}     # share of the loss L: losses positive, the fill's gain negative
tot = {k: 0. for k in TERMS}; Ltot = 0.
print('seed | merges | ledger merge km3/yr | change km3/yr | shares of the net loss L: hidden (under big) / ocean / sampling / fill'
      ' | identity max |dV - terms| / |dV|, |dV - ledger|')
carry = {k: 0 for k in TERMS}
for f in sorted(R.glob('merge_*.json')):
    d = json.loads(f.read_text()); M = d['merges']; tag = f.stem[6:]
    dV = sum(m['change'] for m in M); L = -dV
    S = {k: sum(m[k] for m in M) for k in TERMS}
    hb = sum(m['hidden_under_big'] for m in M)
    idn = max([abs(m['change']-(-m['hidden']-m['ocean']-m['sampling']+m['fill']))/max(abs(m['change']), 1.) for m in M] or [0.])
    led = max([abs(m['change']-m['ledger_change']) for m in M] or [0.])
    sh = {k: sgn[k]*S[k]/L if L else np.nan for k in TERMS}
    dev = tag.isdigit()
    if dev:
        Ltot += L
        for k in TERMS:
            tot[k] += sgn[k]*S[k]
            carry[k] += sh[k] >= .3
    print(f"{tag} | {len(M)} | {d['ledger_merge_m3']/1e9/YR:+.3f} | {dV/1e9/YR:+.3f} | {sh['hidden']:.2f} ({hb/L if L else 0:.2f}) / "
          f"{sh['ocean']:.2f} / {sh['sampling']:+.2f} / {sh['fill']:+.2f} | {idn:.1e}, {led:.1e} m3"
          + ('' if dev else '   (beside; not deciding)'))
print('\npooled over 1001-1006: ' + ', '.join(f'{k} {tot[k]/Ltot:+.2f} (>= 0.3 on {carry[k]} of 6 seeds)' for k in TERMS))
for k in ('hidden', 'ocean', 'sampling'):
    if tot[k]/Ltot >= .5 and carry[k] >= 5:
        print(f'rule: "{k}" carries the merge loss')
print('\nscaling (reported): per merge, loss -change against the hidden volume; the hidden crust\'s mean thickness against the small plate\'s')
for f in sorted(R.glob('merge_*.json')):
    M = json.loads(f.read_text())['merges']
    if len(M) < 3:
        continue
    h = np.array([m['hidden'] for m in M]); l = -np.array([m['change'] for m in M])
    th = np.array([m['hidden_mean_thick_m'] for m in M]); ts = np.array([m['small_mean_thick_m'] for m in M])
    ha = np.array([m['hidden_area_mkm2'] for m in M])
    r = np.corrcoef(h, l)[0, 1]
    print(f"{f.stem[6:]}: r(loss, hidden) {r:.2f}; hidden area mean {ha.mean():.3f} Mkm2; hidden thickness {np.average(th, weights=np.maximum(ha, 1e-12))/1e3:.1f} km "
          f"against the small plate's {ts.mean()/1e3:.1f} km; loss total {l.sum()/1e9:.3g} km3")
