"""Pass 161 (journal 221): thick continental land by crystalline bin, model against Earth (rule.md).
python thick_bins.py <arm dir> [tag, default t+0000.0]"""
import sys, glob
sys.path[:0] = glob.glob('packages/*/src') + ['outputs/planet-calibration/precheck-p82-stepback']
import numpy as np
import common as C

ARM = sys.argv[1]; TAG = sys.argv[2] if len(sys.argv) > 2 else 't+0000.0'
EDGES = [45, 50, 55, 60, 65, 70, 1e9]
NAMES = ['45-50', '50-55', '55-60', '60-65', '65-70', '>=70']
TERMS = ['airy', 'dens', 'sedc', 'C', 'dyn', 'rest']
g = C.graph(); a = g.area


def bins(z, tc, terms, m0):
    out = []
    for lo, hi in zip(EDGES[:-1], EDGES[1:]):
        m = m0 & (tc >= lo*1e3) & (tc < hi*1e3); w = a[m]; W = w.sum()
        r = {'A': W/1e12, 'z': float((w*z[m]).sum()/W) if W > 0 else np.nan}
        for k, v in terms.items():
            r[k] = float((w*v[m]).sum()/W) if W > 0 else np.nan
        out.append(r)
    return out


E = C.earth(C.run_params(f'{ARM}/seed1001'))
cE = np.clip(np.nan_to_num(E['c_seis_clip']), -1e9, 1e9)
landE = (E['z'] > 0) & ~E['ice'] & E['cont']
tE = {'airy': E['airy'], 'dens': E['dens'], 'sedc': E['sedc'], 'C': cE, 'dyn': np.zeros(g.size)}
tE['rest'] = E['z']-sum(tE.values())
eb = bins(E['z'], E['Tc'], tE, landE)
A65E = a[landE & (E['Tc'] >= 65e3)].sum()/1e12; A70E = a[landE & (E['Tc'] >= 70e3)].sum()/1e12

rows, a65, a70 = [], [], []
for s in C.SEEDS:
    P = C.planet(s, TAG, ARM)
    z = P['zd']-P['sea']; land = (z > 0) & P['cont']
    t = {'airy': P['airy'], 'dens': P['dens'], 'sedc': P['sedc'], 'C': P['cterm'], 'dyn': P['dyn'],
         'rest': P['rest']-P['sea']}
    rows.append(bins(z, P['T'], t, land))
    a65.append(a[land & (P['T'] >= 65e3)].sum()/1e12); a70.append(a[land & (P['T'] >= 70e3)].sum()/1e12)
mb = [{k: np.nanmean([r[b][k] for r in rows]) for k in rows[0][b]} for b in range(len(NAMES))]

print(f"{ARM} {TAG}; terms: airy dens sedc C dyn rest (model rest includes the sea; z above sea)")
for n, r, e in zip(NAMES, mb, eb):
    print(f"  {n:>6}: A {r['A']:.3f} / {e['A']:.3f} Mkm2  z {r['z']:.0f} / {e['z']:.0f}  " +
          '  '.join(f"{k} {r[k]:+.0f}/{e[k]:+.0f}" for k in TERMS))
w = np.array([mb[2]['A'], mb[3]['A']]); w = w/w.sum()
gap = {k: sum(w[i]*(mb[2+i][k]-eb[2+i][k]) for i in range(2)) for k in ['z']+TERMS}
ed = {k: sum(w[i]*eb[2+i][k] for i in range(2)) for k in TERMS}
md = {k: sum(w[i]*mb[2+i][k] for i in range(2)) for k in TERMS}
print(f"Q2 55-65 km weighted: gap z {gap['z']:+.0f} = " + ' '.join(f"{k} {gap[k]:+.0f}" for k in TERMS))
print(f"   Earth dens {ed['dens']:+.0f}, Earth rest {ed['rest']:+.0f} (ratio rest/|dens| {ed['rest']/abs(ed['dens']):+.2f});"
      f" model dens {md['dens']:+.0f}, model rest {md['rest']:+.0f}")
print(f"Q3 area >= 65 km: model {np.mean(a65):.3f} (per seed {' '.join(f'{x:.3f}' for x in a65)}) / Earth {A65E:.3f}"
      f" ({np.mean(a65)/A65E:.2f}); >= 70 km: {np.mean(a70):.3f} / {A70E:.3f}")
