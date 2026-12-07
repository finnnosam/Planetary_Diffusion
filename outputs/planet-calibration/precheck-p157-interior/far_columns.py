"""Pass 157 (journal 217): far land (>= 300 km from water) by crystalline-crust bin, model against Earth on the same
n = 217 nodes. Q1: the far-low share (below 200 m) split exactly into crust mix and height within bins. Q2: per bin,
mean height above the sea and the column law's terms (precheck-p82-stepback/common.py). Q3: the model's split from
the start.  python far_columns.py <arm dir> [times, default -250,-200,-150,-100,-50,0]"""
import sys, glob
sys.path[:0] = glob.glob('packages/*/src') + ['outputs/planet-calibration/precheck-p82-stepback']
import numpy as np
import common as C
from planet_landscape import graph_landscape as gl

ARM = sys.argv[1]
TIMES = [float(t) for t in sys.argv[2].split(',')] if len(sys.argv) > 2 else [-250., -200., -150., -100., -50., 0.]
EDGES = [0, 30, 35, 40, 45, 50, 1e9]
NAMES = ['<30', '30-35', '35-40', '40-45', '45-50', '>=50']
TERMS = ['airy', 'dens', 'sedc', 'C', 'rest']
g = C.graph(); a = g.area


def far_mask(z, valid):
    land = z > 0
    coast_w = ~land & land[np.where(g.nbr >= 0, g.nbr, np.arange(g.size)[:, None])].any(1)
    d = gl.distance_to(coast_w, g.nbr, g.dist, 301e3)
    return land & valid & (d >= 300e3)


def split(z, tc, terms, far):
    """Per bin: share of far land s, far-low share f, mean height and terms (area-weighted)."""
    out = []
    A = a[far].sum()
    for lo, hi in zip(EDGES[:-1], EDGES[1:]):
        m = far & (tc >= lo*1e3) & (tc < hi*1e3)
        w = a[m]; W = w.sum()
        row = {'s': W/A, 'f': float(w[z[m] < 200].sum()/W) if W > 0 else np.nan,
               'z': float((w*z[m]).sum()/W) if W > 0 else np.nan}
        for k, v in terms.items():
            row[k] = float((w*v[m]).sum()/W) if W > 0 else np.nan
        out.append(row)
    return out, A, float(a[far & (z < 200)].sum()/A)


def model(seed, t):
    P = C.planet(seed, f't{t:+07.1f}', ARM)
    z = P['zd']-P['sea']
    tc = P['T']                                         # crystalline (the run's crust thickness is crystalline)
    terms = {'airy': P['airy'], 'dens': P['dens'], 'sedc': P['sedc'], 'C': P['cterm'], 'dyn': P['dyn'],
             'rest': P['rest']+P['dyn']-P['sea'], 'sea': -P['sea']*np.ones(g.size)}
    return split(z, tc, terms, far_mask(z, np.ones(g.size, bool)) & P['cont'])


E = C.earth(C.run_params(f'{ARM}/seed1001'))
ze = E['z']
cE = np.clip(np.nan_to_num(E['c_seis_clip']), -1e9, 1e9)
termsE = {'airy': E['airy'], 'dens': E['dens'], 'sedc': E['sedc'], 'C': cE, 'dyn': np.zeros(g.size),
          'rest': ze-(E['airy']+E['dens']+E['sedc']+cE), 'sea': np.zeros(g.size)}
eb, eA, ef = split(ze, E['Tc'], termsE, far_mask(ze, ~E['ice']) & E['cont'])


def table(rows, label):
    print(f"  {label:>8} | " + ' | '.join(f"{n:>6} s {r['s']:.3f} f {r['f']:.3f}" for n, r in zip(NAMES, rows)))


print(f"Earth: far land {eA/1e12:.1f} Mkm2, below 200 m {100*ef:.1f}%")
table(eb, 'Earth')
for t in TIMES:
    rows = [model(s, t) for s in C.SEEDS]
    mb = [{k: np.nanmean([r[0][b][k] for r in rows]) for k in rows[0][0][b]} for b in range(len(NAMES))]
    sd = [{k: np.nanstd([r[0][b][k] for r in rows]) for k in ('s', 'f', 'z')} for b in range(len(NAMES))]
    mf = np.mean([r[2] for r in rows])
    sm, se = np.array([r['s'] for r in mb]), np.array([r['s'] for r in eb])
    fm, fe = np.nan_to_num(np.array([r['f'] for r in mb])), np.nan_to_num(np.array([r['f'] for r in eb]))
    mix, height = float(((sm-se)*fe).sum()), float((sm*(fm-fe)).sum())
    print(f"\nt {t:.0f} Myr: model far land {np.mean([r[1] for r in rows])/1e12:.1f} Mkm2, below 200 m {100*mf:.1f}% "
          f"(per seed {' '.join(f'{100*r[2]:.1f}' for r in rows)}); gap to Earth {100*(mf-ef):+.1f} points = "
          f"mix {100*mix:+.1f} + height {100*height:+.1f} (sum of bins {100*((sm*fm).sum()-(se*fe).sum()):+.1f})")
    table(mb, 'model')
    hb = sm*(fm-fe)
    print('  height part by bin: ' + ' '.join(f"{n} {100*h:+.1f}" for n, h in zip(NAMES, hb)))
    print('  mean height above sea (m), model (seed sd) / Earth, and the terms model / Earth / gap:')
    for b, n in enumerate(NAMES):
        r, e = mb[b], eb[b]
        tg = '  '.join(f"{k} {r[k]:+.0f}/{e[k]:+.0f}/{r[k]-e[k]:+.0f}" for k in TERMS)
        print(f"    {n:>6}: z {r['z']:.0f} ({sd[b]['z']:.0f}) / {e['z']:.0f}  gap {r['z']-e['z']:+.0f} = {tg}  "
              f"[model dyn {r['dyn']:+.0f}, sea {r['sea']:+.0f}]")
