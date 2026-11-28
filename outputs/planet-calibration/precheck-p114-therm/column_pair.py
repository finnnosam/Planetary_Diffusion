"""Pass 114: pass 113's Stage 1 (column_split.py) for any two arms: the continents' datum level split by column term,
window -40 ... 0 Myr (saved snapshots), per-seed window mean, then paired arm - control over the seeds of
precheck-p82-stepback/common.SEEDS (PLANET_SEEDS when set, else 1001-1006). Run from the repo root:
  python outputs/planet-calibration/precheck-p114-therm/column_pair.py <control arm> <arm>"""
import sys
import numpy as np
sys.path.insert(0, 'outputs/planet-calibration/precheck-p82-stepback')
import common as C

TAGS = [f't{t:+07.1f}' for t in range(-40, 1, 5)]
TERMS = ['airy', 'dens', 'sedc', 'cterm', 'dyn', 'rest']


def read(arm, seed, tag):
    P = C.planet(seed, tag, arm)
    a, cont = P['a'], P['cont']
    out = {'sea': P['sea'], 'land': float(a[P['zd'] > P['sea']].sum()/a.sum())}
    for dn, m in (('D30', cont & (P['tot'] >= 30)), ('cont', cont)):
        w = a[m]
        out[dn] = {'z': C.wmean(P['zd'][m], w), 'under': float(w[P['zd'][m] < 0].sum()/w.sum()),
                   'area': float(w.sum()/a.sum()), **{t: C.wmean(P[t][m], w) for t in TERMS},
                   'L': C.wmean(np.nan_to_num(P['L'][m], nan=C.lt.LAMB_REF_KM), w)}
    return out


def main():
    arms = {'ctl': sys.argv[1], 'arm': sys.argv[2]}
    seeds = list(C.SEEDS)
    R = {k: {s: [read(v, s, t) for t in TAGS] for s in seeds} for k, v in arms.items()}
    print(f'control {arms["ctl"]}\narm     {arms["arm"]}\nseeds {seeds}; window -40 ... 0 Myr; paired arm - control (sd; seeds up)')

    def wm(k, s, key, dom):
        return float(np.mean([r[dom][key] if dom else r[key] for r in R[k][s]]))
    for dom in ('D30', 'cont'):
        print(f'\n  domain {dom}: control / arm / paired change')
        for key in ['area', 'under', 'z']+TERMS+['L']:
            c = np.array([wm('ctl', s, key, dom) for s in seeds]); x = np.array([wm('arm', s, key, dom) for s in seeds])
            d = x-c
            print(f'    {key:6s} {c.mean():10.3f} {x.mean():10.3f}  {d.mean():+9.3f} (sd {d.std(ddof=1):7.3f}; '
                  f'{int((d > 0).sum())} of {len(d)} up) | per seed ' + ' '.join(f'{v:+.3f}' for v in d))
    for key in ('sea', 'land'):
        c = np.array([wm('ctl', s, key, None) for s in seeds]); x = np.array([wm('arm', s, key, None) for s in seeds])
        d = x-c
        print(f'  {key}: control {c.mean():.4f} arm {x.mean():.4f} change {d.mean():+.4f} (sd {d.std(ddof=1):.4f}); per seed '
              + ' '.join(f'{v:+.4f}' for v in d))


if __name__ == '__main__':
    main()
