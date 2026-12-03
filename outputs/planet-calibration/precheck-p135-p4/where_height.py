r"""Pass 135 (journal 190 sec. 1 A): where the arm's extra land height sits. 0 Myr snapshots of pass 134's development
sweep; land nodes classed as belt (crystalline crust >= 45 km), margin (< 45 km within 300 km of a belt node),
interior (30-45 km beyond), thin (< 30 km beyond); each class's contribution to the land median's rise by swapping
its nodes between the arms (forward and reverse, mean of the two). Run from the repo root:

  .venv\Scripts\python.exe -B outputs\planet-calibration\precheck-p135-p4\where_height.py"""
import numpy as np

from planet_grid.sphere_graph import CubeSphere
from planet_landscape import graph_landscape as gl

SWEEP = 'outputs/planet-calibration/sweep-20261202-204309'
ARMS = ('thickening_local_isostasy-False', 'thickening_local_isostasy-True')
SEEDS = range(1001, 1007)
NAMES = ('belt', 'margin', 'interior', 'thin')


def wmed(x, w):
    o = np.argsort(x); c = np.cumsum(w[o]); c = (c-.5*w[o])/c[-1]
    return float(np.interp(.5, c, x[o]))


def load(g, arm, seed):
    d = np.load(f'{SWEEP}/{arm}/seed{seed}/snapshots/t+0000.0.npz')
    z = d['elevation_m'].astype(float); T = d['crust_thickness_m'].astype(float)
    land = z > 0; belt = T >= 45e3
    near = gl.distance_to(belt, g.nbr, g.dist, cutoff=4e5) <= 3e5
    cls = np.where(belt, 0, np.where(near, 1, np.where(T >= 30e3, 2, 3)))
    return z[land], cls[land], g.area[land]


def main():
    g = CubeSphere(217)
    rows = []
    for s in SEEDS:
        (zc, kc, ac), (za, ka, aa) = load(g, ARMS[0], s), load(g, ARMS[1], s)
        m0, m1 = wmed(zc, ac), wmed(za, aa)
        r = {'seed': s, 'm0': m0, 'm1': m1, 'c': [], 'share0': [], 'share1': [], 'med0': [], 'med1': []}
        for k in range(4):
            fz = np.r_[zc[kc != k], za[ka == k]]; fa = np.r_[ac[kc != k], aa[ka == k]]
            rz = np.r_[za[ka != k], zc[kc == k]]; ra = np.r_[aa[ka != k], ac[kc == k]]
            r['c'].append(.5*((wmed(fz, fa)-m0)+(m1-wmed(rz, ra))))
            r['share0'].append(ac[kc == k].sum()/ac.sum()); r['share1'].append(aa[ka == k].sum()/aa.sum())
            r['med0'].append(wmed(zc[kc == k], ac[kc == k]) if (kc == k).any() else np.nan)
            r['med1'].append(wmed(za[ka == k], aa[ka == k]) if (ka == k).any() else np.nan)
        rows.append(r)
        print(f"seed {s}: land median {m0:.0f} -> {m1:.0f} m ({m1-m0:+.0f}); contributions "
              + ', '.join(f'{n} {c:+.0f}' for n, c in zip(NAMES, r['c'])) + f"; residual {m1-m0-sum(r['c']):+.0f}"
              + ' | land share ' + ', '.join(f'{n} {a:.2f}->{b:.2f}' for n, a, b in zip(NAMES, r['share0'], r['share1']))
              + ' | median ' + ', '.join(f'{n} {a:.0f}->{b:.0f}' for n, a, b in zip(NAMES, r['med0'], r['med1'])))
    C = np.array([r['c'] for r in rows]); d = np.array([r['m1']-r['m0'] for r in rows])
    S0 = np.array([r['share0'] for r in rows]); S1 = np.array([r['share1'] for r in rows])
    M0 = np.array([r['med0'] for r in rows]); M1 = np.array([r['med1'] for r in rows])
    print(f'\nsix-seed mean: rise {d.mean():+.0f} m (sd {d.std():.0f}); contributions '
          + ', '.join(f'{n} {c:+.0f} (sd {s_:.0f})' for n, c, s_ in zip(NAMES, C.mean(0), C.std(0)))
          + f'; sum {C.sum(1).mean():+.0f}, residual {(d-C.sum(1)).mean():+.0f}')
    print('land share control -> arm: ' + ', '.join(f'{n} {a:.3f} -> {b:.3f}' for n, a, b in zip(NAMES, S0.mean(0), S1.mean(0))))
    print('class median height control -> arm: ' + ', '.join(f'{n} {a:.0f} -> {b:.0f} m' for n, a, b in
                                                             zip(NAMES, np.nanmean(M0, 0), np.nanmean(M1, 0))))
    tot = C.mean(0).sum(); bm = C.mean(0)[:2].sum()/tot; it = C.mean(0)[2:].sum()/tot
    call = 'kept belts' if bm >= 2/3 else ('interiors' if it >= 2/3 else 'both')
    print(f'belt + margin share {bm:.2f}; interior + thin share {it:.2f} -> A: "{call}"')


if __name__ == '__main__':
    main()
