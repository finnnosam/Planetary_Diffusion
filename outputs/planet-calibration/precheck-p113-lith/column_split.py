"""Pass 113 (rule.md, Stage 1): C - A's lower continental level split by column term, development seeds, window
-40 ... 0 Myr (the nine saved snapshots), per-seed window mean, then six-seed paired. Run from the repo root.

Terms (precheck-p82-stepback/common.py, the model's own column law): z on the datum = airy + dens + sedc + C + dyn +
rest; means over a domain add exactly. D30: continental, total crust + bulk sediment >= 30 km; 'cont': all
continental. Land counterfactual (reported): C's continental lithosphere term shifted by A - C of the area-mean term on
the continent (same seed, same snapshot), sea level re-solved for the same water volume over the fixed floor (no
re-loading)."""
import sys
import numpy as np
sys.path.insert(0, 'outputs/planet-calibration/precheck-p82-stepback')
import common as C

SW = 'outputs/planet-calibration/sweep-20261127-192554/'
ARMS = {'A': SW+'remap_rule-nearest_rift_area-world', 'C': SW+'remap_rule-overlap_rift_area-plates'}
TAGS = [f't{t:+07.1f}' for t in range(-40, 1, 5)]
TERMS = ['airy', 'dens', 'sedc', 'cterm', 'dyn', 'rest']
SEEDS = list(range(1001, 1007))


def sea_for_volume(z, a, V, lo, hi):
    for _ in range(80):
        m = .5*(lo+hi)
        if (a*np.maximum(m-z, 0.)).sum() < V:
            lo = m
        else:
            hi = m
    return .5*(lo+hi)


def read(arm, seed, tag):
    P = C.planet(seed, tag, ARMS[arm])
    a = P['a']; cont = P['cont']
    out = {'sea': P['sea'], 'land': float(a[P['zd'] > P['sea']].sum()/a.sum())}
    for dn, m in (('D30', cont & (P['tot'] >= 30)), ('cont', cont)):
        w = a[m]
        out[dn] = {'z': C.wmean(P['zd'][m], w), 'under': float(w[P['zd'][m] < 0].sum()/w.sum()), 'area': float(w.sum()/a.sum()),
                   **{t: C.wmean(P[t][m], w) for t in TERMS},
                   'L': C.wmean(np.nan_to_num(P['L'][m], nan=C.lt.LAMB_REF_KM), w)}
    return out, P


def main():
    R = {arm: {s: [] for s in SEEDS} for arm in ARMS}
    CF = {s: [] for s in SEEDS}
    for s in SEEDS:
        for tag in TAGS:
            ra, PA = read('A', s, tag)
            rc, PC = read('C', s, tag)
            R['A'][s].append(ra); R['C'][s].append(rc)
            a = PC['a']; cont = PC['cont']
            dC = ra['cont']['cterm']-rc['cont']['cterm']
            z = PC['zd']; sea = PC['sea']
            V = float((a*np.maximum(sea-z, 0.)).sum())
            z1 = np.where(cont, z+dC, z)
            s1 = sea_for_volume(z1, a, V, sea-3000., sea+3000.)
            land1 = float(a[z1 > s1].sum()/a.sum())
            under1 = cont & (PC['tot'] >= 30)
            CF[s].append({'land': land1, 'sea': s1, 'dC': dC,
                          'under': float(a[under1 & (z1 < 0)].sum()/a[under1].sum())})
        print('seed', s, 'read', flush=True)

    def wmean(arm, s, key, dom=None):
        v = [r[dom][key] if dom else r[key] for r in R[arm][s]]
        return float(np.mean(v))

    def paired(key, dom=None):
        d = np.array([wmean('C', s, key, dom)-wmean('A', s, key, dom) for s in SEEDS])
        return d.mean(), d.std(ddof=1), int((d < 0).sum()), d
    print('\nStage 1: window -40 ... 0 Myr, six development seeds, paired C - A (sd; seeds below zero)')
    for dom in ('D30', 'cont'):
        print(f'\n  domain {dom}: A / C / paired gap')
        for key in ['area', 'under', 'z']+TERMS+['L']:
            g, sd, neg, _ = paired(key, dom)
            A_ = np.mean([wmean('A', s, key, dom) for s in SEEDS]); C_ = np.mean([wmean('C', s, key, dom) for s in SEEDS])
            print(f'    {key:6s} {A_:10.3f} {C_:10.3f}  gap {g:+9.3f} (sd {sd:7.3f}, 2 sem {2*sd/np.sqrt(6):7.3f}; {neg} of 6 below zero)')
    for key in ('sea', 'land'):
        g, sd, neg, d = paired(key)
        print(f'  {key}: gap {g:+.4f} (sd {sd:.4f}); per seed ' + ' '.join(f'{x:+.4f}' for x in d))
    G, sdG, _, dG = paired('z', 'D30')
    Gc, sdc, _, dc = paired('cterm', 'D30')
    print(f'\n  RULE: G = {G:+.1f} m, G_C = {Gc:+.1f} m (2 sem {2*sdc/np.sqrt(6):.1f}); G_C / G = {Gc/G:.2f}')
    for t in TERMS:
        gt, sdt, _, _ = paired(t, 'D30')
        print(f'    share of G: {t:6s} {gt/G:+.2f}')
    print('\n  land counterfactual on C (lithosphere term shifted to A\'s continental mean, sea re-solved; approximate):')
    for s in SEEDS:
        lc = np.mean([r['land'] for r in R['C'][s]]); la = np.mean([r['land'] for r in R['A'][s]])
        l1 = np.mean([r['land'] for r in CF[s]]); dC = np.mean([r['dC'] for r in CF[s]])
        u1 = np.mean([r['under'] for r in CF[s]]); uc = np.mean([r['D30']['under'] for r in R['C'][s]]); ua = np.mean([r['D30']['under'] for r in R['A'][s]])
        print(f'    seed {s}: shift {dC:+6.1f} m | land A {100*la:.2f} C {100*lc:.2f} C shifted {100*l1:.2f} | D30 under the datum A {ua:.3f} C {uc:.3f} C shifted {u1:.3f}')
    dl = np.array([np.mean([r['land'] for r in CF[s]])-np.mean([r['land'] for r in R['C'][s]]) for s in SEEDS])
    du = np.array([np.mean([r['under'] for r in CF[s]])-np.mean([r['D30']['under'] for r in R['C'][s]]) for s in SEEDS])
    print(f'    mean land restored {100*dl.mean():+.2f} points (sd {100*dl.std(ddof=1):.2f}); D30 under the datum {du.mean():+.3f} (sd {du.std(ddof=1):.3f})')
    print('\n  by crust bin (D30 split), window mean, paired C - A of cterm and z (m), and C - A area share of the continent:')
    for lo, hi in ((20, 30), (30, 35), (35, 40), (40, 45), (45, 55), (55, 80)):
        dz, dc_, da = [], [], []
        for s in SEEDS:
            vals = {}
            for arm in ARMS:
                zz, cc, aa = [], [], []
                for tag in TAGS:
                    P = C.planet(s, tag, ARMS[arm]); m = P['cont'] & (P['tot'] >= lo) & (P['tot'] < hi); w = P['a'][m]
                    zz.append(C.wmean(P['zd'][m], w)); cc.append(C.wmean(P['cterm'][m], w)); aa.append(w.sum()/P['a'][P['cont']].sum())
                vals[arm] = (np.mean(zz), np.mean(cc), np.mean(aa))
            dz.append(vals['C'][0]-vals['A'][0]); dc_.append(vals['C'][1]-vals['A'][1]); da.append(vals['C'][2]-vals['A'][2])
        print(f'    {lo:2d}-{hi:2d} km: z {np.mean(dz):+6.0f} (sd {np.std(dz, ddof=1):4.0f}) | C term {np.mean(dc_):+6.0f} (sd {np.std(dc_, ddof=1):4.0f}) | share {np.mean(da):+.3f}')


if __name__ == '__main__':
    main()
