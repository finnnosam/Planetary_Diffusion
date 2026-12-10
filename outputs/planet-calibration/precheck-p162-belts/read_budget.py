"""Pass 162: read the belt budgets (belt_budget.py output) by the rule in rule.md.
  python read_budget.py > budget.txt"""
import sys, glob
import numpy as np
from pathlib import Path

HERE = Path('outputs/planet-calibration/precheck-p162-belts')
ARMS = ('default', 'D', 'local')
SEEDS = (1001, 1002, 1003, 1004, 1005, 1006)
STAGES = ('rift', 'flow', 'margin', 'volcanic', 'foundering', 'erosion', 'sed2crust', 'collision')
TRANSFER = ('return', 'events', 'read')
TERMS = STAGES+('transfer',)
REMOVERS = ('flow', 'erosion', 'foundering')
HI = {50: 0, 55: 1, 60: 2, 65: 3, 70: 4}
ZB = np.array([-np.inf, 1e3, 2e3, 3e3, 4e3, np.inf])
ZN = ('< 1 km', '1-2 km', '2-3 km', '3-4 km', '>= 4 km')


def load(arm, s):
    f = HERE/f'{arm}-{s}.npz'
    return np.load(f, allow_pickle=False) if f.exists() else None


def window(z):
    """Window totals per term and threshold, km^3 per Myr (mean over the steps)."""
    n = z['t'].size
    out = {k: z[f'E_{k}'].sum(0)/n/1e15 for k in STAGES+TRANSFER}      # km^3/yr
    out['transfer'] = sum(out[k] for k in TRANSFER)
    out['E'] = z['E_read_E'].mean(0)/1e15                            # million km^3 (so E / rate is in Myr)
    out['dE'] = (z['E_end_E'][-1]-z['E_read_E'][0])/1e15            # million km^3, rasters at the end against the first read
    out['closure'] = (z['E_read_E'][-1]-z['E_read_E'][0])/1e9-sum(
        z[f'E_{k}'][:-1].sum(0) for k in STAGES+('return', 'events'))/1e9-z['E_read'][1:].sum(0)/1e9   # km^3
    for k in ('area55', 'area65', 'area70'):
        out[k] = z[k].mean()/1e12                                   # Mkm^2
    out['hidden'] = z['E_hidden'].mean(0)/1e15
    return out


def gross(w, h):
    i = HI[h]
    rem = {k: -w[k][i] for k in TERMS if w[k][i] < 0}
    dl = {k: w[k][i] for k in TERMS if w[k][i] > 0}
    return rem, dl


def rank(x):
    r = np.empty(len(x)); r[np.argsort(x)] = np.arange(len(x)); return r


def tracks(z, area):
    """Q3: belts linked step to step (nodes carried by their plate; the largest overlap links, a parent continues into
    its largest child only). Returns per track: steps, mean E55 (km^3), mean height (m), E55 change by stage on its
    nodes over its life (km^3)."""
    t = z['n_t']; node = z['n_node']; lab = z['n_label']; nxt = z['n_next_node']
    steps = np.unique(t)
    T = z['n_T'].astype(np.float64)
    a = area[node]
    contrib = {}
    for k in STAGES:                                  # sequential E55 change by stage, as the booking
        T1 = T+z[f'n_{k}']
        contrib[k] = a*(np.clip(T1-55e3, 0, None)-np.clip(T-55e3, 0, None))
        T = T1
    e55 = a*np.clip(z['n_T']-55e3, 0, None)
    tr_of = {}                                        # (step index, label) -> track id
    rows = {}
    ntr = 0
    prev = None
    for si, ts in enumerate(steps):
        m = t == ts
        labs = lab[m]
        if prev is not None:
            pm, plab = prev
            look = np.zeros(area.size, np.int64); look[node[m]] = labs
            child = look[nxt[pm]]
            ok = child > 0
            pairs, cnt = np.unique(np.stack([plab[ok], child[ok]]), axis=1, return_counts=True)
            parent = {}
            best_child = {}
            for (p_, c_), n_ in zip(pairs.T, cnt):
                if n_ > parent.get(c_, (0, 0))[1]:
                    parent[c_] = (p_, n_)
                if n_ > best_child.get(p_, (0, 0))[1]:
                    best_child[p_] = (c_, n_)
        for b in np.unique(labs):
            tid = None
            if prev is not None and b in parent:
                p_ = parent[b][0]
                if best_child[p_][0] == b:
                    tid = tr_of.get((si-1, p_))
            if tid is None:
                tid = ntr; ntr += 1
                rows[tid] = {'steps': 0, 'E': 0., 'zA': 0., 'A': 0., **{k: 0. for k in STAGES}}
            tr_of[(si, b)] = tid
            mb = m.copy(); mb[m] = labs == b
            r = rows[tid]
            r['steps'] += 1; r['E'] += e55[mb].sum()/1e15
            r['zA'] += (z['n_z'][mb]*a[mb]).sum(); r['A'] += a[mb].sum()
            for k in STAGES:
                r[k] += contrib[k][mb].sum()/1e15
        prev = (m, labs)
    out = []
    for r in rows.values():
        out.append({'steps': r['steps'], 'E': r['E']/r['steps'], 'z': r['zA']/max(r['A'], 1.),
                    **{k: r[k] for k in STAGES}})
    return out


def main():
    W = {arm: {s: window(z) for s in SEEDS if (z := load(arm, s)) is not None} for arm in ARMS}
    print('Pass 162: the thick belts\' budget, -60 ... 0 Myr (60 steps), development seeds\n')
    for arm in ARMS:
        for s in SEEDS:
            z = load(arm, s)
            if z is not None:
                lg = [str(x) for x in z['log']]
                print(f'{arm} {s}: ' + '; '.join(lg) + f"; closure E55 {W[arm][s]['closure'][1]:+.2e} km3")
    print()
    # Q1
    for h in (55, 65):
        i = HI[h]
        print(f'## Q1: E{h} budget by term (six-seed mean; E and dE million km^3, terms km^3/yr; share of gross removal in brackets)')
        print(f"{'term':<12}" + ''.join(f'{arm:>22}' for arm in ARMS))
        means = {arm: {k: np.mean([W[arm][s][k][i] for s in W[arm]]) for k in TERMS+TRANSFER+('E', 'dE')} for arm in ARMS if W[arm]}
        gr = {arm: sum(-v for k, v in means[arm].items() if k in TERMS and v < 0) for arm in means}
        for k in ('E',)+TERMS+TRANSFER+('dE',):
            row = f'{k:<12}'
            for arm in ARMS:
                if arm not in means:
                    row += f'{"":>22}'; continue
                v = means[arm][k]
                sh = f' ({-v/gr[arm]:.2f})' if k in TERMS and v < 0 else ''
                row += f'{v:>14.2f}{sh:>8}'
            print(row)
        print(f"{'gross rem.':<12}" + ''.join(f'{gr[arm]:>14.2f}{"":>8}' for arm in means))
        print()
    # rule 1 and 2(a,b)
    print('## Rule: shares of gross removal, default')
    for h in (55, 60, 65, 70):
        i = HI[h]
        per = []
        for s in W['default']:
            rem, _ = gross(W['default'][s], h)
            g = sum(rem.values())
            per.append({k: rem.get(k, 0.)/g if g > 0 else np.nan for k in TERMS})
        m = {k: np.mean([W['default'][s][k][i] for s in W['default']]) for k in TERMS}
        g = sum(-v for v in m.values() if v < 0)
        sh = {k: -m[k]/g for k in TERMS if m[k] < 0}
        top = max(REMOVERS, key=lambda k: sh.get(k, 0.))
        nseed = sum(max(REMOVERS, key=lambda k: p[k]) == top for p in per)
        print(f'E{h}: ' + ', '.join(f'{k} {v:.2f}' for k, v in sorted(sh.items(), key=lambda x: -x[1]))
              + f' | largest remover {top}, largest on {nseed} of {len(per)} seeds; per seed '
              + '; '.join(f'{s}: ' + ' '.join(f'{k[:4]} {p[k]:.2f}' for k in REMOVERS+('transfer',)) for s, p in zip(W['default'], per)))
    print()
    # Q2: rates by height on belt nodes (default, pooled)
    for arm in ARMS:
        zs = [load(arm, s) for s in SEEDS]
        zs = [z for z in zs if z is not None]
        if not zs:
            continue
        zz = np.concatenate([z['n_z'] for z in zs])
        TT = np.concatenate([z['n_T'] for z in zs])
        print(f'## Q2 ({arm}): belt nodes (T >= 55 km at the read), mean rate by surface height above the sea before erosion, m/Myr')
        print(f"{'height':<10}{'node-steps':>11}{'mean T km':>10}" + ''.join(f'{k:>12}' for k in REMOVERS+('margin', 'collision')))
        for b in range(5):
            m = (zz >= ZB[b]) & (zz < ZB[b+1])
            row = f'{ZN[b]:<10}{m.sum():>11}{TT[m].mean()/1e3 if m.any() else np.nan:>10.1f}'
            for k in REMOVERS+('margin', 'collision'):
                v = np.concatenate([z[f'n_{k}'] for z in zs])
                row += f'{v[m].mean() if m.any() else np.nan:>12.1f}'
            print(row)
        print()
    # Q3: belts through time
    from planet_grid.sphere_graph import CubeSphere
    area = CubeSphere(217).area.astype(np.float64)
    print('## Q3: linked belts living >= 10 steps (pooled over seeds); removal and delivery over their recorded life on their nodes')
    for arm in ARMS:
        tr = []
        for s in SEEDS:
            z = load(arm, s)
            if z is not None:
                tr += tracks(z, area)
        long = [r for r in tr if r['steps'] >= 10]
        if not long:
            continue
        tot = {k: sum(r[k] for r in long) for k in STAGES}
        rem = sum(-v for v in tot.values() if v < 0)
        dl = sum(v for v in tot.values() if v > 0)
        print(f'{arm}: {len(tr)} tracks, {len(long)} living >= 10 steps (median life {np.median([r["steps"] for r in long]):.0f}); '
              f'delivered {dl:.1f} million km3, removed {rem:.1f}; removal shares ' +
              ', '.join(f'{k} {-v/rem:.2f}' for k, v in sorted(tot.items(), key=lambda x: x[1]) if v < 0))
        zt = np.array([r['z'] for r in long]); Et = np.array([r['E']*r['steps'] for r in long])
        for k in ('erosion', 'flow', 'foundering', 'all'):
            rr = np.array([-(sum(r[q] for q in STAGES if r[q] < 0) if k == 'all' else r[k]) for r in long])/np.maximum(Et, 1e-9)
            rho = np.corrcoef(rank(zt), rank(rr))[0, 1] if len(long) > 2 else np.nan
            lo, hi = zt < np.median(zt), zt >= np.median(zt)
            print(f'   {k:<10} removal per unit E55 (1/Myr) against belt mean height: Spearman {rho:+.2f}; '
                  f'lower half (mean {zt[lo].mean():.0f} m) {np.median(rr[lo]):.4f}, upper half (mean {zt[hi].mean():.0f} m) {np.median(rr[hi]):.4f}')
    print()
    # Q4: arms against the default, paired
    print('## Q4: E65 window mean (million km^3) and each remover\'s time constant tau = E65 / removal rate (Myr), by seed')
    i = HI[65]
    for arm in ARMS:
        row = f'{arm:<8}'
        for s in SEEDS:
            if s not in W[arm]:
                row += '   (missing)'; continue
            w = W[arm][s]
            taus = ' '.join(f'{k[:4]} {w["E"][i]/-w[k][i]:.1f}' if w[k][i] < 0 else f'{k[:4]} -' for k in REMOVERS+('transfer',))
            row += f' | {s}: E65 {w["E"][i]:.2f}, {taus}'
        print(row)
    print()
    for arm in ('D', 'local'):
        if not W[arm]:
            continue
        common = [s for s in SEEDS if s in W[arm] and s in W['default']]
        dE = np.array([W[arm][s]['E'][i]-W['default'][s]['E'][i] for s in common])
        up, dn = (dE > 0).sum(), (dE < 0).sum()
        print(f'{arm} against default: E65 change by seed {np.round(dE, 2).tolist()} (higher on {up}, lower on {dn} of {len(common)})')
        for k in REMOVERS+('transfer',):
            ch = []
            for s in common:
                a_, d_ = W[arm][s], W['default'][s]
                ta = a_['E'][i]/-a_[k][i] if a_[k][i] < 0 else np.inf
                td = d_['E'][i]/-d_[k][i] if d_[k][i] < 0 else np.inf
                ch.append(ta/td if np.isfinite(ta) and np.isfinite(td) else np.nan)
            ch = np.array(ch)
            print(f'   tau {k}: arm / default by seed {np.round(ch, 2).tolist()}; longer on {(ch > 1).sum()}, shorter on {(ch < 1).sum()}')
        for k in ('margin', 'collision', 'volcanic'):
            ch = np.array([W[arm][s][k][i]-W['default'][s][k][i] for s in common])
            print(f'   delivery {k} (E65, km3/yr) arm - default by seed {np.round(ch, 2).tolist()}')
    print()
    print('## Reported: areas (Mkm^2, window mean), hidden pool E55 (million km^3)')
    for arm in ARMS:
        if W[arm]:
            print(f'{arm:<8}' + ' '.join(f"{s}: {W[arm][s]['area55']:.2f}/{W[arm][s]['area65']:.2f}/{W[arm][s]['area70']:.3f} hid {W[arm][s]['hidden'][1]:.2f};" for s in W[arm]))


if __name__ == '__main__':
    main()
