"""Pass 162: the thick belts' volume budget by term (journal 223, rule in rule.md).

Replays one seed of a sweep run (its stored parameters, plus key=value overrides), checks it against its snapshot at the
window start (and at the end when there are no overrides), and books every stage of each step that changes crust
thickness over the window: the excess volume E_h = sum area * max(T - h, 0) for each h in H, and per belt node
(connected T >= 55 km continental nodes at the step's read) its stage changes, owner and surface before erosion.

  python belt_budget.py <ref seed dir> <out.npz> [--from -60] [key=value ...]
"""
import sys, glob, json, time
sys.path[:0] = glob.glob('packages/*/src')
import numpy as np
from pathlib import Path
from planet_grid.sphere_graph import CubeSphere
import planet_tectonics.sim as simmod
from planet_tectonics import crust_flow
from planet_tectonics.sim import PlateSim

H = np.array([50e3, 55e3, 60e3, 65e3, 70e3])
BELT = 55e3
STAGES = ('rift', 'flow', 'margin', 'volcanic', 'foundering', 'erosion', 'sed2crust', 'collision')


def parse(v):
    if v in ('True', 'False'):
        return v == 'True'
    try:
        return float(v)
    except ValueError:
        return v


def excess(T, a):
    return (np.clip(T[:, None]-H, 0, None)*a[:, None]).sum(0)


def plate_excess(sim, a):
    tot, hid = np.zeros(H.size), np.zeros(H.size)
    for pl in sim.plates:
        m = pl.mask
        e = np.clip(pl.thick[m].astype(np.float64)[:, None]-H, 0, None)*a[m][:, None]
        tot += e.sum(0)
        hid += e[pl.under[m] > 0].sum(0)
    return tot, hid


def components(sel, nbr):
    """Connected components of the boolean node set sel (node neighbours); labels 1..k, 0 outside."""
    idx = np.flatnonzero(sel)
    lab = np.full(sel.size, -1, np.int64)
    lab[idx] = idx
    nb = nbr[idx]
    ok = nb >= 0
    nbs = np.where(ok, nb, 0)
    while True:
        cand = np.where(ok & sel[nbs], lab[nbs], np.iinfo(np.int64).max).min(1)
        new = np.minimum(lab[idx], cand)
        new = np.minimum(new, lab[new])               # pointer jump
        if np.array_equal(new, lab[idx]):
            break
        lab[idx] = new
    out = np.zeros(sel.size, np.int32)
    if idx.size:
        _, inv = np.unique(lab[idx], return_inverse=True)
        out[idx] = inv+1
    return out


def main():
    sd = Path(sys.argv[1]); out = Path(sys.argv[2])
    args = sys.argv[3:]
    t_from = -60.
    if '--from' in args:
        i = args.index('--from'); t_from = float(args[i+1]); del args[i:i+2]
    over = {k: parse(v) for k, v in (kv.split('=', 1) for kv in args)}
    st = json.loads((sd/'stats.json').read_text())
    params = {k: (int(v) if k == 'threads' else v) for k, v in st['params'].items()}
    params.update(over)
    n = int(st['n'])
    g = CubeSphere(n)
    a = g.area.astype(np.float64)
    seed = int(sd.name[4:])
    t0 = time.time()
    sim = PlateSim(g, seed=seed, t0=-st['years'], params=params)
    while sim.t < t_from-1e-6:
        sim.step()
    log = []

    def check(tc):
        f = sd/'snapshots'/f't{tc:+07.1f}.npz'
        if over or not f.exists():
            log.append(f'check t {tc}: no reference ({"overrides" if over else "no snapshot"})')
            return
        z = np.load(f); s = sim.state()
        for k in ('crust_thickness_m', 'elevation_m'):
            log.append(f"check t {tc} {k}: {'IDENTICAL' if np.array_equal(s[k], z[k]) else 'DIFFERENT'}")
        print(log[-2], log[-1], flush=True)

    check(sim.t)
    rec = {}
    orig = {'world_from': sim._world_from, 'rift': sim._rift, 'sub': sim._subduction_thickening,
            'erode': sim._erode, 'conv': sim._sediment_basins_to_continent, 'update': sim._update_rasters,
            'flow': crust_flow.flow, 'ecl': simmod.eclogite_loss,
            'vol': sim.mantle.volcanic if sim.mantle is not None else None}

    def world_from(idx, claimed, record=True):
        r = orig['world_from'](idx, claimed, record)
        if record:
            rec['R'] = sim.world['thick'].copy()
            rec['cont'] = sim.world['cont'].copy()
            rec['owner'] = sim.owner.copy()
        return r

    def rift():
        t0_ = sim.world['thick'].copy()
        r = orig['rift']()                                 # fills opened gaps in place, returns the neighbours' thinning
        rec['rift'] = (sim.world['thick']-t0_)+np.asarray(r, np.float64); return r

    def flow(s, th, dt):
        th0 = th.copy(); r = orig["flow"](s, th, dt); rec["flow"] = r-th0; return r

    def sub():
        r = orig['sub'](); rec['margin'] = r.copy(); return r

    def vol(t, dt):
        r = orig['vol'](t, dt); rec['volcanic'] = np.asarray(r, np.float64).copy(); return r

    def ecl(th, cont, thick_m, tau, dt):
        r = orig['ecl'](th, cont, thick_m, tau, dt); rec['foundering'] = r.copy(); return r

    def erode(th):
        r = orig['erode'](th); rec['erosion'] = r[0].copy(); rec['z'] = sim.z_last.copy(); return r

    def conv():
        r = orig['conv'](); rec['sed2crust'] = np.asarray(r[0], np.float64).copy(); return r

    def update(dthick, idx, dsed=None, drock=None):
        tec0 = sim.tectonic.copy()
        rec['W'] = sim.world['thick'].copy()
        r = orig['update'](dthick, idx, dsed, drock)
        rec['collision'] = sim.tectonic-tec0
        rec['A'] = plate_excess(sim, a)[0]
        return r

    sim._world_from, sim._rift, sim._subduction_thickening = world_from, rift, sub
    sim._erode, sim._sediment_basins_to_continent, sim._update_rasters = erode, conv, update
    if sim.mantle is not None:
        sim.mantle.volcanic = vol
    crust_flow.flow = flow
    simmod.eclogite_loss = ecl

    steps = []          # per step: dict of globals
    nodes = []          # per step: belt-node arrays
    Bprev = plate_excess(sim, a)[0]                # the plate rasters before the window's first read
    capture_max = 0.
    while sim.t < -1e-6:
        rec.clear()
        Q0 = {pl.id: pl.Q.copy() for pl in sim.plates}
        sim.step()
        Q1 = {pl.id: pl.Q.copy() for pl in sim.plates}
        B, Bhid = plate_excess(sim, a)
        T = rec['R'].copy()
        E = {'read_E': excess(T, a)}
        E['read'] = E['read_E']-Bprev                   # this step's read against the rasters the last step left
        d = {}
        for k in STAGES:
            dk = rec.get(k)
            if dk is None:
                dk = np.zeros(g.size)
            d[k] = dk
            e0 = excess(T, a)
            T = T+dk
            E[k] = excess(T, a)-e0
            if k == 'sed2crust':
                dif = np.abs(T-rec['W'])
                capture_max = max(capture_max, float(dif.max()))
                if dif.max() > 1. and 'DEBUG' in __import__('os').environ:
                    j = int(np.argmax(dif))
                    print('capture', sim.t, j, T[j]-rec['W'][j], {s: float(rec[s][j]) for s in STAGES if s in rec},
                          'R', rec['R'][j], 'W', rec['W'][j], 'n>1', int((dif > 1).sum()), 'cont', rec['cont'][j], flush=True)
        E['end_E'] = B
        E['return'] = rec['A']-excess(T, a)
        E['events'] = B-rec['A']
        E['hidden'] = Bhid
        E['t'] = sim.t
        E['area55'] = float(a[rec['R'] >= 55e3].sum()); E['area65'] = float(a[rec['R'] >= 65e3].sum())
        E['area70'] = float(a[rec['R'] >= 70e3].sum())
        steps.append(E)
        Bprev = B
        # belts at this step's read
        lab = components(rec['cont'] & (rec['R'] >= BELT), g.nbr)
        bn = np.flatnonzero(lab > 0)
        nodes.append({'t': np.full(bn.size, sim.t), 'node': bn, 'label': lab[bn], 'owner': rec['owner'][bn],
                      'T': rec['R'][bn], 'z': rec['z'][bn] if 'z' in rec else np.full(bn.size, np.nan),
                      **{k: d[k][bn] for k in STAGES}})
        # where each belt node is one step on (carried by its owner's rotation; a plate gone keeps the position)
        x = g.xyz[bn]
        xn = x.copy()
        for pid in np.unique(rec['owner'][bn]):
            m = rec['owner'][bn] == pid
            if pid in Q0 and pid in Q1:
                xn[m] = (x[m]@Q0[pid])@Q1[pid].T          # plate frame q = Q0^T x; world Q1 q
        nodes[-1]['next_node'] = simmod.fields.nearest_nodes(g, xn)
        if len(steps) % 10 == 0:
            print(f't {sim.t:.0f}: E55 {E["read_E"][1]/1e9:.0f} km3, belts {lab.max()}, capture {capture_max:.2e} m, '
                  f'{time.time()-t0:.0f} s', flush=True)
    check(sim.t)
    log.append(f'capture max |stage sum - world| {capture_max:.3e} m')
    keys = ['read_E', 'end_E', 'read', 'return', 'events', 'hidden', *STAGES]
    np.savez_compressed(out, H=H, t=np.array([s['t'] for s in steps]),
                        **{f'E_{k}': np.array([s[k] for s in steps]) for k in keys},
                        **{k: np.array([s[k] for s in steps]) for k in ('area55', 'area65', 'area70')},
                        **{f'n_{k}': np.concatenate([nd[k] for nd in nodes]) for k in nodes[0]},
                        log=np.array(log), params=json.dumps(params))
    print('\n'.join(log), flush=True)
    print('saved', out, f'{time.time()-t0:.0f} s', flush=True)


if __name__ == '__main__':
    main()
