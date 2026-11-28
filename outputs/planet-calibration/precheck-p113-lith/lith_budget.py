"""Pass 113 (rule.md, Stage 2): the continental lithosphere's thickness L budgeted by process on plate parcels.

A replay of one sweep trajectory (n = 217, 250 Myr, threads 2, NUMBA_NUM_THREADS 2, state() after every step, as the
sweep runs). The observer wraps methods and copies arrays; it changes no value (checked: the 0 Myr elevation and
lithosphere age against the sweep's snapshot).

Per step, on parcels (plate id + raster node; a split's new plate keeps its parent's parcels) live and continental
before and after the step, the change in L splits into cooling (the clock), the write-back's mixing (the gathered world
value against the parcel's own), each sub-step's change of the writing world node's value in step order, and 'other'
(a change the chain does not explain). Selection is the change in the plates' continental mean L the parcels do not
carry. Contributions are area-weighted over the plates' live continent after the step (km of mean L).

  .venv\\Scripts\\python.exe -B outputs\\planet-calibration\\precheck-p113-lith\\lith_budget.py --seed 1001 --arm C
"""
import argparse
import json
import os
from pathlib import Path

os.environ.setdefault('NUMBA_NUM_THREADS', '2')
import numpy as np

from planet_grid.sphere_graph import CubeSphere
from planet_tectonics import composition as comp
from planet_tectonics import lithosphere as lt
from planet_tectonics.plates import PlateSim

HERE = Path(__file__).resolve().parent
ARMS = {'A': {'remap_rule': 'nearest', 'rift_area': 'world'}, 'C': {'remap_rule': 'overlap', 'rift_area': 'plates'}}
SWEEP = {'A': 'outputs/planet-calibration/sweep-20261127-192554/remap_rule-nearest_rift_area-world',
         'C': 'outputs/planet-calibration/sweep-20261127-192554/remap_rule-overlap_rift_area-plates'}
# the chain of world values, in step order (capture points); the stage between two points is named by the later one
POINTS = ['G', 'rift_new', 'rift_stretch', 'backarc_stretch', 'belt_thicken', 'found_arc', 'floor_conv',
          'coll_thicken', 'belt_reset']
CAUSES = ['cooling', 'mixing', 'rift_new', 'rift_stretch', 'backarc_stretch', 'belt_thicken', 'found_arc_found',
          'found_arc_arc', 'floor_conv', 'coll_thicken', 'belt_reset', 'other', 'selection']


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--seed', type=int, default=1001)
    ap.add_argument('--arm', choices=list(ARMS), default='C')
    ap.add_argument('--years', type=float, default=250.)   # steps run from -250 Myr (fewer: a short check)
    ap.add_argument('--out', type=Path, default=HERE/'runs')
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    g = CubeSphere(217)
    a = g.area
    sim = PlateSim(g, seed=args.seed, t0=-250., params={'threads': 2.0, **ARMS[args.arm]})
    p = sim.p
    REF = lt.frame(p)[0]

    def Lof(therm, t):
        therm = np.asarray(therm, np.float64)
        return np.where(np.isfinite(therm), lt.thickness_km(np.nan_to_num(t-therm), p), REF)

    cap = {}

    def snap(key):
        if key not in cap:
            cap[key] = sim.world['therm'].copy()

    def wrap(obj, name, before=None, after=None):
        orig = getattr(obj, name)

        def f(*x, **k):
            if before:
                before()
            r = orig(*x, **k)
            if after:
                after()
            return r
        setattr(obj, name, f)

    wrap(sim, '_world_from', after=lambda: snap('G'))
    wrap(sim, '_rift', after=lambda: snap('rift_new'))
    wrap(sim, '_subduction_thickening', before=lambda: snap('rift_stretch'), after=lambda: snap('backarc_stretch'))
    if sim.mantle is not None:
        wrap(sim.mantle, 'volcanic', before=lambda: snap('belt_thicken'))

    def at_erode():
        snap('belt_thicken')
        snap('found_arc')
        cap['arc_mask'] = sim.new_continent.copy()
    wrap(sim, '_erode', before=at_erode)
    wrap(sim, '_sediment_basins_to_continent', after=lambda: snap('floor_conv'))
    orig_tt = comp.thickened_therm

    def tt(therm, thick, gain, t, pp):
        for k in ('rift_new', 'rift_stretch', 'backarc_stretch', 'belt_thicken', 'found_arc', 'floor_conv'):
            snap(k)
        r = orig_tt(therm, thick, gain, t, pp)
        cap['coll_thicken'] = r[0].copy()
        cap['thick_l'] = r[1].copy()
        return r
    comp.thickened_therm = tt
    orig_tr = sim._thermal_resets

    def tr(collided):
        r = orig_tr(collided)
        cap['reset'] = r.copy()
        return r
    sim._thermal_resets = tr
    orig_up = sim._update_rasters

    def up(dthick, idx, dsed=None, drock=None):
        r = orig_up(dthick, idx, dsed, drock)
        snap('coll_thicken')
        cap['belt_reset'] = sim.world['therm'].copy()
        tchg = sim.therm_changed | cap.get('reset', np.zeros(g.size, bool)) | cap.get('thick_l', np.zeros(g.size, bool))
        writers = {}
        for k, pl in enumerate(sim.plates):
            ws = np.flatnonzero((sim.owner_slot == k) & ~sim.new_crust)
            js = idx[k, ws]
            sel = tchg[ws]
            wr = np.full(g.size, -1, np.int64)
            wr[js[sel]] = ws[sel]                       # the same last-write order as the write-back
            writers[pl.id] = wr
        cap['writers'] = writers
        return r
    sim._update_rasters = up

    def plate_state():
        return {pl.id: ((pl.mask & pl.cont).copy(), pl.therm.astype(np.float64).copy()) for pl in sim.plates}

    def plate_mean(t):
        num = den = 0.
        for pl in sim.plates:
            m = pl.mask & pl.cont
            num += float((a[m]*Lof(pl.therm[m], t)).sum()); den += float(a[m].sum())
        return num/den, den

    def world_mean(t):
        w = sim.world
        m = w['cont']
        return float((a[m]*Lof(w['therm'][m], t)).sum()/a[m].sum())

    sim.state()
    cum = {c: 0. for c in CAUSES}
    rows = []
    mix_mismatch = 0
    M0, _ = plate_mean(sim.t)
    Mstart = M0
    steps = int(round(args.years/p['dt_myr']))
    for s in range(steps):
        t0 = sim.t
        B = plate_state()
        ev0 = len(sim.events)
        cap.clear()
        sim.step()
        st = sim.state()
        t1 = sim.t
        parent = {e['new_plate']: e['plate'] for e in sim.events[ev0:] if 'new_plate' in e}
        M1, A1 = plate_mean(t1)
        chain = [cap.get(k) for k in POINTS]
        for i in range(1, len(chain)):                  # a capture point not reached this step carries the last
            if chain[i] is None:
                chain[i] = chain[i-1]
        arcm = cap.get('arc_mask', np.zeros(g.size, bool))
        step_c = {c: 0. for c in CAUSES}
        for pl in sim.plates:
            src = pl.id if pl.id in B else parent.get(pl.id)
            while src is not None and src not in B:        # a chain of splits in one step
                src = parent.get(src)
            if src is None:
                continue
            m0, th0 = B[src]
            P = np.flatnonzero(m0 & pl.mask & pl.cont)
            if not P.size:
                continue
            ap_ = a[P]
            L00 = Lof(th0[P], t0)
            L01 = Lof(th0[P], t1)
            L11 = Lof(pl.therm[P], t1)
            step_c['cooling'] += float((ap_*(L01-L00)).sum())
            wr = cap['writers'].get(src)
            wP = wr[P] if wr is not None else np.full(P.size, -1)
            hit = wP >= 0
            expl = np.zeros(P.size)
            if hit.any():
                i = wP[hit]
                Lc = [Lof(c[i], t1) for c in chain]
                if args.arm == 'A':
                    mix_mismatch += int(np.count_nonzero(np.abs(Lc[0]-L01[hit]) > 1e-9))
                aa = ap_[hit]
                step_c['mixing'] += float((aa*(Lc[0]-L01[hit])).sum())
                for k in range(1, len(POINTS)):
                    d = aa*(Lc[k]-Lc[k-1])
                    if POINTS[k] == 'found_arc':
                        am = arcm[i]
                        step_c['found_arc_arc'] += float(d[am].sum()); step_c['found_arc_found'] += float(d[~am].sum())
                    else:
                        step_c[POINTS[k]] += float(d.sum())
                expl[hit] = Lc[-1]-L01[hit]
            step_c['other'] += float((ap_*(L11-L01-expl)).sum())
        for c in CAUSES[:-1]:
            step_c[c] /= A1
        step_c['selection'] = (M1-M0)-sum(step_c[c] for c in CAUSES[:-1])
        for c in CAUSES:
            cum[c] += step_c[c]
        M0 = M1
        if round(t1) % 10 == 0:
            Wm = world_mean(t1)
            cm = st['continental']
            row = {'t': t1, 'plates_mean_L_km': M1, 'world_mean_L_km': Wm, 'display_km': Wm-M1,
                   'plates_cont_area_mkm2': A1/1e12, 'world_cont_area_mkm2': float(a[cm].sum())/1e12,
                   **{f'cum_{c}': cum[c] for c in CAUSES}}
            rows.append(row)
            print(f"{args.arm} {args.seed} t={t1:6.0f} plates L {M1:7.2f} world {Wm:7.2f} | " +
                  ' '.join(f'{c} {cum[c]:+.2f}' for c in CAUSES if abs(cum[c]) > 5e-3), flush=True)
    ref = Path(SWEEP[args.arm])/f'seed{args.seed}'/'snapshots'/f't{sim.t:+07.1f}.npz'
    ident = None
    if ref.exists():
        z = np.load(ref)
        e_ok = np.array_equal(z['elevation_m'], st['elevation_m'])
        l_ok = np.array_equal(z['lithosphere_age_myr'], st['lithosphere_age_myr'], equal_nan=True)
        ident = {'elevation_m': bool(e_ok), 'lithosphere_age_myr': bool(l_ok)}
    out = {'seed': args.seed, 'arm': args.arm, 'params': ARMS[args.arm], 'start_mean_L_km': Mstart,
           'end_mean_L_km': M0, 'cum': cum, 'rows': rows, 'identical_to_sweep': ident,
           'mixing_mismatch_nodes_A': mix_mismatch, 'k_m_per_km': lt.LAMB_K_M_PER_KM}
    (args.out/f'budget_{args.arm}_{args.seed}_{int(args.years)}.json').write_text(json.dumps(out, indent=1))
    print('identical to the sweep:', ident, '| A mixing mismatches:', mix_mismatch)
    print('cumulative (km of mean L):', {c: round(v, 3) for c, v in cum.items()},
          'sum', round(sum(cum.values()), 3), 'end - start', round(M0-Mstart, 3))


if __name__ == '__main__':
    main()
