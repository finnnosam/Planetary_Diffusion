"""Pass 120 (rule.md): pass 118's observer with the subduction zone's rules split. The continental crust's thickness T booked by process on persistent plate parcels, read in the
land's low and middle elevation slices over the window. Run from the repo root:

  .venv\\Scripts\\python.exe -B outputs\\planet-calibration\\precheck-p120-subduction\\crust_budget_sub.py --seed 1001

A replay of one trajectory of today's default (bare PARAMS, threads 2, state() after every step, as the sweep runs).
The observer wraps methods and copies arrays; it changes no value (checked against the sweep's snapshots). Each
component of the world's thickness increment is passed through the return on its own (`_tent_return`, its ledger
entries restored), so a parcel's change at the return splits into components plus the remap's mixing ('return').
"""
import argparse
import json
import os
from pathlib import Path

os.environ.setdefault('NUMBA_NUM_THREADS', '2')
import numpy as np

from planet_grid import fields
from planet_grid.sphere_graph import CubeSphere
from planet_tectonics import crust_flow
from planet_tectonics import crust as crust_mod
from planet_tectonics import sim as sim_mod
from planet_tectonics.plates import PlateSim

HERE = Path(__file__).resolve().parent
SWEEP = Path('outputs/planet-calibration/sweep-20261128-125543/therm_read-nearest')
SUB = ['arc_cont', 'arc_ocean', 'forearc_erosion', 'floor_clamp', 'dock', 'shortening', 'backarc_ext']
COMPS = ['rift', 'flow'] + SUB + ['volcanic', 'foundering', 'erosion', 'sed_to_crust']
ACC = ['collision'] + COMPS + ['return', 'backarc_strip', 'stack', 'other']
KINDS = ['start', 'gap', 'arc', 'backarc', 'unrecorded']
SLICES = {'low': (.05, .15), 'mid': (.45, .55), 'high': (.85, .95)}
WINDOW = list(range(-40, 1, 5))


class Rec:
    def __init__(self, n):
        self.has = np.zeros(n, bool)
        self.Tor = np.zeros(n, np.float32)
        self.tor = np.zeros(n, np.float32)
        self.kind = np.zeros(n, np.int8)
        self.acc = np.zeros((len(ACC), n), np.float32)

    def copy_from(self, o, dst, src):
        self.has[dst] = o.has[src]; self.Tor[dst] = o.Tor[src]; self.tor[dst] = o.tor[src]
        self.kind[dst] = o.kind[src]; self.acc[:, dst] = o.acc[:, src]

    def start(self, idx, T, kind, t):
        self.has[idx] = True; self.Tor[idx] = T[idx]; self.tor[idx] = t; self.kind[idx] = KINDS.index(kind)
        self.acc[:, idx] = 0.


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--seed', type=int, default=1001)
    ap.add_argument('--years', type=float, default=250.)
    ap.add_argument('--out', type=Path, default=HERE/'runs')
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    g = CubeSphere(217)
    a = g.area
    n = g.size
    sim = PlateSim(g, seed=args.seed, t0=-250., params={'threads': 2.0})
    R = {}                                              # plate id -> Rec
    comp = {}
    chk = {'dthick_mismatch_max_m': 0., 'other_m3': 0., 'other_abs_m3': 0., 'return_abs_m3': 0.}
    ia = ACC.index

    def rec(pl):
        if pl.id not in R:
            R[pl.id] = Rec(n)
        return R[pl.id]

    def live(pl):
        return pl.mask & pl.cont

    # ---- world-step components
    def wrap_ret(obj, name, key, f=lambda r, x, k: r):
        orig = getattr(obj, name)

        def w(*x, **k):
            r = orig(*x, **k)
            comp[key] = np.array(np.broadcast_to(np.asarray(f(r, x, k), np.float64), (n,)))
            return r
        setattr(obj, name, w)
    wrap_ret(sim, '_rift', 'rift')
    sp = {}
    rates = {r: 0. for r in SUB}
    chk['sub_parts_mismatch_max_m'] = 0.
    o_tfc = crust_mod.trench_flux_consumed

    def tfc(A, near, d, ok, terms, *x):
        r = o_tfc(A, near, d, ok, terms, *x)
        names = ['arc_cont', 'arc_ocean', 'forearc_erosion']
        for nm, term in zip(names, terms):
            sp[nm] = np.asarray(o_tfc(A, near, d, ok, (term,), *x)[0], np.float64)
        sp['flux'] = np.asarray(r[0], np.float64)
        return r
    crust_mod.trench_flux_consumed = tfc
    for fname, key in (('spread_to_band', 'dock'), ('margin_shortening', 'shortening')):
        def mk(orig, key):
            def f(*x, **k):
                r = orig(*x, **k)
                sp[key] = np.asarray(r, np.float64)
                return r
            return f
        setattr(crust_mod, fname, mk(getattr(crust_mod, fname), key))
    o_bx = sim._backarc_extension

    def bx(*x, **k):
        r = o_bx(*x, **k)
        sp['backarc_ext'] = np.asarray(r, np.float64)
        return r
    sim._backarc_extension = bx
    o_st = sim._subduction_thickening

    def subth():
        sp.clear()
        tot = np.asarray(o_st(), np.float64)
        z = np.zeros(n)
        parts = {r: np.array(np.broadcast_to(sp.get(r, z), (n,))) for r in SUB if r != 'floor_clamp'}
        fl = sp.get('flux', z)
        parts['floor_clamp'] = tot-fl-parts['dock']-parts['shortening']-parts['backarc_ext']
        resid = sum(parts[r] for r in SUB)-tot
        chk['sub_parts_mismatch_max_m'] = max(chk['sub_parts_mismatch_max_m'], float(np.max(np.abs(resid))))
        flux_resid = parts['arc_cont']+parts['arc_ocean']+parts['forearc_erosion']-fl
        chk['flux_terms_mismatch_max_m'] = max(chk.get('flux_terms_mismatch_max_m', 0.), float(np.max(np.abs(flux_resid))))
        cw = sim.world['cont']
        for r in SUB:
            comp[r] = parts[r]
            rates[r] += float((parts[r]*a)[cw].sum())
        return tot
    sim._subduction_thickening = subth
    if sim.mantle is not None:
        wrap_ret(sim.mantle, 'volcanic', 'volcanic')
    wrap_ret(sim, '_erode', 'erosion', lambda r, x, k: r[0])
    wrap_ret(sim, '_sediment_basins_to_continent', 'sed_to_crust', lambda r, x, k: r[0])
    o_flow = crust_flow.flow

    def flow(s, th, dt):
        r = o_flow(s, th, dt)
        comp['flow'] = np.asarray(r, np.float64)-np.asarray(th, np.float64)
        return r
    crust_flow.flow = flow
    o_ecl = sim_mod.eclogite_loss

    def ecl(*x, **k):
        r = o_ecl(*x, **k)
        comp['foundering'] = np.array(np.broadcast_to(np.asarray(r, np.float64), (n,)))
        return r
    sim_mod.eclogite_loss = ecl

    # ---- the return
    ur = {}
    o_tr = sim._tent_return

    def tent_return(k, pl, wn, d, name, geometry):
        if name != 'thick' or 'S0' not in ur:
            return o_tr(k, pl, wn, d, name, geometry)
        ET = sim.erosion_totals
        saved = dict(ET)
        T0 = ur['S0'][pl.id][0]
        ur['coll'][pl.id] = pl.thick.astype(np.float64)-T0
        parts = {}
        for c in COMPS:
            if c in comp:
                parts[c] = o_tr(k, pl, wn, comp[c], name, geometry)
        ET.clear(); ET.update(saved)
        ur['parts'][pl.id] = parts
        return o_tr(k, pl, wn, d, name, geometry)
    sim._tent_return = tent_return
    o_ur = sim._update_rasters

    def update_rasters(dthick, idx, dsed=None, drock=None):
        tot = sum(comp.get(c, 0.) for c in COMPS)
        chk['dthick_mismatch_max_m'] = max(chk['dthick_mismatch_max_m'], float(np.max(np.abs(tot-dthick))))
        ur.clear()
        ur['S0'] = {pl.id: (pl.thick.astype(np.float64), live(pl).copy(), pl.mask.copy()) for pl in sim.plates}
        ur['coll'], ur['parts'] = {}, {}
        r = o_ur(dthick, idx, dsed, drock)
        for pl in sim.plates:
            if pl.id not in ur['S0']:
                continue
            T0, l0, m0 = ur['S0'][pl.id]
            l1 = live(pl)
            if not l1.any() and pl.id not in R:
                continue
            Rp = rec(pl)
            T1 = pl.thick.astype(np.float64)
            per = l0 & l1 & Rp.has
            booked = np.zeros(n)
            cl = ur['coll'].get(pl.id)
            if cl is not None:
                Rp.acc[ia('collision'), per] += cl[per]
                booked += cl
            for c, (J, inc) in ur['parts'].get(pl.id, {}).items():
                m = per[J]
                Rp.acc[ia(c), J[m]] += inc[m]
                booked[J] += inc
            ret = (T1-T0)-booked
            Rp.acc[ia('return'), per] += ret[per]
            chk['return_abs_m3'] += float((np.abs(ret[per])*a[per]).sum())
            new = l1 & ~per
            gap = new & ~m0
            arc = new & m0 & ~l0
            Rp.start(np.flatnonzero(gap), T1, 'gap', sim.t)
            Rp.start(np.flatnonzero(arc), T1, 'arc', sim.t)
            Rp.has[~l1] = False
        ur.clear()
        return r
    sim._update_rasters = update_rasters

    # ---- back-arc strips
    o_ba = sim._backarc_strips

    def backarc_strips():
        S = {pl.id: (pl.thick.astype(np.float64), live(pl).copy()) for pl in sim.plates}
        r = o_ba()
        for pl in sim.plates:
            if pl.id not in S:
                continue
            T0, l0 = S[pl.id]
            l1 = live(pl)
            if not l1.any() and pl.id not in R:
                continue
            Rp = rec(pl)
            per = l0 & l1 & Rp.has
            Rp.acc[ia('backarc_strip'), per] += (pl.thick.astype(np.float64)-T0)[per]
            Rp.start(np.flatnonzero(l1 & ~l0), pl.thick.astype(np.float64), 'backarc', sim.t)
        return r
    sim._backarc_strips = backarc_strips

    # ---- splits, merges, welds carry the parcels
    o_split = sim.split

    def split(pl, part_world, rel, kind):
        new = o_split(pl, part_world, rel, kind)
        if new is not None and pl.id in R:
            lab = np.flatnonzero(new.mask)
            rec(new).copy_from(R[pl.id], lab, lab)
            R[pl.id].has[lab] = False
        return new
    sim.split = split
    o_merge = sim.merge

    def merge(big, small):
        wk = sim._forward_nodes(big)
        take = sim.owner[wk] == small.id
        k = np.flatnonzero(take)
        j = fields.nearest_nodes(g, (g.xyz[k]@big.Q.T)@small.Q)
        ok = small.mask[j]
        k, j = k[ok], j[ok]
        free = ~big.mask[k]
        both = ~free & small.cont[j] & big.cont[k]
        sth = small.thick[j[both]].astype(np.float64)
        Rs = R.get(small.id)
        r = o_merge(big, small)
        if Rs is not None or big.id in R:
            Rb = rec(big)
            if Rs is not None:
                Rb.copy_from(Rs, k[free], j[free])
            else:
                Rb.has[k[free]] = False
            np.add.at(Rb.acc[ia('stack')], k[both], sth.astype(np.float32))
        R.pop(small.id, None)
        return r
    sim.merge = merge
    o_weld = sim._weld

    def weld(src, dst, ids):
        part = np.zeros(n, bool); part[ids] = True
        wd = sim._wn[dst.id]
        k = np.flatnonzero(part[wd])
        if k.size:
            j = fields.nearest_nodes(g, (g.xyz[k]@dst.Q.T)@src.Q)
            ok = src.mask[j]
            k1, j1 = k[ok], j[ok]
            free = ~dst.mask[k1]
            tk = free | ~dst.cont[k1]
            st = ~tk & src.cont[j1]
            kt, jt, ks, js = k1[tk], j1[tk], k1[st], j1[st]
            sth = src.thick[js].astype(np.float64)
        r = o_weld(src, dst, ids)
        if k.size and (src.id in R or dst.id in R):
            Rd = rec(dst)
            if src.id in R:
                Rd.copy_from(R[src.id], kt, jt)
            else:
                Rd.has[kt] = False
            np.add.at(Rd.acc[ia('stack')], ks, sth.astype(np.float32))
        return r
    sim._weld = weld

    # ---- start and step loop
    sim.state()
    Tref = None
    for pl in sim.plates:
        l = live(pl)
        if l.any():
            rec(pl).start(np.flatnonzero(l), pl.thick.astype(np.float64), 'start', sim.t)
    num = sum(float((pl.thick[live(pl)]*a[live(pl)]).sum()) for pl in sim.plates)
    den = sum(float(a[live(pl)].sum()) for pl in sim.plates)
    Tref = num/den
    reads = {}
    ident = {}
    steps = int(round(args.years/sim.p['dt_myr']))
    for s in range(steps):
        comp.clear()
        sim.step()
        st = sim.state()
        # closure: whatever no hook saw, per parcel; new parcels nobody booked
        alive = set()
        for pl in sim.plates:
            alive.add(pl.id)
            l = live(pl)
            if pl.id not in R and not l.any():
                continue
            Rp = rec(pl)
            Rp.has &= l
            un = np.flatnonzero(l & ~Rp.has)
            Rp.start(un, pl.thick.astype(np.float64), 'unrecorded', sim.t)
            h = Rp.has
            res = pl.thick[h].astype(np.float64)-(Rp.Tor[h].astype(np.float64)+Rp.acc[:, h].astype(np.float64).sum(0))
            Rp.acc[ia('other'), h] += res.astype(np.float32)
            chk['other_m3'] += float((res*a[h]).sum()); chk['other_abs_m3'] += float((np.abs(res)*a[h]).sum())
        for pid in list(R):
            if pid not in alive:
                R.pop(pid)
        t = int(round(sim.t))
        if t % 10 == 0 and t not in WINDOW:
            ref = SWEEP/f'seed{args.seed}'/'snapshots'/f't{sim.t:+07.1f}.npz'
            if ref.exists():
                ident[t] = bool(np.array_equal(np.load(ref)['elevation_m'], st['elevation_m']))
        if t in WINDOW:
            reads[t] = read(sim, st, R, Tref, g)
            ref = SWEEP/f'seed{args.seed}'/'snapshots'/f't{sim.t:+07.1f}.npz'
            if ref.exists():
                ident[t] = bool(np.array_equal(np.load(ref)['elevation_m'], st['elevation_m']))
            print(f'{args.seed} t={t} identical {ident.get(t)} | low/mid T {reads[t]["low"]["T"]/1e3:.1f}/'
                  f'{reads[t]["mid"]["T"]/1e3:.1f} km | {json.dumps({k: round(v, 3) for k, v in chk.items()})}', flush=True)
        elif t % 10 == 0:
            print(f'{args.seed} t={t} identical {ident.get(t)} plates {len(sim.plates)} recs {len(R)} | {json.dumps({k: round(v, 3) for k, v in chk.items()})}', flush=True)
    out = {'rates_cont_m3': rates, 'seed': args.seed, 'Tref_m': Tref, 'identical_to_sweep': ident, 'check': chk, 'reads': reads,
           'ACC': ACC, 'KINDS': KINDS}
    (args.out/f'crust_{args.seed}_{int(args.years)}.json').write_text(json.dumps(out, indent=1))
    print('done', args.seed, 'identical:', ident)


def read(sim, st, R, Tref, g):
    """World land slices by elevation rank; each world node reads the mean of the owning plate's parcels mapped to it."""
    a = g.area
    n = g.size
    names = ['T', 'Tor_dev'] + [f'origin_{k}' for k in KINDS] + ACC + [f'share_{k}' for k in KINDS] + ['tor_new']
    S = {k: np.zeros(n) for k in names}
    W = np.zeros(n)
    Wnew = np.zeros(n)
    for pl in sim.plates:
        Rp = R.get(pl.id)
        if Rp is None:
            continue
        wn = sim._forward_nodes(pl)
        sel = np.flatnonzero(Rp.has & pl.mask & pl.cont & (sim.owner[wn] == pl.id))
        if not sel.size:
            continue
        i = wn[sel]; w = a[sel]
        np.add.at(W, i, w)
        np.add.at(S['T'], i, w*pl.thick[sel])
        dev = Rp.Tor[sel].astype(np.float64)-Tref
        np.add.at(S['Tor_dev'], i, w*dev)
        for q, kname in enumerate(KINDS):
            m = Rp.kind[sel] == q
            np.add.at(S[f'origin_{kname}'], i, w*dev*m)
            np.add.at(S[f'share_{kname}'], i, w*m)
        for q, c in enumerate(ACC):
            np.add.at(S[c], i, w*Rp.acc[q, sel])
        nw = Rp.kind[sel] != 0
        np.add.at(S['tor_new'], i, w*nw*Rp.tor[sel]); np.add.at(Wnew, i, w*nw)
    ok = W > 0
    V = {k: np.where(ok, S[k]/np.where(ok, W, 1.), np.nan) for k in names}
    V['tor_new'] = np.where(Wnew > 0, S['tor_new']/np.where(Wnew > 0, Wnew, 1.), np.nan)
    z = st['elevation_m'].astype(np.float64)
    cont = st['continental'].astype(bool)
    Tw = st['crust_thickness_m'].astype(np.float64)
    land = (z > 0) & cont
    out = {}

    def wq(x, w, q):
        o = np.argsort(x); c = np.cumsum(w[o]); c = (c-.5*w[o])/c[-1]
        return np.interp(q, c, x[o])
    for sname, (q0, q1) in SLICES.items():
        lo, hi = wq(z[land], a[land], [q0, q1])
        m = land & (z >= lo) & (z <= hi)
        mo = m & ok
        r = {'coverage': float(a[mo].sum()/a[m].sum()), 'T_world': float((Tw[m]*a[m]).sum()/a[m].sum())}
        for k in names:
            mk = mo & np.isfinite(V[k])
            r[k] = float((V[k][mk]*a[mk]).sum()/max(a[mk].sum(), 1.))
        out[sname] = r
    for cname, (t0, t1) in (('thin_lt30', (0, 30e3)), ('normal_35_45', (35e3, 45e3))):
        m = land & ok & (Tw >= t0) & (Tw < t1)
        out[cname] = {k: float((V[k][m & np.isfinite(V[k])]*a[m & np.isfinite(V[k])]).sum()/max(a[m & np.isfinite(V[k])].sum(), 1.))
                      for k in names}
        out[cname]['area_share_of_land'] = float(a[m].sum()/a[land].sum())
    return out


if __name__ == '__main__':
    main()
