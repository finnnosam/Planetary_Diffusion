"""Pass 156 (journal 215, questions 1-3): from a pickled state, step to the merge of plate `small` into `big` and the
step after, recording at one world node and over the small plate's territory: the two plates' columns before the
merge (the big plate's hidden crust there), the merge's booked volume changes against what moved, the world crust
and sediment through each step, and the foundering loss and lithosphere resets.
  python merge_step.py <state.pkl> <node> <steps> [key=value ...]"""
import sys, glob
sys.path[:0] = glob.glob('packages/*/src') + ['outputs/planet-calibration/precheck-p156-merge']
import numpy as np
from loadstate import load_state
import planet_tectonics.sim as S

sim = load_state(sys.argv[1]); i = int(sys.argv[2]); nsteps = int(sys.argv[3])
for kv in sys.argv[4:]:
    k, v = kv.split('='); print('set', k, sim.p.get(k), '->', v); sim.p[k] = v
g = sim.g; a = g.area
rec = {}
o_ecl = S.eclogite_loss


def ecl(th, cont, *args):
    out = o_ecl(th, cont, *args)
    rec['th_before_founder'] = th.copy(); rec['ecl'] = out.copy()
    return out


S.eclogite_loss = ecl
o_rift = type(sim)._rift


def rift(self):
    rec['world_from'] = {k: self.world[k].copy() for k in ('thick', 'sed', 'rock', 'therm', 'cont')}
    rec['owner_from'] = self.owner.copy()
    return o_rift(self)


type(sim)._rift = rift
o_merge = type(sim).merge


def merge(self, big, small):
    wb, ws = self._forward_nodes(big), self._forward_nodes(small)
    terr = self.owner == small.id                               # small's territory (world nodes)
    hid_big = big.mask & big.cont & terr[wb]                     # big's continental nodes under small's territory
    sm = small.mask & small.cont
    sm_own = sm & (self.owner[ws] == small.id)
    V = lambda pl, m, f: float((a*getattr(pl, f).astype(np.float64)*m).sum())/1e9
    print(f"  merge {small.id} into {big.id} at t {self.t:.0f}: small territory {terr.sum()} world nodes, "
          f"{g.area[terr].sum()/1e12:.2f} Mkm2")
    for f in ('thick', 'sed', 'rock'):
        print(f"    {f}: small continental {V(small, sm, f):.0f} km3 (of it over its own territory {V(small, sm_own, f):.0f}); "
              f"big's hidden under small's territory {V(big, hid_big, f):.0f} km3 on {hid_big.sum()} nodes")
    kb = np.flatnonzero(wb == i)
    js = np.flatnonzero(ws == i)
    for k in kb:
        print(f"    big node {k} at node {i}: mask {big.mask[k]} cont {big.cont[k]} thick {big.thick[k]/1e3:.1f} km "
              f"sed {big.sed[k]:.0f} rock {big.rock[k]:.0f} therm age {self.t-big.therm[k]:.0f}")
    for j in js:
        print(f"    small node {j} at node {i}: mask {small.mask[j]} cont {small.cont[j]} thick {small.thick[j]/1e3:.1f} km "
              f"sed {small.sed[j]:.0f} rock {small.rock[j]:.0f}")
    l0, s0 = self.ledger.get('merge', 0.), self.sed_ledger['merge']
    cv0, sv0 = self.continental_volume(), self.continental_sediment_volume()
    o_merge(self, big, small)
    print(f"    booked: crust {(self.ledger['merge']-l0)/1e9:+.1f} km3, sediment {(self.sed_ledger['merge']-s0)/1e9:+.1f} km3; "
          f"plates' continental crust {(self.continental_volume()-cv0)/1e9:+.1f}, sediment {(self.continental_sediment_volume()-sv0)/1e9:+.1f} km3")
    for k in kb:
        print(f"    after: big node {k}: thick {big.thick[k]/1e3:.1f} km sed {big.sed[k]:.0f} rock {big.rock[k]:.0f}")
    rec['terr'] = terr


type(sim).merge = merge
for n in range(nsteps):
    w = sim.world
    th0, sd0, rk0, tm0 = w['thick'][i], w['sed'][i], w['rock'][i], w['therm'][i]
    rec.clear()
    sim.step()
    w = sim.world; f = rec.get('world_from', {})
    e = sim.state()['elevation_m']
    print(f"t {sim.t:.0f}: node {i} plate {sim.owner[i]}: world crust {th0/1e3:.1f} -> read {f.get('thick', [np.nan]*g.size)[i]/1e3:.1f}"
          f" -> before founder {rec.get('th_before_founder', [np.nan]*g.size)[i]/1e3:.1f} -> end {w['thick'][i]/1e3:.1f} km "
          f"(founder {rec.get('ecl', np.zeros(g.size))[i]/1e3:+.1f}); sed {sd0:.0f} -> read {f.get('sed', [np.nan]*g.size)[i]:.0f} -> end {w['sed'][i]:.0f};"
          f" rock {rk0:.0f} -> {w['rock'][i]:.0f}; lith age {sim.t-1-tm0:.0f} -> {sim.t-w['therm'][i]:.0f}; elevation {e[i]:.0f} m (max {e.max():.0f})")
    if 'ecl' in rec:
        rs = rec['ecl'] < 0
        print(f"    foundering nodes {rs.sum()}; reset to age 0 now: {int((w['cont'] & (w['therm'] == sim.t)).sum())}; "
              f"largest loss {-rec['ecl'].min()/1e3:.1f} km; crust before founder max {rec['th_before_founder'][w['cont']].max()/1e3:.1f} km")
    if 'terr' in rec:
        R = rec['terr']
        print(f"    over small's territory: world crust read {np.median(f['thick'][R])/1e3:.1f} km median; sed read {np.median(f['sed'][R]):.0f} m")
