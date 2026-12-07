"""Pass 156 (journal 215, question 1): split one merge's crust and sediment volume change into its parts. From a
pickled state, steps until the first merge, then replays merge()'s weld with counts: small nodes read by no big node,
read once, read more than once (each read copies or stacks the whole column), the seam fill's copies, and the hidden
carry; compares their sum with the plates' volume change.
  python merge_parts.py <state.pkl> <max steps>"""
import sys, glob
sys.path[:0] = glob.glob('packages/*/src') + ['outputs/planet-calibration/precheck-p156-merge']
import numpy as np
from loadstate import load_state
from planet_grid import fields

sim = load_state(sys.argv[1]); nmax = int(sys.argv[2])
g = sim.g; a = g.area
Cls = type(sim)
o_merge, o_carry = Cls.merge, Cls._carry_hidden
done = []


def V(pl, f, m=None):
    m = pl.mask & pl.cont if m is None else m
    return float((a*getattr(pl, f).astype(np.float64)*m).sum())/1e9


def merge(self, big, small):
    wk = self._forward_nodes(big)
    take = self.owner[wk] == small.id
    k = np.flatnonzero(take)
    j = fields.nearest_nodes(g, (g.xyz[k]@big.Q.T)@small.Q)
    ok = small.mask[j]
    k, j = k[ok], j[ok]
    free = ~big.mask[k]
    both = ~free & small.cont[j] & big.cont[k]
    sc = small.mask & small.cont
    ws = self._forward_nodes(small)
    in_terr = sc & (self.owner[ws] == small.id)
    hidden = sc & (self.owner[ws] != small.id) & (self.owner[ws] >= 0)
    nread = np.bincount(j[small.cont[j] & (free | both)], minlength=g.size)
    print(f"merge {small.id} ({(self.owner == small.id).sum()} world nodes) into {big.id} at t {self.t+0:.0f}")
    for f in ('thick', 'sed', 'rock'):
        col = getattr(small, f).astype(np.float64)*a/1e9
        # each big node k that reads small node j gets j's column per unit area: volume a(k) x column(j)
        got_free = float((a[k[free]]*getattr(small, f)[j[free]].astype(np.float64)*small.cont[j[free]]).sum())/1e9
        got_both = float((a[k[both]]*getattr(small, f)[j[both]].astype(np.float64)).sum())/1e9
        print(f"  {f}: small in its territory {col[in_terr].sum():.0f} km3 (read once {col[in_terr & (nread == 1)].sum():.0f}, "
              f"twice or more {col[in_terr & (nread > 1)].sum():.0f} on {(in_terr & (nread > 1)).sum()} nodes, by no big node "
              f"{col[in_terr & (nread == 0)].sum():.0f} on {(in_terr & (nread == 0)).sum()} nodes); hidden under others "
              f"{col[hidden].sum():.0f} km3 (of it also read by the weld {col[hidden & (nread > 0)].sum():.0f})")
        print(f"     the weld moved {got_free:.0f} (copied onto empty big nodes) + {got_both:.0f} (stacked on big's hidden crust) "
              f"= {got_free+got_both:.0f} km3 against {col[in_terr | (nread > 0)].sum():.0f} km3 of small's crust it read from")
    vb = {f: V(big, f) for f in ('thick', 'sed', 'rock')}
    vs = {f: V(small, f) for f in ('thick', 'sed', 'rock')}
    rec = {}

    def carry(self2, sm):
        rec['entry'] = {f: V(big, f) for f in ('thick', 'sed', 'rock')}
        rec['others0'] = {f: sum(V(q, f) for q in self2.plates if q is not big and q is not sm) for f in ('thick', 'sed', 'rock')}
        o_carry(self2, sm)
        rec['exit'] = {f: V(big, f) for f in ('thick', 'sed', 'rock')}
        rec['others1'] = {f: sum(V(q, f) for q in self2.plates if q is not big and q is not sm) for f in ('thick', 'sed', 'rock')}

    Cls._carry_hidden = carry
    o_merge(self, big, small)
    Cls._carry_hidden = o_carry
    for f in ('thick', 'sed', 'rock'):
        weld = rec['entry'][f]-vb[f]
        hid = rec['exit'][f]-rec['entry'][f]+rec['others1'][f]-rec['others0'][f]
        end = V(big, f)-vb[f]+rec['others1'][f]-rec['others0'][f]
        print(f"  {f}: small held {vs[f]:.0f} km3; the weld and seam added {weld:.0f} to the big plate, the hidden carry {hid:.0f}; "
              f"made {end-vs[f]:+.0f} km3 ({(end-vs[f])/vs[f]:+.1%} of small's)")
    done.append(1)


Cls.merge = merge
for n in range(nmax):
    sim.step()
    if len(done) >= 2:
        break
