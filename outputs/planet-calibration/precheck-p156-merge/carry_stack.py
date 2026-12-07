"""Pass 156 (journal 215): in each merge from a pickled state, how the hidden carry lands: small nodes per receiving
node, the largest thickness one receiving node gains, and whether the weld already moved those small nodes.
  python carry_stack.py <state.pkl> <steps> [node]"""
import sys, glob
sys.path[:0] = glob.glob('packages/*/src') + ['outputs/planet-calibration/precheck-p156-merge']
import numpy as np
from loadstate import load_state
from planet_grid import fields

sim = load_state(sys.argv[1]); nsteps = int(sys.argv[2]); node = int(sys.argv[3]) if len(sys.argv) > 3 else -1
g = sim.g; Cls = type(sim); o_merge = Cls.merge


def merge(self, big, small):
    wk = self._forward_nodes(big)
    k = np.flatnonzero(self.owner[wk] == small.id)
    j = fields.nearest_nodes(g, (g.xyz[k]@big.Q.T)@small.Q)
    read = np.zeros(g.size, bool); read[j[small.mask[j]]] = True
    own = self.owner[self._forward_nodes(small)]
    hid = np.flatnonzero(small.mask & small.cont & (own != small.id) & (own >= 0))
    for pid in np.unique(own[hid]):
        P = [q for q in self.plates if q.id == pid][0]
        js = hid[own[hid] == pid]
        kp = fields.nearest_nodes(g, (g.xyz[js]@small.Q.T)@P.Q)
        f = g.area[js]/g.area[kp]
        gain = np.bincount(kp, weights=small.thick[js]*f, minlength=g.size)
        cnt = np.bincount(kp, minlength=g.size)
        top = np.argsort(gain)[::-1][:3]
        print(f"t {self.t:.0f}: merge {small.id} into {big.id}: {js.size} hidden small nodes under plate {pid} onto {np.unique(kp).size} "
              f"nodes (max {cnt.max()} on one; {np.bincount(cnt[cnt > 0]).tolist()} nodes receiving 0,1,2,...); also read by the weld "
              f"{read[js].sum()}; largest gains {[(int(t), round(gain[t]/1e3, 1), int(cnt[t]), round(float(P.thick[t])/1e3, 1)) for t in top]} (node, km, count, P's km)")
        if node >= 0:
            wp = self._forward_nodes(P)
            at = np.flatnonzero(wp == node)
            print(f"   P nodes at world node {node}: {[(int(t), round(gain[t]/1e3, 1), int(cnt[t])) for t in at]}")
    o_merge(self, big, small)


Cls.merge = merge
for n in range(nsteps):
    sim.step()
