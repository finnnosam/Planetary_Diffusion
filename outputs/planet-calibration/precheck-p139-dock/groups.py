"""Pass 139: why spread_to_band_area still stacks docked crust, on the inputs parts.py dumps for one step
(<...>-dock.npz). Recomputes the groups and reports, for the most loaded node: its group's trench nodes, docked
volume and area, effective band area, whether the walk along the trench ran out, the mean docked thickness, and the
plate's other trench nodes and band. Optionally runs another spread function from crust_kernels on the same inputs.
  python outputs/planet-calibration/precheck-p139-dock/groups.py <dock.npz> [function name]"""
import sys, glob
sys.path[:0] = glob.glob('packages/*/src')
import numpy as np
from planet_grid.sphere_graph import CubeSphere
import planet_tectonics.crust_kernels as K
z = np.load(sys.argv[1])
vol, varea, near, d, band, own = z['vol'], z['varea'], z['near'], z['d'], z['band'], z['own']
d0, sg = float(z['d0']), float(z['sg'])
g = CubeSphere(217)
a = g.area
out = K.spread_to_band_area(vol, varea, near, d, band, d0, sg, a, own, g.nbr)
j = int(np.argmax(out))
k = near[j]
key = np.where(near >= 0, near, -1)
src = np.flatnonzero(vol > 0)
t_src = vol[src]/np.maximum(varea[src], 1)
print(f"docked {vol.sum()/1e9:.0f} km3 from {src.size} nodes over {varea.sum()/1e6:.0f} km2; docked thickness p50/p90/max "
      f"{np.percentile(t_src, 50)/1e3:.1f}/{np.percentile(t_src, 90)/1e3:.1f}/{t_src.max()/1e3:.1f} km")
print(f"max out {out[j]/1e3:.1f} km at {j} (band {bool(band[j])}, d {d[j]/1e3:.0f} km, trench node {k}, plate {own[j]})")
w = np.where(band & (key >= 0), np.exp(-.5*((d-d0)/sg)**2), 0.)
trench = key == np.arange(key.size)
pl = own[k]
tr_pl = np.flatnonzero(trench & (own == pl))
S_pl = (w*a)[(own == pl) & band].sum()
V_pl = vol[src][own[np.clip(near[src], 0, None)] == pl].sum()
A_pl = varea[src][own[np.clip(near[src], 0, None)] == pl].sum()
print(f"plate {pl}: trench nodes {tr_pl.size}, effective band {S_pl/1e6:.0f} km2, docked onto its trench {V_pl/1e9:.0f} km3 over "
      f"{A_pl/1e6:.0f} km2")
# connected pieces of the plate's trench (8-neighbour adjacency among its trench nodes)
lab = -np.ones(key.size, np.int64); c = 0
for t in tr_pl:
    if lab[t] >= 0:
        continue
    st = [t]; lab[t] = c
    while st:
        x = st.pop()
        for y in g.nbr[x]:
            if y >= 0 and lab[y] < 0 and trench[y] and own[y] == pl:
                lab[y] = c; st.append(y)
    c += 1
mine = lab[k]
seg = np.flatnonzero(lab == mine)
segband = np.isin(key, seg) & band
print(f"  its trench in {c} connected pieces; node {k}'s piece: {seg.size} trench nodes, effective band "
      f"{(w*a)[segband].sum()/1e6:.0f} km2, docked {vol[src][np.isin(near[src], seg)].sum()/1e9:.0f} km3 over "
      f"{varea[src][np.isin(near[src], seg)].sum()/1e6:.0f} km2; band nodes of the piece {int(segband.sum())}")
if len(sys.argv) > 2:
    f = getattr(K, sys.argv[2])
    o2 = f(vol, varea, near, d, band, d0, sg, a, own, g.nbr)
    j2 = int(np.argmax(o2))
    print(f"{sys.argv[2]}: max {o2[j2]/1e3:.1f} km at {j2}; nodes > 20 km {int((o2 > 20e3).sum())}; conserved "
          f"{abs((o2*a).sum()-vol.sum())/vol.sum():.1e}")
