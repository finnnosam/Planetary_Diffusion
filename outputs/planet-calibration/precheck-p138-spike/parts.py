"""Pass 138: which part of _subduction_thickening puts crust on one node. Replays to the step before, wraps the
crust module's trench_flux_consumed, spread_to_band and margin_shortening (as crust.py calls them) and prints each
one's thickness at the node, how many sources fed its trench node, and the receiving band's size.
  python outputs/planet-calibration/precheck-p138-spike/parts.py <seed dir> <time before the step> <node> [dock_spread]
With a fourth argument the traced step alone runs with that dock_spread."""
import sys, glob, json
sys.path[:0] = glob.glob('packages/*/src')
import numpy as np
from pathlib import Path
from planet_grid.sphere_graph import CubeSphere
from planet_tectonics.plates import PlateSim
from planet_tectonics import crust as C
sd = Path(sys.argv[1]); t1 = float(sys.argv[2]); i = int(sys.argv[3])
st = json.loads((sd/'stats.json').read_text())
params = {k: (int(v) if k == 'threads' else v) for k, v in st['params'].items()}
g = CubeSphere(st['n'])
sim = PlateSim(g, seed=int(sd.name[4:]), t0=-st['years'], params=params)
while sim.t < t1-1e-6:
    sim.step()
a = g.area
o_tf, o_sb, o_ms, o_so = C.trench_flux_consumed, C.spread_to_band, C.margin_shortening, C.spread_to_band_owner


def tf(A, near, d, ok, terms, area, min_len, own, nbr, dist):
    out, r, u = o_tf(A, near, d, ok, terms, area, min_len, own, nbr, dist)
    k = near[i]
    band = ok & (near == k)
    print(f"trench_flux_consumed: at node {out[i]/1e3:+.2f} km | node ok {bool(ok[i])} near {k} d {d[i]/1e3:.0f} km | "
          f"band of {k}: {band.sum()} nodes, d {np.round(d[band]/1e3).astype(int).tolist()[:12]} | "
          f"consumed in all {A.sum()/1e6:.0f} km2 (routed {r/1e6:.0f}, unrouted {u/1e6:.0f}) | max out {out.max()/1e3:.1f} km", flush=True)
    # the consumed area this trench node received: reproduce the routing
    key = np.where(ok, near, -1)
    ref = np.exp(-.5*((d-150e3)/50e3)**2)/(50e3*np.sqrt(2*np.pi))
    owns = np.bincount(key[ok], weights=(ref*area)[ok], minlength=area.size) >= min_len
    from planet_tectonics.crust_kernels import nearest_label
    near2, _ = nearest_label(np.where(owns, np.arange(area.size), -1).astype(np.int64), nbr, dist)
    to = np.where(ok & (near2 >= 0), near2, -1)
    to[to >= 0] = np.where(own[to[to >= 0]] == own[to >= 0], to[to >= 0], -1)
    got = (A > 0) & (to == k)
    print(f"   area routed to trench node {k}: {A[got].sum()/1e6:.0f} km2 from {got.sum()} consuming nodes; "
          f"band owners on the plate: {int((owns & (own == own[k])).sum())}; band integral of {k}: "
          f"{np.bincount(key[ok], weights=(ref*area)[ok], minlength=area.size)[k]/1e3:.1f} km (min_len {min_len/1e3:.1f})", flush=True)
    return out, r, u


def sb(vol, near, d, band, d0, sg, area):
    out = o_sb(vol, near, d, band, d0, sg, area)
    print(f"spread_to_band (docked arc crust): at node {out[i]/1e3:+.2f} km | docked volume {vol.sum()/1e9:.0f} km3 at "
          f"{(vol > 0).sum()} nodes; on the node itself {vol[i]/1e9:.1f} km3 | max out {out.max()/1e3:.1f} km", flush=True)
    return out


def ms(*args, **kw):
    out = o_ms(*args, **kw)
    print(f"margin_shortening: at node {out[i]/1e3:+.2f} km", flush=True)
    return out


def so(vol, near, d, band, d0, sg, area, min_len, own, nbr, dist):
    out = o_so(vol, near, d, band, d0, sg, area, min_len, own, nbr, dist)
    top = np.argsort(out)[::-1][:5]
    print(f"spread_to_band_owner (docked arc crust): at node {out[i]/1e3:+.2f} km | docked volume {vol.sum()/1e9:.0f} km3 at "
          f"{(vol > 0).sum()} nodes | top {[(int(j), round(out[j]/1e3, 1), round(d[j]/1e3)) for j in top]} (node, km, km from trench)"
          f" | conserved {abs((out*area).sum()-vol.sum())/max(vol.sum(), 1):.1e}", flush=True)
    # where the top node's gain comes from: an owner's band (how many trench nodes fed it) or a volume left on its node
    j = int(top[0]); n = vol.size
    key = np.where(band & (near >= 0), near, -1)
    shape = np.exp(-.5*((d-d0)/sg)**2)/(sg*np.sqrt(2*np.pi))
    integ = np.bincount(key[key >= 0], weights=(shape*area)[key >= 0], minlength=n)
    owns = integ >= min_len
    from planet_tectonics.graphops import nearest_label
    near2, _ = nearest_label(np.where(owns, np.arange(n), -1).astype(np.int64), nbr, dist)
    src = np.flatnonzero(vol > 0); k = near[src]
    to = np.where(k >= 0, near2[np.clip(k, 0, None)], -1)
    s = to >= 0; to[s] = np.where(own[to[s]] == own[k[s]], to[s], -1)
    lone = src[to < 0]
    print(f"   top node {j}: band member {key[j] >= 0}, its trench node {key[j]}, owns {bool(owns[key[j]]) if key[j] >= 0 else None}; "
          f"lone volume on it {vol[j]/area[j]/1e3 if j in set(lone.tolist()) else 0.:.1f} km; lone sources {lone.size} "
          f"({vol[lone].sum()/1e9:.0f} km3, largest {(vol[lone]/area[lone]).max()/1e3 if lone.size else 0:.1f} km)", flush=True)
    if key[j] >= 0:
        o = key[j]; fed = to == o; mem = key == o
        print(f"   owner {o}: band {int(mem.sum())} nodes (d {np.round(d[mem]/1e3).astype(int).tolist()[:12]} km), integral "
              f"{integ[o]/1e3:.1f} km (min_len {min_len/1e3:.1f}); fed by {int(fed.sum())} sources from "
              f"{np.unique(k[fed]).size} trench nodes, {vol[src][fed].sum()/1e9:.0f} km3; own trench node's share "
              f"{vol[src][fed & (k == o)].sum()/max(vol[src][fed].sum(), 1):.2f}", flush=True)
    return out


o_sa = getattr(C, 'spread_to_band_area', None)


def sa(vol, varea, near, d, band, d0, sg, area, own, nbr):
    """pass 139: dump the docking spread's inputs (to <seed dir name>-<time>-dock.npz beside this script) and report"""
    np.savez_compressed(Path(__file__).parent/f"{sd.parent.name[:24]}-{sd.name}-{t1:+.0f}-dock.npz", vol=vol, varea=varea,
                        near=near, d=d, band=band, own=own, d0=d0, sg=sg)
    out = o_sa(vol, varea, near, d, band, d0, sg, area, own, nbr)
    j = int(np.argmax(out))
    print(f"spread_to_band_area: at node {out[i]/1e3:+.2f} km | max {out[j]/1e3:.1f} km at {j} | docked {vol.sum()/1e9:.0f} km3 "
          f"over {varea.sum()/1e6:.0f} km2 | conserved {abs((out*area).sum()-vol.sum())/max(vol.sum(), 1):.1e}", flush=True)
    return out


C.trench_flux_consumed, C.spread_to_band, C.margin_shortening, C.spread_to_band_owner = tf, sb, ms, so
if o_sa is not None:
    C.spread_to_band_area = sa
st0 = sim._subduction_thickening


def sub():
    r = st0()
    big = np.flatnonzero(r > 20e3)
    print(f"_subduction_thickening total at node {r[i]/1e3:+.2f} km; nodes over +20 km this step: {[(int(j), round(r[j]/1e3, 1), round(float(sim.world['thick'][j])/1e3, 1)) for j in big]} (node, added km, crust before km)", flush=True)
    return r
sim._subduction_thickening = sub
if len(sys.argv) > 4:
    sim.p['dock_spread'] = sys.argv[4]
    print('traced step with dock_spread', sys.argv[4])
sim.step()
