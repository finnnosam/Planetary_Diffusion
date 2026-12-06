"""Pass 153 (journal 211): the fix's acceptance check on Earth. Per plate, the contour length of its boundary by the
type of the node beside the line on its side (boundary_lengths.segments; each line traced from both plates, the
side nodes 0.75 cell to each side): L_slab = length beside its trench nodes, L_ridge beside its ridge nodes, L_coll
beside its collision nodes; against Bird (SUB on the downgoing plate; OSR + CRB on both).
  python outputs/planet-calibration/precheck-p153-trench/contour_check.py"""
import glob
import sys

sys.path[:0] = glob.glob('packages/*/src')
import numpy as np

exec(open('outputs/planet-calibration/precheck-p153-trench/count.py').read().split('rms = lambda')[0])
from planet_grid import fields
from planet_reviews.boundary_lengths import arc_len, segments

seg = segments(g, pid)
L = arc_len(seg, g.radius)/2/1e3                         # km, halved: each line traced twice
mid = seg.sum(1); mid /= np.linalg.norm(mid, axis=1, keepdims=True)
tang = seg[:, 1]-seg[:, 0]
nrm = np.cross(mid, tang); nrm /= np.maximum(np.linalg.norm(nrm, axis=1, keepdims=True), 1e-15)
off = .75*h*1e3/g.radius
side = []
for sg in (1., -1.):
    q = mid+sg*off*nrm; q /= np.linalg.norm(q, axis=1, keepdims=True)
    side.append(fields.nearest_nodes(g, q))
Ls_k = np.zeros(K); Lr_k = np.zeros(K); Lc_k = np.zeros(K)
for x, y in ((side[0], side[1]), (side[1], side[0])):
    ok = pid[x] != pid[y]                                # the two side nodes on different plates
    np.add.at(Ls_k, pid[x[ok & trench[x]]], L[ok & trench[x]])
    np.add.at(Lr_k, pid[x[ok & (bt[x] == 1)]], L[ok & (bt[x] == 1)])
    np.add.at(Lc_k, pid[x[ok & (bt[x] == 3)]], L[ok & (bt[x] == 3)])
print(f"contour trench {Ls_k.sum()/1e3:.1f} against Bird SUB {Ls_b.sum()/1e3:.1f} thousand km (x{Ls_k.sum()/Ls_b.sum():.2f}); "
      f"node count x h/2 {Ls_c.sum()/1e3:.1f} (x{Ls_c.sum()/Ls_b.sum():.2f})")
print(f"contour ridge (each plate its side) {Lr_k.sum()/1e3:.1f} against Bird OSR+CRB on both plates {Lr_b.sum()/1e3:.1f} "
      f"(x{Lr_k.sum()/Lr_b.sum():.2f}); node count {Lr_c.sum()/1e3:.1f} (x{Lr_c.sum()/Lr_b.sum():.2f})")
big = Ls_b >= 1000
print(f"per plate (>= 1,000 km Bird trench), contour / Bird median {np.median(Ls_k[big]/Ls_b[big]):.2f}; "
      f"count / Bird {np.median(Ls_c[big]/Ls_b[big]):.2f}")
rms = lambda t: float(np.sqrt(np.average(t*t, weights=area)))
tk = target(Ls_k, Lr_k)
print(f"law's target speed, area RMS: contour {rms(tk):.2f}, Bird {rms(tb):.2f}, count {rms(tc):.2f} cm/yr")
