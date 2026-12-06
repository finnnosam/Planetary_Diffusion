"""Pass 149: why Earth margin nodes go untraced (no rigid plate, or no rotation), at chosen times."""
import sys
sys.argv = sys.argv[:1]
exec(open('outputs/planet-calibration/precheck-p149-first/earth_first.py').read().split('A = {t:')[0])
from collections import Counter
for t in (80, 170, 180, 190):
    a = ages(t); cont = ~np.isfinite(a); young = (~cont) & (a <= 10.)
    sz, part = resolve(t)
    rt = []; pg.resolve_topologies(topo, rot, rt, float(t))
    allp = pg.PlatePartitioner(rt, rot, pg.SortPartitioningPlates.by_partition_type_then_plate_area)
    near = gl.distance_to(sz, nb, g.dist, 400e3) <= 300e3 if sz.any() else np.zeros(g.size, bool)
    ix = np.flatnonzero(cont & nbv(young) & ~near)
    c = Counter(); ids = Counter()
    for i in ix:
        p = pg.PointOnSphere(*g.xyz[i]); pl = part.partition_point(p)
        if pl is None:
            q = allp.partition_point(p)
            c['no rigid; network' if q is not None else 'nothing'] += 1
            continue
        pid = pl.get_feature().get_reconstruction_plate_id()
        r = rot.get_rotation(float(t+10), pid, float(t), use_identity_for_missing_plate_ids=False)
        if r is None:
            c['no rotation'] += 1; ids[pid] += 1
        else:
            c['ok'] += 1
    print(t, dict(c), ids.most_common(5))
