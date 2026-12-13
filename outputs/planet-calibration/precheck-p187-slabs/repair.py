"""Recheck pass 186 with the reference polygons excluded from plate-side resolution."""
import shutil

from paths import ARCS, OUT, R, ROOT, np, pg, reconstruction, regions, without_slabs
from belts import exposure
from exposure import highlands, world
import assess
import replay
import checks


def rebuild():
    g, c, ix, _, _ = regions()
    _, topo = reconstruction()
    model, _ = without_slabs(topo)
    with np.load(ARCS/'events.npz') as old:
        np.testing.assert_array_equal(c, old['c'])
        belt, perm = old['belt'], old['perm']
    original = belt.copy()
    cols = np.flatnonzero(c)
    points = [pg.PointOnSphere(*x) for x in g.xyz[cols]]
    # No target polygons before 100 Ma in the original input.
    for start in range(0, 100, 10):
        span = model.reconstruct_geometry(points, float(start), oldest_time=float(start+10),
                                          youngest_time=float(start), deactivate_points=None)
        for t in range(start+1, start+11):
            points = span.get_geometry_points(float(t), return_inactive_points=True)
            belt[t-1], _, _ = exposure(model.topological_snapshot(float(t)), points, t in (1, 60, 100))
        with np.load(ROOT/f'history-{start:03d}.npz') as f:
            np.testing.assert_array_equal(f['ix'], cols)
            delta = np.linalg.norm(f['end']-np.array([p.to_xyz() for p in points]), axis=1)*R
            print(start+10, 'max km', delta.max(), 'changed belt memberships',
                  (belt[start:start+10] != original[start:start+10]).sum(), flush=True)
            assert delta.max() < .001
    with np.load(OUT/'motion.npz') as m:
        np.testing.assert_array_equal(ix, m['ix'])
        np.testing.assert_array_equal(belt[:100, np.searchsorted(cols, ix)], m['belt'][1:101])
    reset = belt.copy()
    for start in range(0, 250, 10):
        with np.load(ROOT/f'history-{start:03d}.npz') as f:
            reset[start:start+10] &= f['change'] <= 1e-10
    print('Added, removed', (belt & ~original).sum(), (original & ~belt).sum())
    with np.load(ROOT/'thermal.npz') as f:
        highlands(g, f['z'], dict(old=world(c, original.any(0)), clean=world(c, belt.any(0))))
    np.savez_compressed(OUT/'events.npz', c=c, belt=belt, reset=reset, perm=perm)
    for name in ('slab-events.npz', 'dated-events.npz'):
        shutil.copyfile(ARCS/name, OUT/name)


if __name__ == '__main__':
    rebuild()
    replay.OUT = assess.OUT = checks.OUT = OUT
    for name in ('arc', 'slab'):
        replay.run(slab=name == 'slab')
        assess.assess(regions()[0], name)
    checks.main()
