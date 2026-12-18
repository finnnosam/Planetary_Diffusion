"""Exercise both polarity directions, an ambiguous edge and the real archive."""
import numpy as np
from types import SimpleNamespace as Object
from recover249 import OUT, DATA
from trenches import run, pygplates
import run249  # Load the archived E3 comparison modules.
from match244 import E3


def check_sides():
    from trenches import recover_slab_overlap
    def plate(kind):
        return Object(get_feature=lambda: Object(get_feature_type=lambda: kind))
    types = pygplates.FeatureType
    slab = plate(types.gpml_topological_slab_boundary)
    left,right = (plate(types.gpml_topological_closed_plate_boundary) for _ in range(2))
    def resolve(polarity,*items):
        return recover_slab_overlap(Object(
            get_sharing_resolved_topologies=lambda: [p for p,_ in items],
            get_sharing_resolved_topology_on_left_flags=lambda: [flag for _,flag in items],
            get_overriding_and_subducting_plates=lambda *args: (None,None,polarity)))
    edge = [(slab,False),(left,True),(right,False)]
    assert resolve('Right',*edge)==(right,left,'Right')
    assert resolve('Left',*edge)==(left,right,'Left')
    assert resolve(None,*edge) is None
    assert resolve('Right',*edge,(right,False)) is None
    assert resolve('Right',*edge[:2]) is None
    assert resolve('Right',*edge[1:]) is None


def main():
    check_sides()
    folder = next(DATA.rglob('SimplifiedFiles'))
    dates = [0,50,80,100,125]
    for strict in (True,False):
        path = OUT/('strict.npz' if strict else 'combined.npz')
        run(str(next(folder.glob('*.rot'))),str(next(folder.glob('*Networks.gpmlz'))),dates,path,strict=strict)
    with np.load(OUT/'strict.npz') as old, np.load(OUT/'combined.npz') as new, \
            np.load(OUT/'supplement.npz') as extra, np.load(E3/'trenches.npz') as baseline:
        use = np.isin(extra['t'],dates)
        def rows(f,j):
            return np.column_stack([f[k][j] for k in ('t','sub_pid','over_pid','xyz','n_over','conv_mm_yr','length_km')])
        def ordered(a):
            return a[np.lexsort(a[:,:6].round(8).T)]
        original = rows(old,slice(None))
        def compare(a,b):
            a,b = ordered(a),ordered(b)
            np.testing.assert_allclose(a[:,:6],b[:,:6],atol=1.e-10,rtol=0)
            np.testing.assert_allclose(a[:,-1],b[:,-1],atol=1.e-8,rtol=0)
            # Normals of effectively coincident endpoints can rotate between
            # builds. Compare both normal and speed weighted by arc length.
            np.testing.assert_allclose(a[:,6:10]*a[:,10:],b[:,6:10]*b[:,10:],atol=1.e-6,rtol=1.e-9)
        compare(original,rows(baseline,np.isin(baseline['t'],dates)))
        expected = np.concatenate([original,rows(extra,use)])
        compare(expected,rows(new,slice(None)))
        assert (extra['t']==80).any()
        assert (extra['conv_mm_yr'][extra['t']==80]>0).all()
        print('Strict archive and repaired union passed',len(original),len(expected))


if __name__=='__main__':
    main()
