"""Cross-check final outputs, trajectories and control identity."""
from run261 import OUT,PATHS,np
from states259 import read


def main():
    def table(stem):
        return read(OUT/(stem+'.csv'))
    histories = sorted(OUT.glob('*-*-*-*.npz'))
    assert len(histories)==44
    with np.load(OUT/'local-open-kinematic-1.npz') as a,np.load(PATHS['local']/'loads.npz') as b:
        np.testing.assert_array_equal(a['x'][0],b['loads'])
    for path in histories:
        log = table(path.stem)
        assert [int(r['age']) for r in log]==list(range(245,-1,-5))
        assert max(float(r['error']) for r in log)<1.e-10
        with np.load(path) as f:
            assert f['x'].shape==(50,51,528)
            assert np.isfinite(f['x']).all()
    scores = table('scores')
    assert len(scores)==len(histories)+2
    assert len(table('dated'))==len(scores)*50
    assert len(table('common'))==10
    for row in scores:
        assert all(np.isfinite(float(row[k])) for k in ('body','rms','chambat_VR','nakiboglu_VR','atl'))
    for name in ('local','earth'):
        log = table(name+'-energy')
        assert len(log)==250 and max(float(r['error']) for r in log)<1.e-8
        total = sum(float(r['source'])-float(r['work'])+float(r['thermal'])-float(r['export']) for r in log)
        np.testing.assert_allclose(total,float(log[-1]['finish']),rtol=1.e-10)
        all_rows = table(name+'-returns')
        for row in all_rows[:2]:
            group = 'all' if row['group']=='all' else '902'
            ref, = [r for r in table('trace') if r['code']==name and r['lo']=='0' and r['pair']==group]
            np.testing.assert_allclose(float(ref['atl_mass']),float(row['mass']))
    assert len(table('power'))==6 and max(float(r['error']) for r in table('power'))<1.e-6
    for k in [0,*range(1001,1007)]:
        log = table('seed'+str(k))
        assert len(log)==(50 if k else 3)
        assert int(log[-1]['active'])>0
        assert max(abs(float(r['water'])) for r in log)<1.
        assert max(float(r['error']) for r in log)<1.e-10
    print(len(histories),'histories,',len(scores),'comparisons, energy and seed checks passed')


if __name__=='__main__':
    main()
