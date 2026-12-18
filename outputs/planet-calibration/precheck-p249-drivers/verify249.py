"""Require complete comparisons and independently recover the reverse tracer result."""
import numpy as np
from run249 import OUT, SOURCES, NAMES, folder, read, save


def main():
    expected = {folder(s,m).name for s in (*SOURCES,'repaired') for m in ('partial','open','jump1000')}
    expected.update(folder('local',m).name for m in ('forward','jump800','jump1200'))
    expected.update(folder('local','partial',*v).name for v in [(48,2,8),(64,1,8),(48,1,12)])
    def key(a):
        return '-'.join(a[k] for k in ('source','mode','n','refine','degree'))
    for table,size in [('checks',1),('results',1),('motion',2),('seismic',12)]:
        rows = read(OUT/(table+'.csv'))
        assert {key(a) for a in rows}==expected
        assert all(sum(key(a)==k for a in rows)==size for k in expected)
    for a in read(OUT/'checks.csv'):
        assert all(float(a[k])<1.e-10 for k in ('thermal','labels','volume'))
    motion = {(key(a),a['pair']):a for a in read(OUT/'motion.csv')}
    for pair in NAMES:
        f,b = (motion[folder('local',m).name,pair] for m in ('forward','partial'))
        for k in ('kg','admitted','share'):
            np.testing.assert_allclose(float(f[k]),float(b[k]),rtol=1.e-10,atol=0.)
        delta = abs(float(f['km'])-float(b['km']))
        print(pair,'forward vs reverse discrepancy (km)',delta)
        assert delta<.001
    summaries = []
    for source in SOURCES:
        ages = read(folder(source,'partial')/'ages.csv')
        for pair in NAMES:
            a = next(r for r in read(OUT/'budget.csv') if r['source']==source and r['pair']==pair
                     and r['lo']=='100' and r['selection']=='matched')
            total = dict(source=source,pair=pair)
            rows = [r for r in ages if r['pair']==pair]
            assert sorted(r['layer'] for r in rows)==['deep','shallow']
            for k in ('young','middle','cohort','old'):
                total[k] = sum(float(r[k]) for r in rows)
            other = float(a['other'])
            rest = float(a['return'])+float(a['diffusion'])
            net = sum(total[k] for k in ('young','middle','cohort','old'))+other+rest
            np.testing.assert_allclose(net,float(a['km']),rtol=0.,atol=.001)
            summaries.append(dict(**total,other=other,transport=rest,km=net))
    save(OUT/'ages.csv',summaries)
    print(len(expected),'replays verified')


if __name__=='__main__':
    main()
