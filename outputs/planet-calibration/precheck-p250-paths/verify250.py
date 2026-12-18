"""Check kinematics, comparable populations and conservation in all experiments."""
import numpy as np
from path250 import (OUT, HISTORIES, MODES, Path, folder, read, save, geometry, reconstruction, load,
                     KM)
from frame250 import boxes


def kinematics():
    records = []
    model,_ = reconstruction()
    for name in HISTORIES:
        d = load(name)
        under,_ = geometry(d)
        for mode in MODES:
            e = Path(name,mode,d,under)
            arrived = e.when>=0
            b = arrived&(e.birth==80)&dict(boxes(d))['central']
            assert b.any()
            p,z = e.position(b,e.length[b],e.when[b])
            np.testing.assert_allclose(p,e.cross[b],rtol=0.,atol=1.e-12)
            np.testing.assert_allclose(z,660.,rtol=0.,atol=1.e-10)
            if e.moving:
                import pygplates as pg
                rot = model.get_rotation(75.,101,80.)
                points = d['pos'][b]
                expect = np.array([(rot*pg.PointOnSphere(*x)).to_xyz() for x in points])
                # Compare five annual stage rotations with a direct stage to 1 mm.
                residual = np.linalg.norm(e.move(points,b,75)-expect,axis=1)*KM
                assert residual.max()<1.e-6, residual.max()
            for part in [125./np.sin(e.dip),125./np.sin(e.dip)+e.extra[b]]:
                x,y = [e.position(b,part+h,80-(part+h)/e.v[b]) for h in (-1.e-6,1.e-6)]
                assert abs(x[1]-y[1]).max()<3.e-6 and abs(x[0]-y[0]).max()*KM<1.e-5
            payment = (e.enter>=0)
            records.append(dict(source=name,mode=mode,supply=e.total,
                                missing=d['mass'][e.missing].sum()/e.total,
                                pending=d['mass'][~payment].sum()/e.total,
                                area=d['area'].sum(),unpaid=d['area'][~payment].sum()/d['area'].sum()))
    save(OUT/'inputs.csv',records)
    return records


def main():
    x = {(a['source'],a['mode']):a for a in kinematics()}
    cases = {folder(name,mode).name for name in HISTORIES for mode in MODES}
    cases.update(folder(name,mode,n,degree).name for name in ('local','repaired')
                 for mode in ('original','both') for n,degree in [(64,8),(48,12)])
    for label,count in [('checks',1),('results',1),('motion',3),('seismic',24)]:
        rows = read(OUT/(label+'.csv'))
        keys = [folder(a['source'],a['mode'],a['n'],a['degree']).name for a in rows]
        assert set(keys)==cases and all(keys.count(k)==count for k in cases)
    for a in read(OUT/'checks.csv'):
        assert max(float(a[k]) for k in ('volume','thermal'))<1.e-10
        b = x[a['source'],a['mode']]
        np.testing.assert_allclose(float(a['paid']),b['supply']*(1-b['pending']),rtol=1.e-10)
        np.testing.assert_allclose(float(a['area']),b['area']*(1-b['unpaid']),rtol=1.e-10)
    retention = []
    for name in ('local','repaired'):
        for mode in ('original','both','flat'):
            rows = read(folder(name,mode)/'retention.csv')
            assert len(rows)==4
            retention.extend(rows)
    save(OUT/'retention.csv',retention)
    combinations = []
    for name,other in [('local','repaired'),('repaired','local')]:
        for mode in ('original','both'):
            for donor,table in [(name,'retention'),(other,'swap')]:
                rows = read(folder(name,mode)/(table+'.csv'))
                assert len(rows)==4
                for row in rows:
                    assert row.get('donor',name)==donor
                    row['donor'] = donor
                    closure = sum(float(row[k]) for k in ('pending','upper','mid','deep','basal','out'))
                    assert abs(closure-1)<1.e-10
                    combinations.append(row)
    save(OUT/'crossed.csv',combinations)
    print(len(cases),'cases, all checks passed')


if __name__=='__main__':
    main()
