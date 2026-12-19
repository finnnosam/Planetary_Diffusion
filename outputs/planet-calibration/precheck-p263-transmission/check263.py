"""Cross-check independent diagnostics and summarise the zonal motion by time."""
from common263 import OUT,CODES,read,np,save


def table(name):
    return read(OUT/(name+'.csv'))


def key(r):
    return r['name'],r['code'],r['n']


def main():
    results = {key(r):r for r in table('results')}
    assert len(results)==22
    geo = table('geometry')
    assert len(geo)==5*len(results)
    assert len(table('balance'))==len(results)
    for row in table('balance'):
        target = results[key(row)]
        np.testing.assert_allclose(float(row['all_atl']),float(target['atl']),atol=1.e-7)
        np.testing.assert_allclose(float(row['far_return_outside_kg']),float(target['entered']))
    for row in geo:
        if row['mode']=='actual':
            target = results[key(row)]
            for k in ('chambat','nakiboglu'):
                np.testing.assert_allclose(float(row[k]),float(target[k+'_VR']),atol=1.e-7)
    for row in table('attribution'):
        if row['group']!='all':
            continue
        k = row['ref']
        by = {r['mode']:float(r[k]) for r in geo if key(r)==('sh08',row['code'],row['n'])}
        delta = .5*(by['actual']-by['restoreLat']+by['restoreLon']-by['entry'])
        np.testing.assert_allclose(delta,float(row['lat']),atol=1.e-7)
        np.testing.assert_allclose(by['actual']-by['entry']-delta,float(row['lon']),atol=1.e-7)
    print('max ledger defect',max(float(r['error']) for r in results.values()))
    rows = []
    for code in CODES:
        with np.load(OUT/(code+'-drive.npz')) as f:
            age,parts,geom,thermal = [f[k] for k in ('age','parts','geom','thermal')]
        assert parts.shape[1:]==(4,4,6)
        for lo in (-1,0,50,100,150,200):
            take = age>=0 if lo<0 else (age>=lo)&(age<lo+50)
            x = parts[take].sum(0)
            rows.append(dict(code=code,lo=lo,total=x.sum()+geom[take].sum()+thermal[take].sum(),
                             geometry=geom[take].sum(),diffusion=thermal[take].sum(),
                             **dict(zip(('d1','d20','d21','d22','d3_8','d9_31'),x.sum((0,1)))),
                             **dict(zip(('upper','middle','deep','base'),x.sum((1,2)))),
                             **dict(zip(('inUpper','inMiddle','inDeep','inBase'),x.sum((0,2))))))
        assert abs(rows[-6]['total']-sum(r['total'] for r in rows[-5:]))<1.e-7
    save(OUT/'drive.csv',rows)


if __name__=='__main__':
    main()
