"""Check consistency of prescribed budgets, path selections and velocity integrals."""
from score267 import OUT,CASES,CODES,read,np
from area267 import LAST


def select(data,**keys):
    return [v for v in data if all(v[k]==str(w) for k,w in keys.items())]


def total(data,key):
    return sum(float(r[key]) for r in data)


def main():
    scores,regions,parts,effects,inventory,paths,drivers = [read(OUT/(k+'.csv')) for k in
                        ('scores','regions','endpoint','effects','inventory','paths','drivers')]
    previous = read(LAST/'scores.csv')
    deformation = read(OUT/'jacobian.csv')
    for code in CODES:
        for age in (0,100,250):
            for dt in (1.,.5):
                sample = select(deformation,code=code,age=age,dt=dt)
                smooth, = select(sample,scheme='smooth')
                bins, = select(sample,scheme='bins')
                assert int(smooth['folds'])==0
                assert float(smooth['rms'])<float(bins['rms'])
    assert len(scores)==len(CASES)*len(CODES)
    for code in CODES:
        ref, = select(previous,case='control',code=code)
        control, = select(scores,case='control',code=code)
        for k in ('chambat','nakiboglu','long','whole','flow','zonal'):
            np.testing.assert_allclose(float(control[k]),float(ref[k]),atol=1.e-8)
        for case in CASES:
            keys = dict(code=code,case=case)
            row, = select(scores,**keys)
            np.testing.assert_allclose(total(select(parts,**keys),'flow'),float(row['flow']),atol=1.e-6)
            for k in ('chambat','nakiboglu','zonal'):
                np.testing.assert_allclose(total(select(effects,**keys),k),float(row[k])-float(control[k]),atol=1.e-6)
            for region in ('pacific','africa','asia'):
                group = select(regions,band='deep',**keys)
                whole, = select(group,source='total')
                np.testing.assert_allclose(total(group,region),2*float(whole[region]),atol=1.e-6)
                if case not in ('control','midpoint','both','smooth','exchange') or region=='asia':
                    continue
                inv, = select(inventory,region=region,**keys)
                for step in (10,20):
                    r, = select(paths,region=region,step=step,**keys)
                    np.testing.assert_allclose(float(r['kg']),float(inv['returns'])*1.e20,rtol=1.e-10)
                    if case=='control':
                        terms = select(drivers,region=region,step=step,code=code)
                        overall, = select(terms,source='total')
                        for k in ('travel','basal','rise'):
                            np.testing.assert_allclose(total(terms,k),2*float(overall[k]),atol=1.e-6)
                        for src,field in [('warm','hot'),('cold','cold')]:
                            np.testing.assert_allclose(total([v for v in terms if v['source'].startswith(src)],'rise'),
                                                       float(r[field]),atol=1.e-6)
    print(len(scores),'histories, worst relative ledger error',max(float(r['error']) for r in scores))


if __name__=='__main__':
    main()
