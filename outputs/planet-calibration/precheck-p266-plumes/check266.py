"""Join independent area integrations and check closure across the two diagnostics."""
from audit266 import BOXES,CASES,CODES,OUT,read,np
from heat266 import LAST


def pick(rows,**keys):
    return [r for r in rows if all(r[k]==str(v) for k,v in keys.items())]


def close(x,y):
    np.testing.assert_allclose(float(x),float(y),atol=1.e-6,rtol=0.)


def total(rows,key):
    return sum(float(r[key]) for r in rows)


def main():
    scores,history,parts,travel,changes = [read(OUT/(k+'.csv')) for k in
                                            ('scores','regions','endpoint','travel','effects')]
    archived = read(LAST/'regions.csv')
    assert len(scores)==len(CASES)*len(CODES)
    for name,(west,south) in BOXES.items():
        ref, = pick(archived,west=west,south=south,band='deep')
        for code in (*CODES,'smean2','s40rts'):
            actual, = pick(history,age=0,band='deep',source='total',code=code,
                           case='control' if code in CODES else 'seismic')
            close(actual[name],ref[code+'_density'])
    for row in scores:
        code,case = row['code'],row['case']
        keys = dict(code=code,case=case)
        close(row['power'],float(row['absorbed'])+float(row['emitted']))
        control, = pick(scores,code=code,case='control')
        for key in ('chambat','nakiboglu','zonal'):
            close(float(row[key])-float(control[key]),total(pick(changes,**keys),key))
        data = pick(history,**keys)
        end = pick(parts,**keys)
        for k in ('flow','zonal'):
            close(row[k],total(pick(end,source='total'),k))
            close(row[k],total([v for v in end if v['source']!='total'],k))
        for band in ('middle','deep','base'):
            for t in range(0,500,25):
                layer = pick(data,age=t,band=band)
                assert len(layer)==4
                whole, = pick(layer,source='total')
                for name in BOXES:
                    close(whole[name],total([r for r in layer if r['source']!='total'],name))
                    for v in layer:
                        close(v[name],float(v[name+'2'])+float(v[name+'38']))
                    if t==0:
                        close(whole[name],total([v for v in end if v['source']!='total' and v['band']==band],name))
        if case=='control':
            for v in pick(end,band='deep'):
                if v['source'] in ('total','heat'):
                    continue
                for name in BOXES:
                    actual, = pick(travel,group=v['source'],code=code,region=name)
                    close(actual['now'],v[name])
    print(len(scores),'histories, peak ledger error',max(float(r['error']) for r in scores))


if __name__=='__main__':
    main()
