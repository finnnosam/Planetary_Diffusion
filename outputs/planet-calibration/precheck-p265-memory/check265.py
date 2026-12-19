"""Independent joins to earlier pulse records and between the diagnostics."""
from history265 import OUT,PREV,CODES,STARTS,read,np
from reset265 import ARMS
from common263 import MODELS


def main():
    def table(name):
        return read(OUT/(name+'.csv'))
    def select(rows,**filters):
        return [r for r in rows if all(r[k]==str(v) for k,v in filters.items())]
    def total(rows,k):
        return sum(float(r[k]) for r in rows)
    runs = table('scores')+table('reset-scores')
    assert len(runs)==len(CODES)*(len(STARTS)+1+len(ARMS))
    assert max(float(r['error']) for r in runs)<1.e-10
    cases = table('replace')
    extra = table('sensitivity')
    assert len(cases)==16*3*len(CODES)*len(MODELS)
    assert len(extra)==8*len(STARTS)*len(CODES)*len(MODELS)
    for code in CODES:
        for name,start in [('older',500),('original',250)]:
            ref = read(PREV/name/(code+'.csv'))
            dated = select(table('dated'),code=code,start=start,seed=262)
            np.testing.assert_allclose([float(r['flow']) for r in dated],
                                       [float(r['net']) for r in ref],atol=1.e-6,rtol=0.)
        t = select(table('travel'),code=code)
        whole, = select(t,group='all')
        for key in ('start','end','lat','depth','survival','initial','final'):
            for group in (lambda v:v.startswith('from_'),lambda v:v in ('base','back','other','exited')):
                np.testing.assert_allclose(total([r for r in t if group(r['group'])],key),
                                           float(whole[key]),rtol=0.,atol=1.e-6)
        recent = select(table('recent'),code=code)
        y = total(select(table('cohorts'),code=code,start=500,seed=262,group=0),'flow')
        for subset in (select(recent,age=-1),[r for r in recent if r['age']!='-1']):
            np.testing.assert_allclose(total(subset,'flow'),y,atol=1.e-6,rtol=0.)
        for key in MODELS:
            standard, = select(cases,code=code,model=key,bands='deep-base',mode='long')
            other, = select(extra,start=500,code=code,model=key,test='common')
            for k in ('flow','long','whole','chambat','nakiboglu','zonal'):
                np.testing.assert_allclose(float(standard[k]),float(other[k]),rtol=0.,atol=1.e-8)
    agreements = {(r['bands'],r['mode']) for r in cases if r['passed']=='1'}
    common = sorted((k,m) for k,m in agreements if len(select(cases,bands=k,mode=m,passed=1))==4)
    print('histories',len(runs),'joint passes across both supplies and seismic models',common)


if __name__=='__main__':
    main()
