"""Trace the two dated Farallon inputs and their age support on every year."""
from base273 import OUT, np, save, CODES
from base269 import inputs
from base272 import UNIT
from coverage269 import nearest, trench_geometry


def main():
    ref = trench_geometry()
    rows = []
    for code in CODES:
        d = inputs(code)
        for lo,hi in [(100,130),(170,190)]:
            use = np.flatnonzero((d['burial']>=lo)&(d['burial']<=hi)&(d['donor']==902))
            area = d['area'][use]
            heat = d['mass'][use]/UNIT
            years = d['burial'][use]
            ids = np.full(len(use),-1)
            dist = np.full(len(use),np.inf)
            for t in range(lo,hi+1):
                sites = np.flatnonzero((ref['donor']==902)&(ref['burial']==t))
                j = years==t
                if sites.size and j.any():
                    ids[j],dist[j] = nearest(d['pos'][use[j]],ref,sites)
            known = np.isfinite(ref['age'][ids])&(ids>=0)
            categories = np.select([dist>150,known],['distant','known'],default='missing')
            if code=='earth':
                assert (dist<.001).all()
            for category in ('all','distant','known','missing'):
                j = np.ones(len(use),bool) if category=='all' else categories==category
                if not j.any():
                    continue
                def avg(key):
                    return np.average(d[key][use[j]],weights=area[j])
                rows.append(dict(code=code,lo=lo,category=category,n=j.sum(),km2=area[j].sum()/1.e6,
                      age=avg('age'),speed=1000*avg('speed'),thermal=heat[j].sum(),
                      north=heat[j&(d['host'][use]==101)].sum(),share=heat[j].sum()/heat.sum()))
    save(OUT/'source.csv',rows)


if __name__=='__main__':
    main()
