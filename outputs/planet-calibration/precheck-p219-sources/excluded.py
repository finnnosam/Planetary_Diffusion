"""Account for high-error sites that cannot be compared to a unique third path."""
import numpy as np
from sources import AGES, OUT, RUN, load, grid, save, distance, history, strict


def audit():
    a = load('paired',OUT)
    tr = load('tracks',RUN)
    strict(tr,history(tr))
    topo = load('topology')
    np.testing.assert_array_equal(a['cells'],tr['cells'])
    np.testing.assert_array_equal(a['cells'],topo['cells'])
    w = grid(180).area[a['cells']]/1e6
    seen = np.logical_or.accumulate(topo['deform'],axis=0)
    rows = []
    for i,t in enumerate(AGES):
        if not t:
            continue
        p,m,u,s = a['pos'][:,i]
        ids = a['ids'][i]
        gap = distance(s,u)
        all_sites = np.isfinite(distance(p,s)+gap)
        lost = all_sites & ~np.isfinite(m[:,0])
        virtual = distance(tr['virtual'][t],u)
        for name,mask in dict(original=all_sites,excluded=lost,multiple=lost&(ids==-2),
                              missing=lost&(ids==-1),no_rotation=lost&(ids>=0)).items():
            far = mask & (gap>250)
            rows.append(dict(age=t,group=name,sites=mask.sum(),area=w[mask].sum(),
                             mean_km=np.average(gap[mask],weights=w[mask]) if mask.any() else None,
                             far_sites=far.sum(),far_area=w[far].sum(),
                             far_deformed=w[far&seen[t]].sum(),far_virtual=w[far&(virtual>250)].sum()))
    save(OUT/'excluded.csv',rows)


if __name__ == '__main__':
    audit()
