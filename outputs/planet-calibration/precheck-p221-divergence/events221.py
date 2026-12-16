"""Measure annual carrier defects independently of the distance already accumulated."""
import csv
import gzip

import numpy as np
from locations import OUT, OUTPUTS, END, sample, distance, load, save, grid
from recover import WELD

KINDS = ['missing','rigid','network block','deforming']


def first(mask):
    """Index of the first qualifying young endpoint, or -1 for no hit."""
    return np.where(mask.any(axis=0),mask.argmax(axis=0),-1)


def neighbour(xyz,far):
    pool = np.flatnonzero(~far)
    good = xyz[pool]
    return pool[[np.argmax(good@p) for p in xyz[far]]]


def main():
    cells,xyz,tr,topo,use = sample()
    a,l,f = [load(name,OUT) for name in ('stages','locations','forward')]
    for obj in [a,l,f]:
        np.testing.assert_array_equal(use,obj['use'])
    kind,pid = l['kind'],l['pid']
    assert not l['changed'].any()
    s,u = tr['pos'][:END+1,use],topo['xyz'][:END+1,use]
    gap = distance(s,u)
    shifted = distance(l['shift'],s)
    roundtrip = distance(f['pos'][0],u[0])
    err,host,jump = a['defect'],a['host'],a['jump']
    w = grid(180).area[cells[use]]/1e6
    far = gap[-1]>250
    ids = np.flatnonzero(far)
    nn = neighbour(xyz[use],far)
    hit = first(err>5)
    assert (hit[ids]>=0).all()
    cross = first(gap>250)
    with np.load(OUTPUTS/'earth-sources-219'/'paired.npz') as all_data:
        missing = ~np.isfinite(all_data['pos'][1,30,use,0])
    assert (missing&far).sum()==205
    for label,ix in [('outlier',ids),('excluded',ids[missing[ids]]),('nearby',nn),('other',np.flatnonzero(~far))]:
        print(label,len(ix),'defects over 5/50 km',*[int((err[:,ix].max(0)>b).sum()) for b in [5,50]],
              'unavailable/reversed over 250',np.isnan(roundtrip[ix]).sum(),(roundtrip[ix]>250).sum(),
              'median',np.nanmedian(roundtrip[ix]))
    print('sensitivity drift',use[l['drift'].max(0)>.01]+1,l['drift'].max())
    rows = []
    hidden = tr['hidden'][:END+1,use]
    flag = tr['ancestry'][:END,use]
    for j,c in zip(ids,nn):
        i = hit[j]
        rows.append(dict(site=use[j]+1,lon=cells[use[j]]%360-179.5,lat=89.5-cells[use[j]]//360,
                         area_km2=w[j]*1e6,missing_matthews=int(missing[j]),modern_gap=gap[0,j],
                         gap150=gap[-1,j],no_remap150=distance(tr['anchored'][END,use[j]],u[-1,j]),
                         shifted150=shifted[-1,j],roundtrip_km=roundtrip[j],topology_drift=l['drift'][:,j].max(),
                         first_young=i,first_old=i+1,first_error=err[i,j],gap_before=gap[i,j],
                         gap_after=gap[i+1,j],carrier=host[i,j],local_target=a['target'][i,j],
                         reference_kind=KINDS[kind[i,j]],reference_id=pid[i,j],ref_target=a['ref_target'][i,j],
                         ref_target_error=a['assigned_defect'][i,j],network_error=a['network_error'][i,j],
                         jump=jump[i,j],cross250=cross[j],worst_young=err[:,j].argmax(),max_defect=err[:,j].max(),
                         host_changes=np.sum(np.diff(host[:,j])!=0),weld_steps=np.count_nonzero(flag[:,j]&WELD),
                         hidden_steps=hidden[:,j].sum(),modern_hidden=int(hidden[0,j]),
                         neighbour=use[c]+1,neighbour_distance=distance(u[0,j],u[0,c]),
                         neighbour_gap=gap[-1,c],neighbour_max_defect=err[:,c].max()))
    save(OUT/'sites.csv',sorted(rows,key=lambda r:-r['gap150']))
    with gzip.open(OUT/'steps.csv.gz','wt',newline='') as stream:
        writer = csv.writer(stream)
        keys = ['host','raw','target','after','net','network_error','ref_raw','ref_target','ref_net',
                'assigned_defect','defect','jump']
        writer.writerow(['site','younger','older','gap_young','gap_old','reference_kind','reference_id',
                         'hidden_young','hidden_old','weld','shifted_gap_old',*keys])
        for j in ids:
            for i in range(END):
                writer.writerow([use[j]+1,i,i+1,gap[i,j],gap[i+1,j],KINDS[kind[i,j]],pid[i,j],
                                 hidden[i,j],hidden[i+1,j],bool(flag[i,j]&WELD),shifted[i+1,j],
                                 *(a[k][i,j] for k in keys)])


if __name__=='__main__':
    main()
