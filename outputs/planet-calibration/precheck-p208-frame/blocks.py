"""Fit a single geographic frame from static polygon ties and audit local alternatives."""
import json
import numpy as np
from check import ATLAS, OUT, ROOT, CubeSphere, read_earth, sample
from scripts.earth_frame import matched, rigid_fit, continuous, area_ratios


def main():
    g = CubeSphere(217)
    with np.load(ROOT/'initial.npz') as d:
        c = np.isnan(d['ages'])
    file = OUT/'ties.npz'
    if not file.exists():
        pair, target = matched(g,c,ATLAS)
        np.savez_compressed(file,pair=pair,target=target)
    with np.load(file) as data:
        pair,target=data['pair'],data['target']
    ok = pair[:,1]>=0
    a = g.area/1e12
    print('matched',ok.sum(),a[ok].sum()/a[c].sum())
    r = rigid_fit(g.xyz[ok],target[ok],a[ok])
    print('rotation',r)
    rigid = g.xyz@r.T
    direct = np.where(ok[:,None],target,rigid)
    tie = np.array(json.loads((OUT/'check.json').read_text())['africa']['matrix'])
    dem = read_earth(250)
    rows = {}
    smooth, width = continuous(g,g.xyz@tie.T,target,ok)
    print('width',width,'area ratio',np.percentile(area_ratios(g,smooth),[0,1,50,99,100]))
    for name,xyz in [('original',g.xyz),('africa',g.xyz@tie.T),('rigid',rigid),('direct',direct),('smooth',smooth)]:
        z=sample(dem,xyz)
        disp=np.degrees(np.arccos(np.sum(g.xyz*xyz,axis=1).clip(-1,1)))
        delta=np.degrees(np.arccos(np.sum(target*xyz,axis=1).clip(-1,1)))
        jumps=np.max(np.where(c[g.nbr]&(g.nbr>=0),abs(z[g.nbr]-z[:,None]),0.),axis=1)
        row=dict(dry_ocean=a[~c&(z>0)].sum(),deep_cont=a[c&(z< -2000)].sum(),
                 large_jump=a[c&(jumps>1000)].sum(),jump99=np.percentile(jumps[c],99),
                 far=a[c&(disp>20)].sum(),mean_deg=np.average(delta[ok],weights=a[ok]))
        rows[name]=row
        print(name,row)
        if name in ('rigid','direct','smooth'):
            np.savez_compressed(OUT/f'{name}.npz',xyz=xyz)
    (OUT/'blocks.json').write_text(json.dumps(dict(coverage=a[ok].sum()/a[c].sum(),matrix=r.tolist(),
                                                   cases=rows),indent=2))
    for k in (101,201,301,302,501,701,801,802):
        mask=ok&(pair[:,0]==k)
        if mask.any():
            print(k,round(a[mask].sum(),2),np.bincount(pair[mask,1]).argmax())


if __name__=='__main__':
    main()
