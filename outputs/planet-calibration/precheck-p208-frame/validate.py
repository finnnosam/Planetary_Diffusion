"""Check plate outlines at 250 Ma and omit local correspondences in turn."""
import json
import numpy as np
from planet_landscape.graph_landscape import distance_to
from scripts.earth_frame import continuous
from measure import OUT, ATLAS, WIN, REGIONS, Regions, pg, CubeSphere, save


def main():
    g=CubeSphere(217)
    reg=Regions(g)
    with np.load(OUT/'ties.npz') as data:
        pair,target=data['pair'],data['target']
    model=pg.RotationModel(str(ATLAS/'PALEOMAP_PlateModel.rot'))
    fc=pg.FeatureCollection(str(ATLAS/'PALEOMAP_PlatePolygons.gpml'))
    old=pg.PlatePartitioner(fc,model,250.)
    ok=pair[:,1]>=0
    checked=np.full(len(ok),-1)
    for j in np.flatnonzero(ok):
        b=old.partition_point(pg.PointOnSphere(*target[j]))
        if b is not None:
            checked[j]=b.get_feature().get_reconstruction_plate_id()
    strict=ok&(checked==pair[:,1])
    a=g.area/1e12
    print('matched, confirmed, missing, different',a[ok].sum(),a[strict].sum(),a[ok&(checked<0)].sum(),
          a[ok&~strict&(checked>=0)].sum())
    r=np.array(json.loads((OUT/'check.json').read_text())['africa']['matrix'])
    base=g.xyz@r.T
    smooth=np.load(OUT/'smooth.npz')['xyz']
    verified,width=continuous(g,base,target,strict)
    def deg(x,y):
        return np.degrees(2*np.arcsin(np.minimum(1,np.linalg.norm(x-y,axis=1)/2)))
    print('change in directions',np.average(deg(verified[ok],smooth[ok]),weights=a[ok]),width)
    rows=[]
    w=reg.paths['world'][250]
    for name in REGIONS:
        q=reg.masks[name]&(reg.paths['key'][250]>=0)
        nodes=np.zeros(g.size,bool)
        nodes[w[q]]=True
        d=distance_to(nodes,g.nbr,g.dist)
        train=strict&(d>np.radians(width)*g.radius)
        test=q&strict[w]
        withheld,_=continuous(g,base,target,train)
        i=w[test]
        row=dict(region=name,area=reg.a[q].sum(),confirmed=reg.a[test].sum(),count=len(np.unique(i)))
        for k,x in [('original',g.xyz),('africa',base),('smooth',smooth),('omitted',withheld)]:
            row[k]=np.average(deg(x[i],target[i]),weights=reg.a[test])
        print(row)
        rows.append(row)
    save(OUT/'omitted.csv',rows)


if __name__=='__main__':
    main()
