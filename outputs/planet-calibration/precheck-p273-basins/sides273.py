"""Recover spatial sampling only for one-sided Seton trench segments."""
from base273 import OUT, np, mf, STAGES, save, read, TIMES, fields, DEPTH
from basins273 import FOCUS
from trenches272 import mask
import pygplates as pg


def main():
    rot = pg.RotationModel(str(OUT/'Seton.rot'))
    feats = pg.FeatureCollection(str(OUT/'Seton.gpml'))
    keys,coeff = fields()
    coeff = coeff[[keys.index(k) for k in FOCUS]]
    with np.load(OUT/'S12-annual.npz') as f:
        data = dict(f)
    segments,rows = [],[]
    for t in np.unique(np.r_[TIMES[:-1],78,79,81,82]):
        resolved,shared = [],[]
        pg.resolve_topologies(feats,rot,resolved,float(t),shared)
        extra,western = [],[]
        for sec in shared:
            if sec.get_feature().get_feature_type()!=pg.FeatureType.gpml_subduction_zone:
                continue
            for ss in sec.get_shared_sub_segments():
                geom = ss.get_resolved_geometry()
                ids = [k.get_feature().get_reconstruction_plate_id() for k in ss.get_sharing_resolved_topologies()]
                name = sec.get_feature().get_name()
                sides = ss.get_overriding_and_subducting_plates(True)
                segments.append(dict(t=t,name=name,km=geom.get_arc_length()*6371,both=sides is not None,
                                     plates=' '.join(map(str,ids))))
                if sides is not None:
                    continue
                arc = geom.to_tessellated(np.radians(.5))
                p = np.array([v.to_xyz() for v in arc.get_points()])
                if len(p)<2:
                    continue
                q = (p[1:]+p[:-1])[np.linalg.norm(np.cross(p[1:],p[:-1]),axis=1)>0]
                q /= np.linalg.norm(q,axis=1)[:,None]
                extra.append(q)
                if 'Western NAM' in name:
                    western.append(q)
        base = data['xyz'][data['t']==t]
        for label,points in [('resolved',[]),('western',western),('all',extra)]:
            _,n,p,w = mask(np.concatenate([base,*points]))
            for band,(lo,hi,_,_) in STAGES.items():
                a = coeff[:,(DEPTH>=lo)&(DEPTH<=hi)].mean(1)
                y = [np.average(mf.synthesis(x,31,p),weights=w) for x in a]
                rows.append(dict(t=t,band=band,case=label,cells=n,**dict(zip(FOCUS,y))))
    save(OUT/'seton-sides.csv',segments)
    save(OUT/'seton-scores.csv',rows)
    score = read(OUT/'annual.csv')
    delta = []
    for band,(_,_,early,late) in STAGES.items():
        for case in ['resolved','western','all']:
            r = [x for x in rows if x['band']==band and x['case']==case and x['t'] in TIMES]
            def avg(times):
                return np.mean([[x[k] for k in FOCUS] for x in r if x['t'] in times],axis=0)
            y = avg(early)-avg(late)
            if case=='resolved':
                old = [float(x['delta']) for x in score if x['model']=='S12' and x['band']==band
                       and x['threshold']=='-inf' and x['radius']=='0']
                np.testing.assert_allclose(y,old,atol=1.e-8)
            delta.append(dict(band=band,case=case,**dict(zip(FOCUS,y))))
    save(OUT/'seton-contrast.csv',delta)


if __name__=='__main__':
    main()
