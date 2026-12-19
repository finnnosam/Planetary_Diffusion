"""Link the largest older drivers to dated reconstructed plate names and sites."""
from history268 import np,OUT,save
from older261 import em,pg
from area267 import inputs


def younger():
    from path250 import reconstruction
    model,features = reconstruction()
    rows = []
    for t,pairs in [(220,[(505,301)]),(210,[(505,301)]),
                    (170,[(530,301),(902,101),(919,701),(926,380)]),
                    (140,[(534,529),(530,301)]),(80,[(53401,529)]),(15,[(911,201)])]:
        snap = pg.TopologicalSnapshot(features,model,float(t))
        names = {}
        for section in snap.get_resolved_topologies():
            feature = section.get_feature()
            names.setdefault(feature.get_reconstruction_plate_id(),set()).add(feature.get_name())
        for a,b in pairs:
            for code in ('earth','local'):
                d = inputs(code)
                use = (d['donor']==a)&(d['host']==b)&(d['burial']==t)&(d['mass']>0.)
                if not use.any():
                    continue
                w = d['mass'][use]
                v = d['pos'][use]
                x,y,z = w@v/w.sum()
                label = ' / '.join(sorted(names.get(a,[])))
                rows.append(dict(code=code,age=t,donor=a,host=b,names=label,samples=len(w),
                        kg=w.sum(),lat=np.average(np.degrees(np.arcsin(v[:,2])),weights=w),
                        lon=np.degrees(np.arctan2(y,x)),speed=np.average(d['speed'][use],weights=w)*1000))
    save(OUT/'recent.csv',rows)
    # Check total thermal input for the strongest discordant young plate pair.
    rows = []
    for code in ('local','earth'):
        d = inputs(code)
        for low,high in [(200,250),*((t,t+1) for t in range(200,250))]:
            use = (d['donor']==505)&(d['host']==301)&(d['burial']>=low)&(d['burial']<high)
            rows.append(dict(code=code,low=low,high=high,kg=d['mass'][use].sum(),
                             km2=d['area'][use].sum()/1.e6,count=use.sum()))
    save(OUT/'trench505.csv',rows)


def main():
    with np.load(OUT.parent/'earth-inheritance-248/prior.npz') as f:
        d = dict(f)
    model = pg.RotationModel(str(em.FILES/'optimisation/1000_0_rotfile_MantleOpt.rot'))
    features = [pg.FeatureCollection(str(p)) for p in sorted((em.FILES/'Topologies').glob('*.gpml'))]
    rows = []
    for t in [280,320,350,380,425,475]:
        snap = pg.TopologicalSnapshot(features,model,float(t))
        names = {}
        for section in snap.get_resolved_topologies():
            f = section.get_feature()
            names.setdefault(f.get_reconstruction_plate_id(),set()).add(f.get_name())
        for a,b in [(919,701),(9013,430),(902,430),(9009,401),(902,101),(926,9014)]:
            use = (d['donor']==a)&(d['host']==b)&(d['stage']==t)&(d['mass']>0.)
            if not use.any():
                continue
            w = d['mass'][use]
            p = d['pos'][use]
            direction = w@p/w.sum()
            x,y,z = direction
            lat = np.degrees(np.arcsin(p[:,2]))
            def name(k):
                return ' / '.join(sorted(names.get(k,[])))
            rows.append(dict(age=t,donor=a,host=b,slab=name(a),over=name(b),samples=len(w),
                             kg=w.sum(),lat=np.average(lat,weights=w),south=lat.min(),north=lat.max(),
                             lon=np.degrees(np.arctan2(y,x)),norm=np.linalg.norm(direction),
                             speed=np.average(d['speed'][use],weights=w)*1000,
                             floor=np.average(d['age'][use],weights=w)))
    save(OUT/'sites.csv',rows)


if __name__=='__main__':
    main()
    younger()
