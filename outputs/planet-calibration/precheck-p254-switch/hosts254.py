"""Inspect the adjacent network and the rigid approximation on the same stage."""
import numpy as np
import pygplates as pg
from run254 import OUT, PRIOR, R, save, Path, load
from path250 import data, nearest, select, reconstruction
from earth244 import ROOT
from groups248 import centroid

KM = R/1000.


def velocity(rot,k,t,xyz):
    r = rot.get_rotation(float(t-1),int(k),float(t),use_identity_for_missing_plate_ids=False)
    assert r is not None
    pole,angle = r.get_euler_pole_and_angle()
    return np.cross(np.array(pole.to_xyz())*angle,xyz)*KM


def inspect(rot,topo,t,p,n):
    s = pg.TopologicalSnapshot(topo,rot,float(t))
    ds = np.array([-100.,-50.,-20.,-5.,5.,20.,50.,100.])
    points = np.cos(ds[:,None]/KM)*p+np.sin(ds[:,None]/KM)*n
    pts = [pg.PointOnSphere(*q) for q in points]
    types = pg.VelocityDeltaTimeType
    raw = s.get_point_locations(pts)
    with np.load(ROOT/'stages'/f'{t:03}.npz') as f:
        ids = f['ids']
        assert 926 in ids and 301 in ids
        has601 = int(601 in ids)
    for start,kind in [(t+1,types.t_plus_delta_t_to_t),(t,types.t_to_t_minus_delta_t)]:
        vec = s.get_point_velocities(pts,velocity_delta_time_type=kind,earth_radius_in_kms=KM)
        v = {k:velocity(rot,k,start,points) for k in [301,601,926]}
        for i,(q,x,u) in enumerate(zip(points,raw,vec)):
            a,b = x.located_in_resolved_boundary(),x.located_in_resolved_network()
            plate = a or b
            assert plate and u is not None
            feature = plate.get_feature()
            normal = n*np.cos(ds[i]/KM)-p*np.sin(ds[i]/KM)
            real = np.array(u.to_xyz())
            yield dict(t=t,start=start,km=ds[i],type='rigid' if a else 'network',
                       id=feature.get_reconstruction_plate_id(),name=feature.get_name(),rigid601=has601,
                       err301=np.linalg.norm(v[301][i]-real),err601=np.linalg.norm(v[601][i]-real),
                       conv301=(v[926][i]-v[301][i])@normal,conv601=(v[926][i]-v[601][i])@normal,
                       conv_resolved=(v[926][i]-real)@normal)


def main():
    rot,topo = reconstruction()
    ref = data('earth')
    dest = PRIOR/'local-pressure-8-1'
    with np.load(dest/'trench.npz') as f:
        d = dict(f)
    with np.load(dest/'drivers.npz') as f:
        w = f['ans'][:,0]
    i = np.flatnonzero(select(d,(926,301))&(w!=0))
    pts,t = dict(pos=d['pos'][i]),d['burial'][i]
    j,km = nearest(pts,ref,t,select(ref,(926,301)))
    k,dist = nearest(pts,ref,t,ref['donor']==926)
    rows,sites,pairs = [],[],[]
    for host,mask,index in [(601,(km>150)&(dist<=150)&(ref['host'][k]==601),k),(301,km<=150,j)]:
        src,dst = i[mask],index[mask]
        pick = w[src].argmin()
        a,b = src[pick],dst[pick]
        age = int(d['burial'][a])
        lon,lat = centroid(d['pos'][a])
        p,n = ref['pos'][b],ref['direction'][b]
        x,y = centroid(p)
        sites.append(dict(host=host,t=age,lon=lon,lat=lat,rlon=x,rlat=y,
                          km=2*KM*np.arcsin(np.linalg.norm(p-d['pos'][a])/2),speed=d['speed'][a]*1000,
                          ref_speed=ref['speed'][b]*1000,age=d['age'][a],ref_age=ref['age'][b]))
        rows.extend(inspect(rot,topo,age,p,n))
        if host==601:
            # Test the full sequence through delivery, not just the stage
            # at burial. Keep all other properties and geometry unchanged.
            entries = {name:v[src] for name,v in load('local').items()}
            np.testing.assert_array_equal(entries['pos'],d['pos'][src])
            assert (entries['host']==301).all()
            test = dict(entries,host=np.full_like(entries['host'],601))
            paths = [Path('local','both',item,np.zeros(len(src),bool)) for item in (entries,test)]
            for path in paths:
                assert not path.missing.any()
            np.testing.assert_array_equal(paths[0].enter,paths[1].enter)
            delta = np.linalg.norm(paths[0].cross-paths[1].cross,axis=1)
            offsets = 2*KM*np.arcsin(delta/2)
            differences = []
            for t0 in np.unique(d['burial'][src]):
                choose = d['burial'][src]==t0
                differences.append(dict(t=t0,count=choose.sum(),weight=abs(w[src[choose]]).sum(),
                    changed=(offsets[choose]>1.e-6).sum(),mean=offsets[choose].mean(),
                    maximum=offsets[choose].max()))
            save(OUT/'delivery.csv',differences)
        for t0 in np.unique(d['burial'][src]):
            take = d['burial'][src]==t0
            pos = ref['pos'][dst[take]]
            normal = ref['direction'][dst[take]]
            delta = velocity(rot,host,t0+1,pos)-velocity(rot,301,t0+1,pos)
            pairs.append(dict(host=host,t=t0,count=take.sum(),weight=abs(w[src[take]]).sum(),
                motion=np.average(np.linalg.norm(delta,axis=1),weights=abs(w[src[take]])),
                convergence=np.average((delta*normal).sum(1),weights=abs(w[src[take]]))))
    save(OUT/'sites.csv',sites)
    save(OUT/'topology.csv',rows)
    save(OUT/'stages.csv',pairs)
    print(sites)


if __name__=='__main__':
    main()
