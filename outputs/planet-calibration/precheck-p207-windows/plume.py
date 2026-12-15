"""Attribution of an expiring plume's swell and integration of its terminal flux."""
import argparse
from contextlib import contextmanager
import numpy as np
from planet_tectonics.mantle import Mantle
from scripts.earth_event_atlas import coords,save
from scripts.earth_window_branch import simulate
from scripts.earth_window_floor import Depth
from scripts.earth_window_read import Regions
from scripts.earth_windows import OUT,reference


def interval(h,t,dt,p):
    u = max(h['start'],t-dt)
    v = min(h['end'],t)
    f = max(v-u,0.)*1e6
    lip = max(min(v,h['start']+p['lip_duration_myr'])-u,0.)/p['lip_duration_myr']
    return h['flux_m3_yr']*f,h['lip_m3']*lip


def branch(age,end,mode):
    capture = []
    def init(s,h,out):
        r = Regions(s.g)
        m = s.mantle
        g = s.g
        p = m.p
        steady = m.volcanic
        support = m.swells
        advance = m.advance
        expired = []
        def timeline(t,dt):
            expired.clear()
            expired.extend(x for x in m.hotspots if t-dt<x['end']<=t)
            advance(t,dt)
            for x in expired:
                center = coords(x['pos'][None,:])
                disc = p['hotspot_swell_m']*m._disc(x['pos'],p['hotspot_swell_radius_km']*1e3)
                j = int(-t)
                where = r.paths['world'][j]
                for basin,q in r.masks.items():
                    q = q&(r.paths['key'][j]>=0)
                    a = r.a[q]
                    z = disc[where[q]]
                    capture.append(dict(age=j,region=basin,lon=center[0][0],lat=center[1][0],
                        start=x['start'],end=x['end'],volume=interval(x,t,dt,p)[0]/1e9,
                        mean=np.average(z,weights=a),peak=z.max(),area=a[z>100.].sum()))
        def swells(t):
            original = support(t)
            if mode=='hold' and t==1-age:
                for x in expired:
                    original += p['hotspot_swell_m']*m._disc(x['pos'],p['hotspot_swell_radius_km']*1e3)
            return original
        def integrated(t,dt):
            vol = steady(t,dt)
            extra = 0.
            for x in expired:
                w = m._disc(x['pos'],p['hotspot_radius_km']*1e3)
                volume,lip = interval(x,t,dt,p)
                assert lip==0.
                extra = extra+volume*w/(g.area@w)
            expect = sum(sum(interval(x,t,dt,p)) for x in [*m.hotspots,*expired])
            np.testing.assert_allclose(g.area@(vol+extra),expect,rtol=1.e-10)
            s.paid = float(g.area@vol/1e9)
            s.omitted = float(g.area@np.broadcast_to(extra,vol.shape)/1e9)
            return vol+extra if mode=='integrate' else vol
        m.advance = timeline
        m.swells = swells
        m.volcanic = integrated
    depth = Depth(end)
    def observe(s,h,st,row,out):
        depth(s,h,st,row,out)
        row.update(steady_lip=getattr(s,'paid',0.),missing=getattr(s,'omitted',0.))
        if s.t==-end:
            save(out/'expired.csv',capture)
    simulate(f'plume-{age}-{mode}',age,end,initialise=init,after=observe,gates=False,
             keep=(102,101,100),expect=reference() if mode=='control' else None)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('age',type=int)
    p.add_argument('end',type=int)
    p.add_argument('modes',nargs='+',choices=['control','hold','integrate'])
    args=p.parse_args()
    for mode in args.modes:
        branch(args.age,args.end,mode)
