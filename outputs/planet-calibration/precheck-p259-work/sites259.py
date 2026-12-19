"""Dated admission sites and present-day slab and plume temperature checks."""
import hashlib
import io
import zipfile
from xml.etree import ElementTree as ET
import numpy as np
from audit259 import OUT,DATA,base,L,CODES,KEYS,path,save,sites,thermal
from run258 import prior
from phase259 import cap

DIGEST = {7:'74f0d651835ce5cbac249fb37e00283a47cd0cce2b61a24ed118457feccfe0b6',
          8:'4e3523e19634263952b9731847c0752efd85b0d253c714b047038e34f66506b0'}


def tables():
    for number in (7,8):
        raw = (DATA/f'historical_geoid/dong{number}.xlsx').read_bytes()
        assert hashlib.sha256(raw).hexdigest()==DIGEST[number]
        with zipfile.ZipFile(io.BytesIO(raw)) as book:
            items = ET.fromstring(book.read('xl/sharedStrings.xml'))
            strings = [''.join(i.itertext()) for i in items]
            rows = ET.fromstring(book.read('xl/worksheets/sheet1.xml')).findall('.//{*}row')
        for i,r in enumerate(rows):
            values = []
            for c in r.findall('{*}c'):
                a = c.findtext('{*}v')
                values.append(strings[int(a)] if c.get('t')=='s' else a)
            if number==7 and (2<=i<48 or 51<=i<55):
                # S4 has the latitude and longitude headings interchanged.
                name,lon,lat,temp = values[:4]
                kind = 'slab'
                phase = 'spinel' if i<48 else 'akimotoite'
            elif number==8 and (2<=i<20 or 23<=i<31):
                name,lat,lon,_,temp = values[1:6]
                kind = 'plume'
                phase = 'spinel' if i<20 else 'garnet'
            else:
                continue
            assert abs(float(lat))<=90 and abs(float(lon))<=360
            yield dict(name=name,lon=float(lon),lat=float(lat),kelvin=float(temp),kind=kind,phase=phase)


def main():
    ref = list(tables())
    assert len(ref)==76
    g = base.Thermal(48,1,L)
    lat = np.pi/2-(np.arange(g.n)+.5)*g.delta
    lon = np.arange(2*g.n)*g.delta
    grid = np.stack([np.outer(np.cos(lat),np.cos(lon)),np.outer(np.cos(lat),np.sin(lon)),
                     np.outer(np.sin(lat),np.ones_like(lon))],axis=-1).reshape(-1,3)
    a,b = np.radians([[r[k] for r in ref] for k in ('lon','lat')])
    pos = np.stack([np.cos(b)*np.cos(a),np.cos(b)*np.sin(a),np.sin(b)],axis=1)
    idx = g.bin(pos)
    nearby = (pos@grid.T)>=np.cos(np.radians(10))
    w,z = sites()
    j = np.argmax(pos@w.T,axis=1)
    distance = np.degrees(np.arccos((w[j]*pos).sum(1)))
    fields = np.load(OUT/'responses.npz')
    locations,crossings = [],[]
    for code in CODES:
        with np.load(prior(code,48)/'source.npz') as src:
            entry = src['enter']
            marked = {}
            for pair,t in [((902,101),100),((926,301),75),((901,301),0)]:
                m = (src['donor']==pair[0])&(src['host']==pair[1])
                if pair[0]==902:
                    m &= (src['burial']>=100)&(src['burial']<125)
                m &= abs(entry-t)<=2.5
                assert m.any()
                marked[pair,t] = src['cross'][m],src['mass'][m],src['burial'][m]
        for key in KEYS:
            y = fields[code+'-'+key]
            with np.load(path(code,key)) as f:
                cold = f['free']+f['upper']
            values = cold[0][idx]
            prediction = cap(y[0,2],w)
            for k,r in enumerate(ref):
                region = cold[0].ravel()[nearby[k]]
                locations.append(dict(code=code,key=key,**r,estimated_cold=1950-r['kelvin'],
                                      local_K=values[k],peak_K=region.max(),least_K=region.min(),
                                      distance_deg=distance[k],observed=z[j[k]]-z.mean(),
                                      modeled=prediction[j[k]]-prediction.mean()))
            for (pair,t),(pts,mass,burial) in marked.items():
                center = np.average(pts,axis=0,weights=mass)
                center /= np.linalg.norm(center)
                i = t//5
                temp = cold[i][g.bin(pts)]
                def mean(v):
                    return np.average(v,weights=mass)
                crossings.append(dict(code=code,key=key,plate=pair[0],age=t,count=len(mass),
                                      burial=mean(burial),cold=mean(temp),over350=mean(temp>350),
                                      lon=np.degrees(np.arctan2(center[1],center[0])),
                                      lat=np.degrees(np.arcsin(center[2])),
                                      thermal=mean(cap(thermal(g,cold[i]),pts)),
                                      depth=mean(cap(y[i,2],pts))))
    save(OUT/'sites.csv',locations)
    save(OUT/'crossings.csv',crossings)


if __name__=='__main__':
    main()
