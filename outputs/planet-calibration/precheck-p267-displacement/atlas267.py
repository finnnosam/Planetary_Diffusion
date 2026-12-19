"""Build an offline atlas from the saved pass 267 fields and their surface source."""
import base64
import json
from pathlib import Path
import zlib

import ducc0
import numpy as np

from score267 import OUT, CODES, Study, DEGREES, name, read, rms, J
from area267 import mf
from earth244 import BASE, PATHS
from planet_grid.fields import equirect_nodes
from planet_grid.paths import DATA
from planet_grid.sphere_graph import CubeSphere
from planet_reviews.atlas_terrain import reduce_grid, terrain
from scripts.earth_history import read_earth, code, COLORS

AGES = list(range(500, -1, -5))
CASES = ('control', 'smooth', 'exchange')
# Symmetric display ranges. Statistics always use full precision coefficients.
LIMITS = dict(relief=800, geoid=100, deep=16)
NEAREST = {385:385.2, 390:390.5}
MAPS = []


def pack(array):
    assert array.shape == (180,360) and array.dtype == np.uint8
    data = zlib.compress(array.tobytes(), 6)
    MAPS.append(base64.b64encode(data).decode('ascii'))
    return len(MAPS)-1


def land(z, age):
    assert np.isfinite(z).all()
    row = terrain(z)
    return dict(map=pack(code(z).astype(np.uint8)), age=age, land=row['land_pct'],
                median=row['median_m'], low=row['bands_pct_land'][0])


def terrain_history():
    # The local input comes from the pass 244 replay with the pass 231 initial state.
    loc = equirect_nodes(CubeSphere(217),720)
    earth, source = [], []
    for age in AGES:
        date = NEAREST.get(age,age)
        earth.append(land(read_earth(date),date))
        if age > 250:
            source.append(None)
            continue
        path = BASE/'250.npz' if age == 250 else PATHS['local']/f'surface-{age}.npz'
        with np.load(path) as f:
            source.append(land(reduce_grid(f['z' if age == 250 else 'raw'][loc],4),age))
    return earth,source


def project(a):
    return ducc0.sht.synthesis_2d(alm=a[None],lmax=31,spin=0,geometry='F1',
                                  ntheta=180,nphi=360,phi0=np.deg2rad(180.5))[0]


def check_projection(a):
    # Compare cell centres on both sides of the seam and equator to the solver.
    i,j = np.array([[0,43,89,90,110,179],[0,87,170,190,322,359]])
    lat,lon = np.deg2rad([89.5-i,j-179.5])
    xyz = np.column_stack([np.cos(lat)*np.cos(lon),np.cos(lat)*np.sin(lon),np.sin(lat)])
    np.testing.assert_allclose(project(a)[i,j],mf.synthesis(a,31,xyz),rtol=1.e-8,atol=1.e-7)


def field(a,kind):
    if kind != 'relief':
        a = a*DEGREES
    z = project(a)
    assert np.isfinite(z).all()
    scaled = np.rint(127*z/LIMITS[kind]).clip(-127,127)
    return pack((127+scaled).astype(np.uint8))


def deep(study,x):
    use = (study.g.z>=1700e3)&(study.g.z<2500e3)
    return x[use].sum(0)/800e3


def snapshot(s,x):
    h = s.g.k.surface(x)[0]/3300.
    n = s.g.k.geoid(x)
    rho = deep(s,x)
    return dict(maps=[field(h,'relief'),field(n,'geoid'),field(rho,'deep')],
                relief=rms(h,1,31),geoid=rms(n),degree2=rms(n,2,2),deep=rms(rho),
                flow=s.flow@x[:,J].real)


def histories(s):
    scores = read(OUT/'scores.csv')
    result = {}
    for case in CASES:
        for code in CODES:
            key = code+'_'+case
            with np.load(name(code,case)) as f:
                x = f['x']
                np.testing.assert_array_equal(f['radii'],s.g.r)
            assert len(x)==100
            if code=='local':
                shared = x[50:].copy()
                # No initial anomalies in the limited, 15 TW contact histories.
                first = [snapshot(s,np.zeros_like(x[0]))]
                first.extend(snapshot(s,v) for v in shared[::-1])
            else:
                np.testing.assert_array_equal(x[50:],shared)
            result[key] = first+[snapshot(s,v) for v in x[49::-1]]
            row, = [r for r in scores if r['code']==code and r['case']==case]
            for metric in ('relief','flow'):
                np.testing.assert_allclose(result[key][-1][metric],
                                           float(row['whole' if metric=='relief' else metric]))
            for metric in ('chambat','nakiboglu'):
                np.testing.assert_allclose(s.score(x[0])[metric],float(row[metric]))
            assert len(result[key])==len(AGES)
            print(key,len(result[key]),flush=True)
    return result


def references(s):
    refs = {}
    for k,a in s.refs.items():
        check_projection(a)
        refs[k] = dict(map=field(a,'geoid'),rms=rms(a))
    for k,x in s.obs.items():
        a = deep(s,x)
        refs[k] = dict(map=field(a,'deep'),rms=rms(a),flow=s.flow@x[:,J].real)
    with np.load(DATA/'historical_geoid/geoid.npz') as f:
        mf0 = {int(t):dict(map=field(a,'geoid'),geoid=rms(a),degree2=rms(a,2,2))
               for t,a in zip(f['age_ma'],f['geoid'],strict=True)}
    assert sorted(mf0)==list(range(0,251,5))
    return refs,[mf0.get(t) for t in AGES]


def build():
    MAPS.clear()
    s = Study()
    earth,source = terrain_history()
    refs,mf0 = references(s)
    payload = dict(ages=AGES,earth=earth,source=source,refs=refs,mf0=mf0,limits=LIMITS,
                   colors=COLORS,hist=histories(s),maps=MAPS,scores=read(OUT/'scores.csv'),
                   regions=[r for r in read(OUT/'regions.csv') if r['band']=='deep' and r['source']=='total'])
    template = Path(__file__).with_name('viewer267.html').read_text(encoding='utf8')
    assert template.count('@@DATA@@')==1
    html = template.replace('@@DATA@@',json.dumps(payload,separators=(',',':'),allow_nan=False))
    (OUT/'index.html').write_text(html,encoding='utf8')
    print(OUT/'index.html',len(MAPS),'grids',len(html),'characters')


if __name__=='__main__':
    build()
