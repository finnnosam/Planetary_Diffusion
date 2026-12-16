"""Check the extracted Franziskakis et al. 2025 release without modifying its rasters."""
import csv
from hashlib import sha256

import numpy as np
import rasterio as rio
from rasterio.warp import transform

from planet_grid.paths import DATA, OUTPUTS

from scripts.earth_history import read_earth

BASE = DATA/'PANALESIS'/'Franziskakis_et_al_2025_Palaeogeographic_Maps_PANALESIS'
OUT = OUTPUTS/'earth-panalesis-220'
TARGET = 1.3366e18  # m³, published ETOPO reference rounded as in the paper


def table(name, rows):
    with (OUT/(name+'.csv')).open('w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)


def average(z, edges):
    """Exact overlaps of piecewise constant pixels along the last axis."""
    edges = np.clip(edges,0,z.shape[-1])
    idx = np.minimum(edges.astype(int),z.shape[-1]-1)
    start = np.cumsum(z,axis=-1,dtype=float)-z
    integrals = start[...,idx]+z[...,idx]*(edges-idx)
    return np.diff(integrals)/np.diff(edges)


def degrees(src, z):
    # Meridians and parallels are straight in this equal-area projection.
    x,_ = transform('EPSG:4326','ESRI:54034',np.arange(-180,181),np.zeros(361))
    _,y = transform('EPSG:4326','ESRI:54034',np.zeros(181),np.arange(90,-91,-1))
    i = (np.array(x)-src.bounds.left)/src.res[0]
    j = (src.bounds.top-np.array(y))/src.res[1]
    np.testing.assert_allclose([i[0],i[-1],j[0],j[-1]],[0,src.width,0,src.height],atol=.001,rtol=0)
    return average(average(z,i).T,j).T


def etopo():
    """NOAA ETOPO 2022 surface. Average all 30 arc-second cells with latitude weights."""
    result = np.empty((180,360))
    with rio.open(DATA/'etopo_2022_30s_surface.tif') as src:
        assert src.shape==(21600,43200) and tuple(src.bounds)==(-180,-90,180,90)
        for i in range(180):
            y = src.read(1,window=((120*i,120*(i+1)),(0,43200)))
            assert np.isfinite(y).all() and not (y==src.nodata).any()
            w = np.cos(np.radians(90-i-(np.arange(120)+.5)/120))
            result[i] = np.average(y.reshape(120,360,120).mean(2,dtype=float),axis=0,weights=w)
    return result


def inspect(path, summary):
    with rio.open(path) as src:
        assert src.count==1 and src.shape==(1273,4008)
        tag = src.crs.to_string()
        if tag!='ESRI:54034':
            assert tag=='EPSG:4326' and path.name=='raster_final_filled_489.tif'
            print('Mislabeled projection',path.name)
        # The full projected bounds are checked in degrees() on every file.
        assert src.transform.b==src.transform.d==0 and src.transform.e<0<src.transform.a
        z = src.read(1)
        assert np.isfinite(z).all() and not (z==src.nodata).any()
        a = src.res[0]*src.res[1]
        coarse = degrees(src,z)
    h = summary.get('z_full_volume',np.nan)
    sl = summary.get('dSL',np.nan)
    sub = summary.get('subsidence',np.nan)
    volume = -z[z<0].sum(dtype=float)*a
    # Deep ocean has received both terms. This is a diagnostic approximation
    # since the release interpolates adjusted elevations near shorelines.
    # Skip negative h where previously submerged cells have emerged.
    cut = -h
    area = (z<cut).sum()*a if h>=0 else np.nan
    initial = (cut-z[z<cut]).sum(dtype=float)*a if h>=0 else np.nan
    bins = np.bincount(np.rint(z[z>0]).astype(int))
    row = dict(crs=tag,sha256=sha256(z.tobytes()).hexdigest(),pixel_m2=a,minimum=z.min(),maximum=z.max(),
               wet_mkm2=(z<=0).sum()*a/1e12,volume_m3=volume,volume_error_pct=100*(volume/TARGET-1),
               h=h,dSL=sl,subsidence=sub,initial_mkm2=summary.get('initial_area',np.nan)/1e12,
               initial_m3=summary.get('initial_volume',np.nan),
               full_mkm2=summary.get('area_full_volume',np.nan)/1e12,
               inferred_initial_mkm2=area/1e12 if summary else np.nan,
               inferred_initial_m3=initial if summary else np.nan,
               land_mode_m=bins.argmax(),land_mode_pct=100*bins.max()/bins.sum(),
               low_mkm2=((z>0)&(z<=200)).sum()*a/1e12,
               dateline_mean_m=np.abs(z[:,0]-z[:,-1]).mean(),
               adjacent_mean_m=np.abs(np.diff(z,axis=1)).mean())
    return row,coarse


def collect():
    rows,fields = [],{}
    for d in sorted((BASE/'Maps').iterdir()):
        version = d.name[:2]
        with next((BASE/'Sea-level_summaries').glob(f'Sea_level_{version}_*.txt')).open() as f:
            by_age = {}
            for line in csv.DictReader(f,skipinitialspace=True):
                age = int(line['age'])
                assert age not in by_age
                entry = {k:float(v) for k,v in line.items()}
                h = entry['z_full_volume']
                np.testing.assert_allclose([entry['dSL'],entry['subsidence']],h*np.array([2273,1027])/3300)
                by_age[age] = entry
        for path in sorted(d.glob('*.tif'),key=lambda p:int(p.stem.split('_')[-1])):
            age = int(path.stem.split('_')[-1])
            key = f'{version}_{age}'
            assert key not in fields
            row, fields[key] = inspect(path,by_age.pop(age,{}))
            rows.append(dict(version=version,age=age,**row))
        assert not by_age
        print(version,len(rows),'rasters so far')
    table('inventory',rows)
    print('distinct raster hashes',len({r['sha256'] for r in rows}))
    fields['ETOPO'] = etopo()
    fields['PALEOMAP'] = read_earth(0)
    np.savez_compressed(OUT/'maps.npz',**fields)


if __name__ == '__main__':
    OUT.mkdir(exist_ok=True)
    collect()
