"""Build the historical Earth references locally with python -m scripts.geoid_history.

Requires h5py for the original HDF5 snapshots. No downloaded code is run.
"""
import csv
import io
import zipfile
from xml.etree import ElementTree as ET

import ducc0
import numpy as np

from planet_grid.paths import DATA
from planet_reviews.mantle_flow_earth import real_to_alm
from planet_tectonics import mantle_flow as mf
from scripts.fetch_geoid_history import AGES, KINDS, ROOT

L = 31
LAT = np.arange(-89.75, 90., .25)
LON = np.arange(-179.875, 180., .25)


def save(name, rows):
    rows = list(rows)
    with (ROOT/name).open('w', newline='', encoding='utf8') as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)


def coefficients(grid):
    # Fejer type 2 has no polar rings. Input is ordered south to north,
    # with the first longitude at a half-cell offset from the antimeridian.
    return ducc0.sht.analysis_2d(map=np.ascontiguousarray(grid[None, ::-1]),
                                spin=0, lmax=L, geometry='F2', phi0=np.radians(LON[0]))[0]


def geoid(kind, age):
    import h5py
    with h5py.File(ROOT/'MF0'/kind/f'{kind}_{age:04d}.h5') as src:
        for k, value in {'Time (Myr)': -age, 'Case': 'MF0', 'Model': 'MF',
                         'Unit': 'm', 'Correction': 'None'}.items():
            if src.attrs[k] != value:
                raise ValueError((kind, age, k, src.attrs[k]))
        for key, target in [('latitude', LAT), ('longitude', LON)]:
            np.testing.assert_allclose(src[key][:], target, atol=1.e-9, rtol=0.)
        grid = src['data'][:]
        if grid.shape != (len(LAT), len(LON)) or not np.isfinite(grid).all():
            raise ValueError(f'Invalid grid for {kind} at {age} Ma')
    return coefficients(grid)


def reference(correction):
    path = DATA/'mantle'/f'egm2008-hc-geoid.{correction}.ab'
    return real_to_alm(np.loadtxt(path, skiprows=1), L)


def comparison(a, b):
    def norm2(x):
        return mf.spectrum(x, L)[2:9].sum()
    aa, bb, err = norm2(a), norm2(b), norm2(a-b)
    return dict(correlation=(aa+bb-err)/(2*np.sqrt(aa*bb)),
                amplitude_ratio=np.sqrt(aa/bb), variance_reduction=1-err/bb)


def grids():
    series, rows, modern = {}, [], []
    for kind in KINDS:
        samples = []
        for age in AGES:
            a = geoid(kind, age)
            samples.append(a)
            power = mf.spectrum(a, L)
            rows.append(dict(age_ma=age, model=kind, interpolated=kind=='geoid_nolvv' and age==190,
                             rms_2_8_m=np.sqrt(power[2:9].sum()),
                             **{f'rms_l{i}_m': np.sqrt(power[i]) for i in range(2, L+1)}))
            if age == 0:
                for key in ('chambat.31', 'nakiboglu'):
                    modern.append(dict(model=kind, correction=key, **comparison(a, reference(key))))
        series[kind] = np.stack(samples)
    # Frasson et al. report the 190 Ma no-LVV map as a linear interpolation.
    left, mid, right = series['geoid_nolvv'][AGES.index(185):AGES.index(195)+1]
    np.testing.assert_allclose(mid, (left+right)/2, atol=1.e-9, rtol=0.)
    np.savez(ROOT/'geoid.npz', age_ma=np.array(AGES), degree=mf.alm_l(L), order=mf.alm_m(L),
             geoid_nolvv_interpolated=np.array(AGES)==190, **series)
    save('spectrum.csv', rows)
    save('modern.csv', modern)


def workbook(book):
    """Read named worksheets in the archived workbook, retaining missing cells."""
    strings = [''.join(v.itertext()) for v in ET.fromstring(book.read('xl/sharedStrings.xml'))]
    sheets = ET.fromstring(book.read('xl/workbook.xml')).findall('.//{*}sheet')
    for i, sheet in enumerate(sheets, 1):
        name = sheet.get('name')
        if name not in ('TPWPs', 'V23_int', 'V23_int_5'):
            continue
        xml = ET.fromstring(book.read(f'xl/worksheets/sheet{i}.xml'))
        rows = []
        for row in xml.findall('.//{*}row'):
            cells = {}
            for c in row.findall('{*}c'):
                value = c.findtext('{*}v')
                if value is not None:
                    col = c.get('r').rstrip('0123456789')
                    cells[col] = strings[int(value)] if c.get('t') == 's' else float(value)
            if cells:
                rows.append(cells)
        header = rows[0]
        yield name, [{header[k]: v for k, v in row.items()} for row in rows[1:]]


def xyz(lon, lat):
    a, b = np.radians([lon, lat])
    return np.array([np.cos(a)*np.cos(b), np.sin(a)*np.cos(b), np.sin(b)])


def north_pole(apwp, rotation):
    # Input is the South African apparent south pole. The file maps mantle
    # (1000) to South Africa (701), so invert that rotation and take the antipode.
    pole = -xyz(apwp['lon'], apwp['lat'])
    axis, angle = rotation
    return (pole*np.cos(angle) - np.cross(axis, pole)*np.sin(angle)
            + axis*(axis@pole)*(1-np.cos(angle)))


def polar_wander():
    with zipfile.ZipFile(ROOT/'vaes.zip') as z:
        def read(name):
            return z.read(next(key for key in z.namelist() if key.endswith('/'+name)))
        with zipfile.ZipFile(io.BytesIO(read('input_APWP.xlsx'))) as book:
            tables = dict(workbook(book))
        rotations = {}
        for line in read('GAPWAP_plate_circuit_M22.rot').decode().splitlines():
            if line.startswith('1000'):
                _, t, lat, lon, angle, fixed = map(float, line.split('!')[0].split())
                if fixed != 701:
                    raise ValueError('Unexpected anchor')
                rotations[t] = xyz(lon, lat), np.radians(angle)
        (ROOT/'torsvik2014.csv').write_bytes(read('rates_T14.csv'))
    raw = tables['TPWPs']
    rows = []
    for key in ('M22', 'M93', 'D12', 'T08', 'D12_TPWP'):
        path = [r for r in raw if 'lat_'+key in r]
        np.testing.assert_array_equal([r['age'] for r in path], np.arange(0, 321 if key=='M22' else 121, 10))
        for r in path:
            rows.append(dict(series=key, age_ma=int(r['age']), north_lon_deg=r['lon_'+key],
                             north_lat_deg=r['lat_'+key], apwp_p95_deg='' if key=='D12_TPWP' else r['P95']))
    save('tpw_10myr.csv', rows)
    for r, ap in zip(raw, tables['V23_int'], strict=True):
        np.testing.assert_equal(r['age'], ap['age'])
        np.testing.assert_allclose(north_pole(ap, rotations[r['age']]),
                                   xyz(r['lon_M22'], r['lat_M22']), rtol=0., atol=1.e-10)
    rows = []
    for r in tables['V23_int_5']:
        x, y, z = north_pole(r, rotations[r['age']])
        rows.append(dict(age_ma=int(r['age']), north_lon_deg=np.degrees(np.arctan2(y, x)) if r['age'] else 0.,
                         north_lat_deg=np.degrees(np.arctan2(z, np.hypot(x, y))), apwp_p95_deg=r['P95']))
    np.testing.assert_array_equal([r['age_ma'] for r in rows], np.arange(0, 321, 5))
    save('tpw_m22_5myr.csv', rows)


def antarctic():
    """Approximate readout of Fig. 4A at the plotted dates, to whole metres."""
    from PIL import Image
    with Image.open(ROOT/'41598_2025_28606_Fig4_HTML.jpg') as image:
        if image.size != (770, 587):
            raise ValueError('Check plot coordinates before reading changed image')
        rgb = np.asarray(image, float)
    rows = []
    for age in range(0, 71, 5):
        # Calibrated on the original axes from 70 to 0 Ma, 0 to -100 m.
        x = round(372.5-324.25*age/70)
        strip = rgb[120:261, x-1:x+2]
        colour = (strip[:,:,2]-strip[:,:,0]).mean(axis=1)
        if colour.max() < 50 or colour.min() > -50:
            raise ValueError(f'Missing trace at {age} Ma')
        present, global_min = [round(-(115+int(i))/2.55) for i in (colour.argmax(), colour.argmin())]
        if global_min > present:
            raise ValueError('Check trace order')
        rows.append(dict(age_ma=age, fixed_location_approx_m=present, global_minimum_approx_m=global_min))
    save('antarctic_fig4a_approx.csv', rows)


def flooding():
    rows = []
    with zipfile.ZipFile(ROOT/'domeier.zip') as archive:
        for age in range(0, 321, 10):
            key = f'TPW_inversion-master/obs_grids/{age}_Ma.csv'
            with io.TextIOWrapper(archive.open(key), encoding='utf8') as stream:
                cells = list(csv.DictReader(stream))
            ids = [r['name'] for r in cells]
            if len(set(ids)) != len(ids) or not cells:
                raise ValueError(f'Invalid H3 identifiers at {age} Ma')
            coords = np.array([[r['lat'],r['lon']] for r in cells], float)
            flags = np.array([[r['in_margin'],r['in_basin']] for r in cells])
            values = np.array([r['state'] for r in cells])
            if (not (np.abs(coords) <= [90,180]).all() or not np.isin(values, ['0','1']).all()
                    or not np.isin(flags, ['True','False']).all()):
                raise ValueError(f'Invalid cell at {age} Ma')
            mask = (flags=='True').any(axis=1)
            rows.append(dict(age_ma=age, file=key, cells=len(ids), submerged=sum(values=='0'),
                             exposed=sum(values=='1'), margin_or_basin=sum(mask)))
    save('flooding_index.csv', rows)


if __name__ == '__main__':
    polar_wander()
    flooding()
    antarctic()
    grids()
