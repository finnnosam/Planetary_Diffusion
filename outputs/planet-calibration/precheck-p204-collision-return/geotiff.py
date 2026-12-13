"""Export the corrected present-day prescribed Earth as raw model elevations, including the seafloor."""
from hashlib import sha256
import json

import numpy as np
import rasterio
from rasterio.transform import from_bounds

from planet_grid import cube
from planet_grid.fields import equirect_nodes
from planet_grid.paths import OUTPUTS
from planet_grid.sphere_graph import CubeSphere
from planet_reviews.atlas_terrain import reduce_grid, terrain

SOURCE = OUTPUTS/'earth-motion-198-conserved'
FILE = 'prescribed-earth-0Ma-elevation.tif'
HEIGHT = 720


def check_positions(src, g, nodes):
    """Independently map geographic pixel centres back to nearest indices on the six cube charts."""
    lon = np.deg2rad(src.transform.c+(np.arange(src.width)+.5)*src.transform.a)
    lat = np.deg2rad(src.transform.f+(np.arange(src.height)+.5)*src.transform.e)
    faces = g.node_of_entry.reshape(6, g.n+1, g.n+1)
    for i in range(0, src.height, 60):
        la, lo = np.meshgrid(lat[i:i+60], lon, indexing='ij')
        p = np.stack([np.cos(la)*np.cos(lo), np.cos(la)*np.sin(lo), np.sin(la)], axis=-1)
        face, y, x = cube.coordinates(p, g.n)
        expected = faces[face, np.floor(y+.5).astype(int), np.floor(x+.5).astype(int)]
        np.testing.assert_array_equal(nodes[i:i+60], expected)


def export(folder):
    folder.mkdir(exist_ok=True, parents=True)
    path = SOURCE/'forced'/'000.npz'
    comparison = json.loads((SOURCE/'comparison'/'metrics.json').read_text())
    assert comparison['forced_folder'] == 'forced' and comparison['coverage']['unread_carried'] == 2
    record = json.loads((SOURCE/'forced'/'history.jsonl').read_text().splitlines()[-1])
    with np.load(path) as data:
        assert data['time_myr'] == record['t'] == 0.
        z = data['elevation_m']
    g = CubeSphere(217)
    assert z.dtype == np.float32 and z.shape == (g.size,) and np.isfinite(z).all()
    assert float(z.max()) == record['peak'] and z.min() < 0. < z.max()
    # Use the atlas sampling grid *before* the 4x4 display reduction.
    nodes = equirect_nodes(g, HEIGHT)
    assert np.unique(nodes).size == g.size
    pixels = z[nodes]
    out = folder/FILE
    transform = from_bounds(-180., -90., 180., 90., 2*HEIGHT, HEIGHT)
    digest = sha256(path.read_bytes()).hexdigest()
    with rasterio.open(out, 'w', driver='GTiff', height=HEIGHT, width=2*HEIGHT, count=1,
                       crs='EPSG:4326', transform=transform, dtype='float32', tiled=True,
                       blockxsize=256, blockysize=256, compress='deflate', predictor=3) as dst:
        dst.write(pixels, 1)
        dst.set_band_description(1, 'Elevation relative to model sea level (m)')
        dst.set_band_unit(1, 'm')
        dst.update_tags(AREA_OR_POINT='Area', MODEL='Planetary Diffusion', MOTION='Prescribed',
                        AGE_MA='0', SOURCE=f'{SOURCE.name}/forced/{path.name}', SOURCE_SHA256=digest,
                        SOURCE_GRID='CubeSphere n=217', SAMPLING='Nearest cube chart index at pixel centre',
                        VERTICAL_REFERENCE='Model sea level. Negative elevations include bathymetry.',
                        SEA_LEVEL_ON_MODEL_DATUM_M=str(record['sea']),
                        TIFFTAG_IMAGEDESCRIPTION='Simulated present-day Earth under prescribed plate motion')
    with rasterio.open(out) as src:
        actual = src.read(1)
        assert src.crs.to_epsg() == 4326 and src.transform == transform
        assert tuple(src.bounds) == (-180., -90., 180., 90.) and src.res == (.25, .25)
        assert src.count == 1 and src.units == ('m',) and src.dtypes == ('float32',)
        assert src.nodata is None and src.read_masks(1).min() == 255
        assert src.tags()['SOURCE_SHA256'] == digest and src.tags()['AREA_OR_POINT'] == 'Area'
        check_positions(src, g, nodes)
        np.testing.assert_array_equal(actual, pixels)
        assert terrain(reduce_grid(actual, 4)) == comparison['terrain']['1']['0'][2]['raw']
        print(out, src.shape, src.crs, 'nodes', g.size, 'min/max m', actual.min(), actual.max())
    return out.name


if __name__ == '__main__':
    export(OUTPUTS/'planet-progress-204')
