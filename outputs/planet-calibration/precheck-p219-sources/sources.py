"""Reproject site values without changing either the terrain samples or the simulation."""
from pathlib import Path
import hashlib
import sys
from tempfile import TemporaryDirectory
from zipfile import ZipFile

import numpy as np
import pygplates as pg

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'precheck-p217-welds'))
from finish import AGES, BASE, OUT as RUN, distance, grid, history, load, save, selections, strict
from reference import seeds
from planet_grid.paths import DATA, OUTPUTS

OUT = OUTPUTS/'earth-sources-219'
ZIP = DATA/'Cao_etal_2017_BG_Supplement.zip'
PREFIX = ('bg-2017-94-supplement/PresentDay_Palegeog_Matthews2016_Revised_402-2Ma/'
          'Revised_Palegeog_Matthews2016_ModernCoor_402-2Ma_Integrated/')
DIGEST = 'a2ace1de72e77727e4ac0e527a2e3e1aca805853b3a1a1a197409c569733631a'
LAND, MOUNTAIN, SEA, ICE = 1, 2, 4, 8


def classify(cells, xyz):
    """Read the revised modern-coordinate layers. Keep overlaps and ice flags."""
    assert hashlib.sha256(ZIP.read_bytes()).hexdigest() == DIGEST
    points = [pg.PointOnSphere(*p) for p in xyz]
    check = np.arange(0, len(cells), 397)
    masks, spans, plates = {}, {}, {}
    with TemporaryDirectory(dir=OUT) as tmp, ZipFile(ZIP) as archive:
        for name, bit in [('lm',LAND), ('m',MOUNTAIN), ('sm',SEA), ('i',ICE)]:
            for ext in ['shp','dbf','shx','prj']:
                f = Path(tmp)/f'{name}_402_2.{ext}'
                f.write_bytes(archive.read(PREFIX+f.name))
            for feature in pg.FeatureCollection(str(f.with_suffix('.shp'))):
                a = feature.get_shapefile_attributes()
                t = int(a['TIME'])
                key = (int(a['FROMAGE']), int(a['TOAGE']), a['START_ICS'], a['END_ICS'])
                assert spans.setdefault(t,key) == key
                if max(key[2],key[0]) < 0 or min(key[1],key[3]) > 250:
                    continue
                if t not in masks:
                    masks[t] = np.zeros(len(points),np.uint8)
                    plates[t] = np.full(len(points), -1, np.int32)
                for polygon in feature.get_geometries():
                    # A cap smaller than a hemisphere also contains the shorter
                    # great-circle edges and interior. Otherwise test every point.
                    c = np.asarray(polygon.get_boundary_centroid().to_xyz())
                    limit = np.min(polygon.to_xyz_array()@c)
                    keep = xyz@c >= limit-1e-10 if limit>0 else np.ones(len(points),bool)
                    inside = polygon.is_point_in_polygon
                    assert not any(inside(points[j]) for j in check[~keep[check]])
                    ids = [j for j in np.flatnonzero(keep) if inside(points[j])]
                    masks[t][ids] |= bit
                    plate = int(a['PLATEID1'])
                    # A point in several polygons with different reconstruction
                    # IDs cannot be assigned a unique native Matthews position.
                    prev = plates[t][ids]
                    plates[t][ids] = np.where((prev == -1) | (prev == plate), plate, -2)
            print('Sampled',name)
    ages = np.array(sorted(masks))
    flags = np.stack([masks[t] for t in ages])
    np.savez_compressed(OUT/'classes.npz', cells=cells, dates=ages, flags=flags,
                        plates=[plates[t] for t in ages], spans=[spans[t] for t in ages])


if __name__ == '__main__':
    OUT.mkdir(exist_ok=True)
    classify(*seeds())
