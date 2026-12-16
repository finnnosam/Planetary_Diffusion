"""Map common modern inland points with each model's own plate IDs."""
import numpy as np
import pygplates as pg

from branch import write, OUT
from planet_grid.paths import DATA
from scripts.earth_frame import atlas_path, _rotation, reference_rotation
from scripts.historical_start import reconstruction

SITES = {'Iberia': (40, -4), 'North China': (38,112), 'South China': (27,111),
         'East Antarctica': (-76,110), 'Australia': (-25,134), 'South America': (-12,-55)}


def distance(u, v):
    return 6371*np.arccos(np.clip(u@v, -1, 1))


def run():
    OUT.mkdir(exist_ok=True)
    atlas = atlas_path('smooth')
    m, _ = reconstruction()
    p = pg.RotationModel(str(atlas/'PALEOMAP_PlateModel.rot'))
    static, = DATA.glob('Muller2019/*v2.0*/**/*StaticPlatePolygons.gpmlz')
    maps = [pg.PlatePartitioner(pg.FeatureCollection(str(path)), model, 0.)
            for path, model in [(static, m), (atlas/'PALEOMAP_PlatePolygons.gpml', p)]]
    r = reference_rotation(m, p, 150)
    rows = []
    for name, (lat, lon) in SITES.items():
        pt = pg.PointOnSphere(lat, lon)
        i, j = [model.partition_point(pt).get_feature().get_reconstruction_plate_id() for model in maps]
        a = _rotation(m, i, 150)@pt.to_xyz()
        b = _rotation(p, j, 150)@pt.to_xyz()
        aligned = r.T@b
        row = dict(site=name, lat=lat, lon=lon, muller=i, atlas=j, raw=distance(a,b),
                   residual=distance(a,aligned), m_lat=np.degrees(np.arcsin(a[2])),
                   raw_lat=np.degrees(np.arcsin(b[2])), aligned_lat=np.degrees(np.arcsin(aligned[2])))
        print(name,i,j,*(round(row[k],1) for k in ('raw','residual','m_lat','raw_lat','aligned_lat')))
        rows.append(row)
    write('markers.csv', rows)


if __name__ == '__main__':
    run()
