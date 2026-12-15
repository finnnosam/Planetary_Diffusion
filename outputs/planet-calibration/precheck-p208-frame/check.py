"""Check the 250 Ma sampling frame without fitting to any elevations."""
import json
import numpy as np
import pygplates as pg

from planet_grid.paths import DATA, OUTPUTS
from planet_grid.sphere_graph import CubeSphere
from scripts.earth_windows import ROOT
from scripts.earth_history import read_earth
from scripts.earth_relief import sample
from scripts.historical_start import reconstruction

OUT = OUTPUTS/'earth-frame-208'
ATLAS = DATA/'ScoteseAtlas208'
SITES = {701:(5,20), 101:(50,-100), 201:(-10,-55), 301:(53,34),
         501:(22,79), 801:(-26,135), 802:(-76,110)}


def matrix(model, k, age=250):
    r = model.get_rotation(float(age), k, use_identity_for_missing_plate_ids=False)
    if r is None:
        raise ValueError(f'Missing rotation for {k} at {age} Ma')
    return np.column_stack([(r*pg.PointOnSphere(*x)).to_xyz() for x in np.eye(3)])


def main():
    m, _ = reconstruction()
    p = pg.RotationModel(str(ATLAS/'PALEOMAP_PlateModel.rot'))
    part = pg.PlatePartitioner(pg.FeatureCollection(str(ATLAS/'PALEOMAP_PlatePolygons.gpml')), p, 0.)
    tie = matrix(p,701)@matrix(m,701).T
    g = CubeSphere(217)
    with np.load(ROOT/'initial.npz') as d:
        c = np.isnan(d['ages'])
    dem = read_earth(250)
    coord = {}
    for k,(lat,lon) in SITES.items():
        site = pg.PointOnSphere(lat,lon)
        assert part.partition_point(site).get_feature().get_reconstruction_plate_id()==k
        xyz = site.to_xyz()
        coord[k] = matrix(m,k)@xyz, matrix(p,k)@xyz
    rows = {}
    for name,r in [('original',np.eye(3)),('africa',tie),('reverse',tie.T)]:
        residual = {k:float(np.degrees(np.arccos(np.clip(y@r@x,-1,1)))) for k,(x,y) in coord.items()}
        z = sample(dem,g.xyz@r.T)
        row = dict(angle_deg=np.degrees(np.arccos((np.trace(r)-1)/2)), residual_deg=residual,
                   dry_ocean=g.area[(z>0)&~c].sum()/1e12, deep_cont=g.area[(z< -2000)&c].sum()/1e12,
                   matrix=r.tolist())
        print(name,row)
        rows[name] = row
    OUT.mkdir(exist_ok=True)
    (OUT/'check.json').write_text(json.dumps(rows,indent=2))


if __name__=='__main__':
    main()
