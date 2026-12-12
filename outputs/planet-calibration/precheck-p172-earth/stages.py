"""Inventory reconstructed boundary and motion coverage, without moving a simulated world."""
import json

import numpy as np
import pygplates as pg

from planet_grid.paths import DATA, OUTPUTS
from scripts.earth_drift import points, RADIUS


def main():
    name = 'Muller_etal_2019_PlateMotionModel_v2.0_Tectonics_Updated'
    src = DATA/'Muller2019'/name/name/'SimplifiedFiles'
    model = pg.RotationModel(str(src/'Muller_etal_2019_CombinedRotations.rot'))
    features = pg.FeatureCollection(str(src/'Muller_etal_2019_PlateBoundaries_DeformingNetworks.gpmlz'))
    path = OUTPUTS/'earth-checks-172'
    path.mkdir(exist_ok=True)
    samples = [pg.PointOnSphere(*x) for x in points(2400)]
    rows = []
    old = None
    for t in range(250, -1, -1):
        resolved = []
        pg.resolve_topologies(features, model, resolved, float(t))
        rigid = [r for r in resolved if isinstance(r, pg.ResolvedTopologicalBoundary)]
        ids = {int(r.get_feature().get_reconstruction_plate_id()) for r in rigid}
        row = dict(age=t, ids=sorted(ids), rigid=len(rigid), networks=len(resolved)-len(rigid))
        if old is not None:
            row.update(appeared=sorted(ids-old), disappeared=sorted(old-ids))
        old = ids
        if t:
            rotations = {k: model.get_rotation(t-1., k, float(t), use_identity_for_missing_plate_ids=False)
                         for k in ids}
            row.update(missing=[k for k, v in rotations.items() if v is None])
            part = pg.PlatePartitioner(rigid, model, pg.SortPartitioningPlates.by_partition_type_then_plate_area)
            speed = []
            for x in samples:
                hit = part.partition_point(x)
                if hit is None:
                    continue
                rot = rotations[hit.get_feature().get_reconstruction_plate_id()]
                if rot is not None:
                    d = np.linalg.norm(np.subtract((rot*x).to_xyz(), x.to_xyz()))
                    speed.append(2*RADIUS*np.arcsin(.5*d)/10)  # km/Myr to cm/yr
            row.update(coverage=len(speed)/len(samples), speed_cm_yr=np.percentile(speed, [10, 50, 90]).tolist())
        rows.append(row)
        if t % 25 == 0:
            print(t, len(ids), row['networks'], row.get('coverage'), row.get('speed_cm_yr'), flush=True)
    (path/'stages.json').write_text(json.dumps(rows, indent=2, allow_nan=False))


if __name__ == '__main__':
    main()
