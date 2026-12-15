"""Sample the same-age source geometry independently of the driver's label fill."""
import numpy as np

from planet_grid.paths import OUTPUTS
from scripts.earth_drift import AGES
from scripts.earth_stages import inputs

OUT = OUTPUTS/'earth-boundaries-212'
RUN = OUTPUTS/'earth-response-211'
MODES = ('measured', 'bounded', 'physical')


def build():
    import pygplates as pg

    folder = OUT/'reference'
    folder.mkdir(exist_ok=True, parents=True)
    g, points, model, features = inputs()
    for age in AGES:
        res, shared = [], []
        pg.resolve_topologies(features, model, res, float(age), shared)
        rows = []
        for section in shared:
            kind = section.get_feature().get_feature_type()
            tag = 1 if kind == pg.FeatureType.gpml_subduction_zone else 2 if kind == pg.FeatureType.gpml_mid_ocean_ridge else 0
            for s in section.get_shared_sub_segments():
                ids = {r.get_feature().get_reconstruction_plate_id() for r in s.get_sharing_resolved_topologies()
                       if isinstance(r, pg.ResolvedTopologicalBoundary)}
                if len(ids) < 2:
                    continue
                p = s.get_resolved_geometry().to_tessellated(15000/g.radius).to_xyz_array()
                a, b = p[:-1], p[1:]
                mid = (a+b)/np.linalg.norm(a+b, axis=1)[:, None]
                km = 2*np.arcsin(np.linalg.norm(a-b, axis=1)/2)*g.radius/1000
                rows.append(np.column_stack((mid, km, np.full(len(km), tag))))
        data = np.concatenate(rows)
        fields = {}
        if age in (250, 0, 100):
            snapshot = pg.TopologicalSnapshot(features, model, float(age))
            raw = np.full(g.size, -1, np.int32)
            for i, loc in enumerate(snapshot.get_point_locations(points)):
                rigid = loc.located_in_resolved_boundary()
                if rigid:
                    raw[i] = rigid.get_feature().get_reconstruction_plate_id()
            fields['owner'] = raw
            if age == 100:
                with np.load(RUN/'measured/stages/100.npz') as z:
                    np.testing.assert_array_equal(raw, z['owner'])
        np.savez_compressed(folder/f'{age:03}.npz', lines=data[data[:, 3] > 0], **fields)
        print(age, len(data), round(data[:, 3].sum()), flush=True)


if __name__ == '__main__':
    build()
