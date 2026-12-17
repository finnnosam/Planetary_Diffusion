"""Local plate-boundary geometry for the prescribed Earth driver only.

No reference subduction polarity, ocean ages or named plates are used.
"""
from functools import lru_cache

import numpy as np

from planet_tectonics.contacts import ContactStep, transfer_reads as transfer_reads
from scripts.historical_start import reconstruction


@lru_cache(maxsize=1)
def _inputs():
    return reconstruction()


@lru_cache(maxsize=2)
def lines(age, spacing):
    """Unordered adjacent motions and line samples, in mantle coordinates."""
    import pygplates as pg

    model, features = _inputs()
    resolved, shared = [], []
    pg.resolve_topologies(features, model, resolved, float(age), shared)
    rows = []
    for section in shared:
        feature = section.get_feature()
        kind = feature.get_feature_type()
        if kind not in (pg.FeatureType.gpml_transform, pg.FeatureType.gpml_subduction_zone,
                        pg.FeatureType.gpml_mid_ocean_ridge):
            continue
        for segment in section.get_shared_sub_segments():
            plates = tuple(sorted({p.get_feature().get_reconstruction_plate_id()
                                   for p in segment.get_sharing_resolved_topologies()}))
            if len(plates) != 2:
                continue
            curve = segment.get_resolved_geometry()
            points = np.array([p.to_xyz() for p in curve.to_tessellated(spacing).get_points()])
            if len(points) < 2:
                continue
            mid = points[:-1]+points[1:]
            mid /= np.linalg.norm(mid, axis=1)[:, None]
            rows.append((str(kind), str(feature.get_feature_id()), plates, mid, curve))
    return rows


def attachment(points, curves, rotations):
    """Which of the two rotations transports this very same trench?

    Only accept geometric coincidence (sub-metre tolerance on Earth).
    Ambiguous and migrating segments give no constraint.
    """
    import pygplates as pg

    hits = []
    for rotation in rotations:
        prev = points@rotation
        hits.append(np.array([any(pg.GeometryOnSphere.distance(pg.PointOnSphere(*x), c) < 1.e-7
                                  for c in curves) for x in prev]))
    return np.where(hits[0] == hits[1], -1, hits[1].astype(int))


class Contacts(ContactStep):
    """Resolve prescribed lines and identify the attached side geometrically."""

    def __init__(self, sim, age, primary, rotations, departure, aliases, rule):
        super().__init__(sim, rotations, departure, aliases, junction=rule == 'junction',
                         continuity=rule in ('continuity', 'junction'))
        before = lines(age, self.h/2)
        previous = {}
        for kind, key, pair, xyz, curve in before:
            if kind == 'gpml:MidOceanRidge':
                self.ridges.append(xyz)
            if kind == 'gpml:SubductionZone':
                previous.setdefault(key, []).append(curve)
            if (rule != 'trench' and kind in ('gpml:Transform', 'gpml:SubductionZone')
                    and all(p in primary for p in pair)):
                a, b = (primary[p] for p in pair)
                self.segments.append((a, b, xyz, kind == 'gpml:Transform'))
        if rule != 'transform':
            self._attach(age, primary, previous)

    def _attach(self, age, primary, previous):
        rotations = self.rotations
        for kind, key, pair, xyz, _ in lines(age-1, self.h/2):
            if kind != 'gpml:SubductionZone' or key not in previous or not all(p in primary for p in pair):
                continue
            a, b = (primary[p] for p in pair)
            ra, rb = rotations[a], rotations[b]
            side = attachment(xyz, previous[key], (ra, rb))
            if not (side >= 0).any():
                continue
            motion = np.linalg.norm(xyz@ra-xyz@rb, axis=1)
            reach = self.h+np.maximum(self.h, motion)
            winner = np.choose(side+1, [-1, a, b])
            self.front.setdefault(tuple(sorted((a, b))), []).append(np.column_stack((xyz, winner, reach)))
        self.front = {k: np.vstack(v) for k, v in self.front.items()}
