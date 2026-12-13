"""Global Heat Flow Data Assessment Group et al. (2024), release 2024 v2026.03.

https://doi.org/10.5880/fidgeo.2024.014 (CC BY 4.0). Surface heat flow is also
affected by crustal heat production and groundwater. Use for directional comparisons.
"""
import csv
from io import TextIOWrapper
from zipfile import ZipFile

import numpy as np

from planet_grid.paths import DATA

ARCHIVE = DATA/'IHFC'/'GHFBD-R2024_v.2026-03.zip'


def continental_sites(stream):
    """Return onshore latitude, longitude and parent heat flow (mW/m²) once per parent."""
    for line in stream:
        if line.startswith('q\t'):
            header = line.rstrip('\r\n').split('\t')
            break
    else:
        raise ValueError('Missing IHFC column names')
    sites = {}
    for row in csv.DictReader(stream, fieldnames=header, delimiter='\t'):
        if row['environment'].lower() != '[onshore (continental)]':
            continue
        site = row['ID_parent']
        values = tuple(float(row[k]) for k in ('lat_NS', 'long_EW', 'q'))
        if not site or sites.setdefault(site, values) != values:
            raise ValueError(f'Inconsistent IHFC parent {site!r}')
    a = np.array(list(sites.values()), dtype=float).reshape(-1, 3)
    if not np.isfinite(a).all() or np.any(abs(a[:, :2]) > [90, 180]):
        raise ValueError('Invalid IHFC coordinates or heat flow')
    return a.T


def cell_medians(path=ARCHIVE):
    """Median parent heat flow on 1° cells in crust1_cell order, plus parent counts."""
    with ZipFile(path) as archive, archive.open('IHFC_2024_GHFDB_v.2026.03.txt') as raw:
        lat, lon, q = continental_sites(TextIOWrapper(raw, encoding='latin1', newline=''))
    cell = np.clip((90-lat).astype(int), 0, 179)*360+np.clip((180+lon).astype(int), 0, 359)
    count = np.bincount(cell, minlength=64800)
    median = np.full(64800, np.nan)
    if len(q):
        order = np.argsort(cell)
        median[count > 0] = [np.median(x) for x in np.split(q[order], np.cumsum(count[count > 0])[:-1])]
    return median, count
