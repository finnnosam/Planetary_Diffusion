"""K (sixty-fifth pass, journal 87): Earth's rifted-margin production since its supercontinent, for split_rule 'earth'.

EARTH_RIFT_PRODUCTION rows (t Ma, km of rifted margin made per Myr over (t, t+10] Ma, Earth's non-ocean area Mkm^2),
measured on the n = 217 graph from Mueller et al. (2019): at each 10 Myr reconstruction, the continental nodes (no
paleo-age = not ocean) beside ocean floor <= 10 Myr old, leaving out those within 300 km of a subduction zone resolved
from the same plate model with pygplates (their young floor is a back-arc or a young plate at a trench); length =
nodes x graph spacing; floor that young beside a margin was made in the last 10 Myr, so each margin is counted at its
birth, both conjugate sides (outputs/planet-calibration/precheck-p65-towers/earth_rift_production.py). Mean 1,553
km/Myr (7.4 per Mkm^2), 388k km in all; low while Pangea was whole (250-170 Ma), the breakup peak at 160-110 Ma.
The planet's start (a supercontinent) is mapped onto 250 Ma; production is per Mkm^2 of continent, so a planet
with less continent makes proportionally less margin. Runs longer than 250 Myr keep the oldest row before the start
and the youngest after 0 Ma.

EARTH_RIFT_PRODUCTION_FIRST (pass 149, journal 207): the same instrument counting each margin once. A margin node at
t is a repeat if, carried to t + 10 Ma by pyGPlates' TopologicalModel (Mueller et al. 2019 v2.0 rotations, rigid
plates and deforming networks), it lay on floor <= 10 Myr old at t + 10 or within one ring of it; otherwise a first
reading. All 9,140 observations traced; first readings are 71.5% of the table (mean 1,109 km/Myr, 5.29 per Mkm^2):
the table counts margin beside slow or long-lived spreading again in later bins, while a split books each km once
(on the model, first readings are 1.03 x the split rule's booked margin, six-seed median over -150 ... 0 Myr).
(outputs/planet-calibration/precheck-p149-first/earth_first.py; split_rule 'earth' reads it under rift_table 'first')
"""
import numpy as np

EARTH_RIFT_PRODUCTION = (
    (0, 1423, 218.7), (10, 1309, 218.2), (20, 1763, 217.6), (30, 1542, 217.7), (40, 1045, 219.1),
    (50, 2226, 217.9), (60, 1997, 216.3), (70, 1517, 214.9), (80, 2915, 214.0), (90, 680, 211.8),
    (100, 948, 210.5), (110, 2817, 210.2), (120, 3463, 208.7), (130, 2694, 206.7), (140, 3034, 203.8),
    (150, 4308, 203.4), (160, 2311, 202.0), (170, 208, 201.4), (180, 446, 200.2), (190, 569, 201.7),
    (200, 0, 201.3), (210, 0, 199.5), (220, 242, 199.8), (230, 399, 201.6), (240, 977, 197.4))
EARTH_RIFT_PRODUCTION_FIRST = (
    (0, 1185, 218.7), (10, 837, 218.2), (20, 1207, 217.6), (30, 922, 217.7), (40, 616, 219.1),
    (50, 1547, 217.9), (60, 1627, 216.3), (70, 731, 214.9), (80, 2681, 214.0), (90, 455, 211.8),
    (100, 391, 210.5), (110, 1627, 210.2), (120, 2549, 208.7), (130, 1810, 206.7), (140, 2027, 203.8),
    (150, 3199, 203.4), (160, 2290, 202.0), (170, 123, 201.4), (180, 183, 200.2), (190, 569, 201.7),
    (200, 0, 201.3), (210, 0, 199.5), (220, 170, 199.8), (230, 144, 201.6), (240, 833, 197.4))
START_MA = 250.
_PER_MKM2 = {'all': np.array([r[1]/r[2] for r in EARTH_RIFT_PRODUCTION]),     # km / Myr / Mkm^2, index t Ma / 10
             'first': np.array([r[1]/r[2] for r in EARTH_RIFT_PRODUCTION_FIRST])}


def production_per_mkm2(t_since_start_myr, table='all'):
    """Earth's rifted-margin production (km of conjugate margin per Myr per Mkm^2 of continent) at the time since the
    start: Earth's age START_MA - t_since_start, in its 10 Myr bin ((t, t+10] Ma -> row t). table 'all': every
    reading (EARTH_RIFT_PRODUCTION); 'first': each margin once (EARTH_RIFT_PRODUCTION_FIRST)."""
    if table not in _PER_MKM2:
        raise ValueError(f"rift_table {table!r}: 'all' or 'first'")
    per = _PER_MKM2[table]
    ma = START_MA-float(t_since_start_myr)
    i = int(np.clip(np.ceil(ma/10.-1e-9)-1, 0, len(per)-1))
    return float(per[i])
