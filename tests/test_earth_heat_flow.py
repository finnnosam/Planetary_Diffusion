from io import StringIO
from zipfile import ZipFile

import numpy as np
import pytest

from planet_earth.heat_flow import cell_medians, continental_sites

ROWS = """# metadata
q\tlat_NS\tlong_EW\tenvironment\tID_parent\tname
50\t1.2\t-10.1\t[onshore (continental)]\tA\t"repeated
parent"
50\t1.2\t-10.1\t[onshore (continental)]\tA\tchild
80\t1.5\t-10.3\t[Onshore (continental)]\tB\tother
35\t1.5\t-10.3\t[offshore (continental)]\tC\tsea
"""


def test_ihfc_cell_counts_parents_once(tmp_path):
    path = tmp_path/'heat.zip'
    with ZipFile(path, 'w') as archive:
        archive.writestr('IHFC_2024_GHFDB_v.2026.03.txt', ROWS)
    median, count = cell_medians(path)
    cell = 88*360+169
    assert count.sum() == count[cell] == 2
    assert median[cell] == 65
    assert np.isfinite(median).sum() == 1


def test_ihfc_disagrees_about_parent():
    with pytest.raises(ValueError, match='Inconsistent'):
        continental_sites(StringIO(ROWS.replace('80', '81').replace('B', 'A')))
