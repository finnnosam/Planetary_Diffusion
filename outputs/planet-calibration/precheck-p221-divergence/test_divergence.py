import csv
import gzip

import numpy as np
import pytest

from events221 import first,neighbour
from locations import OUT
from stages import apply


def test_first_is_zero_based_and_absence_distinct():
    assert first(np.array([[1,0,0],[0,0,1]],bool)).tolist()==[0,-1,1]


def test_inverse_uses_forward_stage_transpose():
    r = np.array([[[0,-1,0],[1,0,0],[0,0,1]]])
    np.testing.assert_array_equal(apply(r,np.array([[0,1,0]])),[[1,0,0]])


def test_neighbour_across_date_line():
    x = np.radians([179,-179,150])
    v = np.stack([np.cos(x),np.sin(x),np.zeros_like(x)],axis=1)
    assert neighbour(v,np.array([True,False,False])).tolist()==[1]


@pytest.mark.skipif(not (OUT/'sites.csv').exists(),reason='Build pass 221 first')
def test_annual_coverage_and_thresholds():
    with (OUT/'sites.csv').open() as f:
        sites = {int(r['site']):r for r in csv.DictReader(f)}
    assert len(sites)==491 and sum(int(r['missing_matthews']) for r in sites.values())==205
    with gzip.open(OUT/'steps.csv.gz','rt') as f:
        rows = csv.DictReader(f)
        for site in sorted(sites):
            info = sites[site]
            gap = float(info['modern_gap'])
            step = []
            for i in range(150):
                r = next(rows)
                assert int(r['site'])==site and int(r['younger'])==i and int(r['older'])==i+1
                assert float(r['gap_young'])==gap
                gap = float(r['gap_old'])
                step.append(r)
            assert gap==float(info['gap150'])
            assert next(i for i,r in enumerate(step) if float(r['defect'])>5)==int(info['first_young'])
            assert next(i+1 for i,r in enumerate(step) if float(r['gap_old'])>250)==int(info['cross250'])
        assert next(rows,None) is None
