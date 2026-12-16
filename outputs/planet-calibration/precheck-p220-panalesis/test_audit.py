"""Tests of area overlap, native repeated values, and published output consistency."""
import csv
import numpy as np
import pytest

from audit import OUT, average
from levels import peak


def test_average():
    z = np.array([[2.,4.,1.],[1.,1.,1.]])
    edges = np.array([0,.25,1.5,2.5,3.])
    result = average(z,edges)
    np.testing.assert_allclose(result[0],[2,2.8,2.5,1])
    np.testing.assert_allclose(result@np.diff(edges),z.sum(axis=1))


def test_peak_counts_exact_values():
    x = np.array([-500,-500,-500,-500,-5.1,-5.1,-5.2,220])
    level, repeated, band = peak(x,.5)
    assert level==-5.1 and repeated==1 and band==1.5


@pytest.mark.skipif(not (OUT/'inventory.csv').exists(),reason='Generate pass 220 outputs first')
def test_report():
    def read(name):
        with (OUT/(name+'.csv')).open() as f:
            return list(csv.DictReader(f))
    inv = read('inventory')
    assert len(inv)==len(set(r['sha256'] for r in inv))==69
    assert [r['age'] for r in inv if r['crs']!='ESRI:54034']==['489']
    assert [r['age'] for r in inv if np.isnan(float(r['dSL']))]==['113']
    rows = read('levels')
    assert len(rows)==26
    for r in rows:
        assert float(r['band_mkm2'])>=float(r['exact_mkm2'])
        if r['age']!='113':
            assert 239.99<float(r['implied_original_m'])<240.39
    for r in read('modern'):
        np.testing.assert_allclose(sum(float(r[k]) for k in ('low_flooded','low_recalled','low_too_high')),100)
