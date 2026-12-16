"""Exercise the classification independently of the old checkpoint data."""
import numpy as np
import audit222  # Load the historical replay dependencies before paths222.
from paths222 import cohorts
from inspect222 import births


def test_lost_never_scores_as_recovery():
    a = np.array([251.,250.,249.,np.nan,251.,np.nan,40.,600.,np.nan])
    b = np.array([np.nan,251.,250.,251.,250.,250.,np.nan,300.,np.nan])
    g = cohorts(a,b)
    np.testing.assert_array_equal(np.sum(list(g.values()),axis=0),[1]*8+[0])
    for i,label in enumerate(['lost_far','new_far','still_close','newly_seen_far','recovered',
                              'newly_seen_close','lost_close','still_far']):
        assert g[label][i] and g[label].sum()==1


def test_separate_new_address_mechanisms():
    data = dict(gap=np.array([1,3,5]),land=np.array([1,0,0],bool),opened=np.array([1,1,0],bool),
                arc=np.array([[4,0,0]]),hole=np.array([[2],[8]]))
    assert births(data,np.arange(1,6)).tolist()==['continental gap','hole copy','ocean gap',
                                                  'backarc strip','ocean grid fill']


def test_reject_unaccounted_birth():
    import pytest
    data = dict(gap=np.array([1]),land=np.array([False]),opened=np.array([True]),
                arc=np.empty((0,3),int),hole=np.empty((2,0),int))
    with pytest.raises(AssertionError):
        births(data,np.array([2]))
