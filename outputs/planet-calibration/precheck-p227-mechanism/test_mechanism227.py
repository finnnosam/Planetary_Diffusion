import numpy as np

from causes227 import wet_split
from sources227 import parts


def test_water_split_separates_change_of_flag_from_dry_signal():
    old = np.array([-100., -100., -100., -100.])
    young = np.array([-100., -200., -200., -200.])
    w0, w1 = np.array([0.,1.,0.,1.]), np.array([1.,1.,1.,0.])
    field, switch = wet_split(old, young, w0, w1, factor=1.5)
    np.testing.assert_allclose(field, [0,-50,-25,-25])
    np.testing.assert_allclose(switch, [-50,0,-75,75])
    np.testing.assert_allclose(field+switch, (young*w1-old*w0)*0.5)


def test_exchange_distinguishes_motion_and_field_and_splits_interaction():
    assert parts(8,1,8,1)==(-7,0)
    assert parts(8,8,1,1)==(0,-7)
    assert parts(0,0,0,-10)==(-5,-5)
    assert sum(parts(8,1,4,-9))==-17
