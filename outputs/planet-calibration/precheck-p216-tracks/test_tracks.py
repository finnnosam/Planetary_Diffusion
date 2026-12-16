"""Small synthetic checks, independent of the local Earth files."""
import numpy as np

from measure import bins, classify
from tracks import distance, apply, previous


def test_crossings():
    # A 10 m rise. Ground rises, falls far, falls far, falls a little respectively.
    np.testing.assert_array_equal(classify(np.array([5.,20.,5.,15.,0.,3.]),
                                           np.array([-3.,-12.,-12.,-7.,-1.,1.]),10),
                                  [0,1,2,3,-1,-1])
    assert classify(5.,0.,-10.)==1
    assert classify(5.,0.,0.)==1
    assert classify(5.,0.,5.)==0


def test_coordinate_wrap_and_inverse():
    p = np.array([[0.,1.,0.],[-1.,0.,0.],[0.,0.,-1.]])
    np.testing.assert_array_equal(bins(p),[90*360+270,90*360,179*360+180])
    r = np.broadcast_to(np.array([[0,-1,0],[1,0,0],[0,0,1]]),(3,3,3))
    np.testing.assert_allclose(apply(r.transpose(0,2,1),apply(r,p)),p)
    np.testing.assert_allclose(distance(p,apply(r,p)),[6371*np.pi/2,6371*np.pi/2,0])


def test_backward_addresses():
    np.testing.assert_array_equal(previous(np.array([0,5,3,-1]),np.array([[2,4],[5,3]])),[0,2,4,-1])


def test_latest_crossing_and_missing_history():
    from persistence import last
    z = np.array([[-5.,-5.,-1.,-1.,1.],[1.,np.nan,-1.,-1.,-2.],[-1.,3.,-2.,2.,-3.]])
    cat,since = last(z,np.array([0.,1.,2.]),1)
    np.testing.assert_array_equal(cat,[1,-1,4,1,-1])
    np.testing.assert_array_equal(since,[0,-1,-1,5,-1])
