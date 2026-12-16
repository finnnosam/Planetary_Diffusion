import numpy as np

from measure228 import span
from trace228 import backward
from report228 import pixels
from links import MIX


def test_predecessor_before_transfer_and_exclusions():
    # A previous weld into 12 happened before 12 moved to 102.
    record = dict(entered=np.array([101,1,1,1]),removed=np.array([104]),
                  moves=np.array([[12,13],[102,103]]),count=1)
    record.update({'0_dst':np.array([12,13]),'0_src':np.array([4,5]),'0_flags':np.array([0,MIX],'u1')})
    before,reason = backward(np.arange(101,106),record)
    np.testing.assert_array_equal(before,[101,4,-1,-1,-1])
    np.testing.assert_array_equal(reason,[0,0,3,2,1])


def test_earth_sea_cancels_and_sampling_is_matched():
    w = np.array([1.,2.,1.,1.])
    masks = {'North':np.array([1,1,1,0],bool),'South':np.array([0,0,0,1],bool)}
    earth = np.zeros((2,2,4))
    earth[0,0]=[-30.,-15.,60.,10.]
    tracks = {}
    for i,k in enumerate(['lagged','continuous']):
        g = np.zeros((6,4))
        g[0]=[-45.,-30.,400.,0.]
        g[0,0] += 12*i
        sea = np.arange(6,dtype=float)
        tracks[k] = dict(ground=g,raw=g-sea[:,None],sea=sea,key=np.ones_like(g,int),
                         exact=np.ones_like(g,bool))
    tracks['continuous']['key'][5,2] = -1
    tracks['lagged']['exact'][0,0] = False
    levels = {'Miller':np.array([[1.,5.],[0.,15.]]),'Haq':np.array([[0.,5.],[0.,-40.]])}
    n,s,c = span(tracks,earth,w,masks,5,0,levels)
    assert n['sites']==2 and n['matched_reader_sites']==1
    assert n['lagged']==n['lagged_map']==-35
    assert n['continuous']==-31 and n['difference']==4
    assert n['continuous_exact']==n['lagged_exact']==-30
    assert n['Miller']==-35 and n['Haq']==20
    assert c['Miller']==c['Haq']==-30
    assert c['lagged_sea']==0


def test_missing_track_does_not_draw_at_origin():
    np.testing.assert_array_equal(pixels(np.array([[1,0,0],[0,1,0],[np.nan]*3])),
                                  [[1800,900],[2700,900],[-1,-1]])
