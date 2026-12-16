import numpy as np

from scan229 import interval, winner, descents
from sites229 import masks


def test_rank_signed_drop_over_recency_and_keep_subthreshold():
    def candidate(age,d,f):
        return dict(older=age,ground=d,falling=f)
    events = [candidate(5,-60,90),candidate(175,-220,51),candidate(100,-250,50)]
    assert winner(events)==dict(events[1],qualified=True)
    small = candidate(205,-26,74)
    assert winner([small])==dict(small,qualified=False)
    assert winner([candidate(120,-50,50.01)])['qualified']


def test_pairing_and_water_datum():
    tr = dict(ground=np.array([[-60.,20.,-8000.],[0.,0.,np.nan]]),
              sea=np.array([20.,-10.]),key=np.array([[1,2,3],[1,4,-1]]),
              exact=np.ones((2,3),bool))
    r = interval('lagged',tr,'sample',np.ones(3,bool),np.array([3.,1.,4.]),1,0)
    assert r['coverage']==50 and r['ground']==-40 and r['median']==-60
    assert r['falling']==75 and r['sea']==30 and r['end']-r['start']==-70
    assert r['same_ground']==-60 and r['same_pct']==75


def test_modern_bands():
    a = dict(region=np.array([4,4,4,4,0]),cells=np.full(5,55*360+88),
             height=np.array([200.,201.,500.,501.,25.]))
    k = masks(a)
    assert k['North America'].sum()==k['Mississippi'].sum()==1
    assert k['Central 500'].sum()==3 and k['Central all'].sum()==4


def test_small_rebound_merges_pulses():
    h = np.array([0,50,30,100,70])
    assert list(descents(h,25))==[(3,0)]
    assert list(descents(h,15))==[(1,0),(3,2)]
