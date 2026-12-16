import numpy as np
from compare import AGES, assign, categories, LAND, SEA, MOUNTAIN, ICE, metrics


def test_intervals_honor_original_and_ics_boundaries():
    fake = dict(spans=np.array([[20,2,20.44,1.8],[94,20,96.1,20.44],[269,94,272.3,96.1]]),
                dates=np.array([14,90,105]), flags=np.ones((3,1)), plates=np.ones((3,1)))
    t,flags,ids = assign(fake)
    assert t[0]==-1 and flags[0,0]==0 and ids[0,0]==-1
    assert t[4]==14 and t[19]==105 and assign(fake,True)[0][19]==90
    assert fake['dates'][0]==14


def test_unclassified_overlap_and_ice_are_not_sea():
    x = np.array([0,LAND,SEA,MOUNTAIN,ICE,LAND|SEA,ICE|LAND,ICE|SEA,MOUNTAIN|LAND])
    np.testing.assert_array_equal(categories(x),[-1,0,1,0,-1,-1,-1,-1,0])


def test_identical_denominator_with_overlaps_and_rejected_positions():
    cells=np.arange(90*360+200,90*360+205)
    flags=np.tile([SEA,SEA|LAND,LAND,LAND,LAND],(len(AGES),1))
    pos=np.zeros((4,len(AGES),len(cells),3))
    pos[:,:,:,0]=1
    pos[1,:,3]=np.nan
    z=np.ones((2,2,len(AGES),len(cells)))
    z[:,:, :,0]=-1
    z[:,1,:,2]=-1
    z[:,1,:,4]=np.nan
    import compare
    from unittest.mock import patch
    with patch.object(compare,'selections',return_value={'sites': np.ones(5,bool)}):
        for priority in [False,True]:
            r=metrics(cells,AGES,flags,flags,pos,z,'test',priority)[0]
            assert r['sites']==2+priority
            assert r['atlas_wet']==r['cao_wet']==r['both_dry_sim_wet']
            assert r['sim_wet']==2*r['atlas_wet']
