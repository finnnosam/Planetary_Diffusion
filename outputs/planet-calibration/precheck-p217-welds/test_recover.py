"""Independent column identities, stack order and conservative exclusions."""
import numpy as np
import pytest

from links import Links, decode, MIX, RETAIN, CARRY, SEAM, ORPHAN, SPLIT
from recover import forward, history, REUSED, WELD
from finish import strict
from planet_grid.sphere_graph import CubeSphere


def test_reverse_chained_weld_and_split():
    blocks = [Links(np.array([10,11]),np.array([1,1]),np.array([SPLIT,SPLIT],'u1')),
              Links(np.array([20,21]),np.array([11,21]),np.array([SEAM,MIX|RETAIN],'u1'))]
    keys = np.array([10,20,21,99,-1])
    check = forward(blocks,keys)
    f = np.zeros(len(keys),'u1')
    for block in reversed(blocks):
        block.reverse(keys,f)
    np.testing.assert_array_equal(keys, [1,1,21,99,-1])
    np.testing.assert_array_equal(keys,check)
    np.testing.assert_array_equal(f,[SPLIT,SEAM|SPLIT,MIX|RETAIN,0,0])


def case():
    g = CubeSphere(8)
    nodes = np.array([0,1,2])
    d = dict(src=5,dst=6,nodes=nodes,k=nodes,j=nodes,from_Q=np.eye(3),to_Q=np.eye(3),
             take=np.array([True,False,False]),seam=np.array([],int),source=np.array([],int),
             orphan=np.array([],int),missing=np.array([]),share=np.array([4.,5.,0.]))
    for field,a,b,c in [('mask',[0,1,1],[1,1,1],[1,1,1]),('cont',[0,1,1],[1,1,0],[1,1,1]),
                        ('thick',[0,3,1],[4,5,2],[4,8,1]),('born',[1,2,3],[4,5,6],[4,2,3]),
                        ('orog',[7,8,9],[10,11,12],[10,8,9])]:
        for label,values in [('pre',a),('donor',b),('post',c)]:
            d[label+'_'+field] = np.array(values,bool if field in ('mask','cont') else 'f4')
    return g,d


def test_direct_and_stacked():
    g,d = case()
    b = decode(g,d)
    np.testing.assert_array_equal(b.src,[5*g.size,6*g.size+1,6*g.size+2])
    np.testing.assert_array_equal(b.flags,[0,MIX|RETAIN,RETAIN])
    d['post_born'][1] = 5
    with pytest.raises(AssertionError):
        decode(g,d)


def test_missed_donor_is_mixed():
    g,d = case()
    d.update(orphan=np.array([3]),missing=np.array([10.]))
    # Only node zero reads continental material.
    d['donor_cont'][1] = False
    d['share'][1] = 0.
    d['post_thick'][1] = 3.
    d['share'][0] += 10*g.area[3]/g.area[0]
    d['post_thick'][0] = d['share'][0]
    assert decode(g,d).flags[0] == MIX|ORPHAN


def test_carry_keeps_first_surface():
    g,d = case()
    d['filled'] = np.array([0])
    d['donor_cont'][2] = True
    d['post_thick'][2] = 3.
    np.testing.assert_array_equal(decode(g,d).flags,[CARRY,MIX|RETAIN,MIX|RETAIN])


def test_stop_before_ambiguous_step():
    tr = dict(ancestry=np.array([[WELD,WELD,REUSED],[MIX,SEAM,0],[0,0,0]],'u1'))
    for k in ('key','host','surface','hidden','moved','jump'):
        tr[k] = np.ones((3,3),float)
    for k in ('pos','virtual','anchored'):
        tr[k] = np.ones((3,3,3))
    tr['key'][1:,2] = -1
    f = history(tr)
    strict(tr,f)
    np.testing.assert_array_equal(tr['key'],[[1,1,1],[1,1,-1],[-1,-1,-1]])
    assert np.isnan(tr['pos'][2,0]).all()
    assert tr['weld'][1,1]
