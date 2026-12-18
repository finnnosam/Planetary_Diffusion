"""Change only 100–124 Ma Farallon age coverage, keeping the Laramide group fixed."""
import sys
import numpy as np
from run251 import OUT, history, run
from path250 import load, nearest, PAIRS, select
from windows251 import windows


def run_case(background,test,degree=8,account=None):
    assert background in ('L','E') and test in ('earlier','matched')
    code = ('E' if test=='earlier' else 'L')+background*4
    d,tag,target = history(code,windows)
    if test=='earlier':
        with np.load(OUT/'earlier.npz') as extra:
            size = len(extra['mass'])
            d = {k:np.concatenate((v,extra[k])) for k,v in d.items()}
            tag = np.r_[tag,np.zeros(size,int)]
            target = np.r_[target,np.zeros(size,bool)]
    else:
        ref = load('repaired')
        _,km = nearest(d,ref,d['burial'],select(ref,PAIRS[0]))
        keep = (tag!=0)|(km<=150)
        d = {k:v[keep] for k,v in d.items()}
        tag,target = tag[keep],target[keep]
    # Merge the three older windows back into one source for the depth budget.
    tag = np.maximum(0,tag-2)
    run(background+test,degree=degree,inputs=(d,tag,target),account=account)


if __name__=='__main__':
    run_case(*sys.argv[1:3],*map(int,sys.argv[3:]))
