"""Factorial interventions in the viscosity profile, keeping all other physics fixed."""
from unittest.mock import patch
from paths263 import sys,OUT,R,np
from common263 import PROFILES
import run262


def profile(name):
    if name=='sh08':
        return name
    kind,part = name.split('_')
    base,eta = PROFILES['sh08']
    reference = PROFILES[kind][1][0]
    lo,hi = dict(mid=(660,1700),bottom=(1700,2891),both=(660,2891),
                 deep=(1700,2500),base=(2500,2891))[part]
    cuts = [660.,1700.,2500.] if part in ('base','deep') else [660.,1700.]
    edges = np.unique(np.r_[base,1.-np.array(cuts)*1e3/R])
    depth = (1.-(edges+np.r_[edges[1:],1.])*.5)*R/1000
    v = eta[np.searchsorted(base,edges,side='right')-1]
    v[(depth>=lo)&(depth<hi)] = reference
    assert np.all(v[depth<660]==eta[np.searchsorted(base,edges[depth<660],side='right')-1])
    PROFILES[name] = (edges,v)
    return name


NAMES = ['sh08']+[p+'_'+q for p in ('H84','LR98') for q in ('mid','bottom','both')]
NAMES += ['H84_deep','H84_base']


def directory(name):
    return OUT/name


def run(code,name,sub='1'):
    assert name in NAMES[1:]
    folder = directory(name)
    folder.mkdir(exist_ok=True)
    make = run262.Grid
    profile(name)
    with patch.object(run262,'OUT',folder),patch.object(run262,'Grid',lambda n,law:make(n,law,name)):
        run262.run(code,'limited',n=str(9*int(sub)),sub=sub)


if __name__=='__main__':
    run(*sys.argv[1:])
