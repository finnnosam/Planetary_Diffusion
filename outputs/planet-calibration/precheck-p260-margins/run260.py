"""Full prescribed transport with a separate viscosity increase below the phase change."""
from pathlib import Path
import sys
from unittest.mock import patch
from functools import partial
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'precheck-p259-work'))
from outer259 import setup,PROFILES,kernels,run255,lid258
import states259 as prev
import audit259
from states259 import R,B,mf,RHO
import phase252

OUT = prev.OUT.parent/'earth-margin-260'
OUT.mkdir(exist_ok=True)
setup()
for n in (30,100):
    d,e = PROFILES['continuation']
    j = np.searchsorted(d*R,B)-1
    assert 0<B-d[j]*R<50
    a = e.copy()
    part = slice(e.argmax(),j)
    a[part] = np.maximum(e[part],n*e[j])
    PROFILES[str(n)] = d,a

original = phase252.shift


def cold_branch(cold,linear=False):
    assert not linear
    return original(cold)-8.1e6*np.maximum(cold-550.,0.)/(RHO*mf.G)


def path(code,key):
    return OUT/f'{code}-{key}.npz'


def replay(code,profile,cold):
    assert cold in ('base','cold')
    sheet = mf.FlowKernels(R,[B],*PROFILES[profile],31)
    with patch.object(run255,'Thermal',partial(run255.Thermal,profile=profile)), \
         patch.multiple(lid258,SHEET=sheet,kernels=lambda _,r:kernels(profile,r)), \
         patch.object(phase252,'shift',cold_branch if cold=='cold' else original), \
         patch.object(prev,'path',path):
        prev.run(code,'dynamic',f'-{profile}-{cold}')


if __name__=='__main__':
    replay(*sys.argv[1:])
