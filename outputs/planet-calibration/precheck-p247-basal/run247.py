"""Pass 245 transport, using one radial rheology for the entire response."""
import sys
from contextlib import contextmanager
from unittest.mock import patch
import numpy as np
from profiles247 import OUT, OLD, B, R, mf, kernels, PROFILES, response, save
import run245
import flow245


@contextmanager
def profile_run(profile,folder):
    k,p = kernels(profile)
    sheet = mf.FlowKernels(R,[B],*PROFILES[profile],31)
    with patch.multiple(flow245,K=k,PARTIAL=p,SHEET=sheet),patch.object(run245,'OUT',folder):
        yield p


def filename(name,n=48,refine=1,steps=1,degree=8):
    return f'{name}-volumepartial-{n}-{refine}-{steps}-{degree}'


def run(profile,name,n=48,refine=1,steps=1,degree=8):
    folder = OUT/profile
    folder.mkdir(exist_ok=True)
    key = filename(name,n,refine,steps,degree)
    with profile_run(profile,folder) as p:
        list(run245.replay(name,'volumepartial',n,refine,steps,degree))
        with np.load(folder/(key+'.npz')) as f:
            a = response(p,f['x'])
            np.testing.assert_allclose(a[2],f['s'],atol=1.e-9)
            np.testing.assert_allclose(a[:2],flow245.response(f['x'],f['s']),atol=1.e-7)
            if profile=='sh08':
                with np.load(OLD/(key+'.npz')) as old:
                    for col in old.files:
                        np.testing.assert_array_equal(f[col],old[col])


if __name__=='__main__':
    run(*sys.argv[1:3],*map(int,sys.argv[3:]))
