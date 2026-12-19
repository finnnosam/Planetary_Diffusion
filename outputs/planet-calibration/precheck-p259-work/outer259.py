"""Replay with the viscosity of the layer below continued to the surface."""
import sys
from unittest.mock import patch
from functools import partial
import numpy as np
from states259 import run,R,mf,B
import run255
import lid258
from profiles247 import kernels,PROFILES


def setup():
    depth,eta = PROFILES['sh08']
    PROFILES['continuation'] = depth,np.r_[eta[:-1],eta[-2]]


def main(code,key):
    setup()
    sheet = mf.FlowKernels(R,[B],*PROFILES['continuation'],31)
    with patch.object(run255,'Thermal',partial(run255.Thermal,profile='continuation')), \
         patch.multiple(lid258,SHEET=sheet,kernels=lambda _,r:kernels('continuation',r)):
        run(code,key,'-outer')


if __name__=='__main__':
    main(*sys.argv[1:])
