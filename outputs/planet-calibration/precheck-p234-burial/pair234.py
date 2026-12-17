"""Counterfactual pair decision in an actual checkpoint branch."""
from unittest.mock import patch
import sys
import numpy as np
import trace234 as replay
from trace234 import OUT, OUTPUTS, win

E3 = OUTPUTS/'planet-calibration/precheck-p49-e3'


def run(start):
    with np.load(E3/'trenches.npz') as f:
        t,s,o,v = (f[k] for k in ('t','sub_pid','over_pid','conv_mm_yr'))
    original = win.Driven._ocean_polarity

    def impose(self,*args):
        if not hasattr(self,'_departure_domains'):
            return original(self,*args)
        i = (t==-self.t)&(v>0)
        assert (i&(s==926)&(o==301)).any() and not (i&(s==301)&(o==926)).any()
        pair = tuple(p.id for p in self.plates if p.id in (7,13))
        assert pair==(7,13)
        self.polarity[pair] = 13
        return original(self,*args)

    folder = OUT/('pair' if start==85 else 'early')
    with patch.object(win.Driven,'_ocean_polarity',impose),patch.object(replay,'OUT',folder):
        replay.run(start,70,trial=True,checkpoint=OUT if start==100 else None)


if __name__=='__main__':
    run(int(sys.argv[1]))
