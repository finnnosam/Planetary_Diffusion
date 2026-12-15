"""Remove only the plate-blind component of the post-initial mantle field."""
import argparse
import numpy as np
from floor import Floor,DATES
from scripts.earth_event_atlas import save
from scripts.earth_window_branch import simulate
from scripts.earth_windows import reference,digest


def run(parent):
    name = 'handover'+('-parent' if parent else '')
    floor = Floor(name,250,0)
    def init(s,h,out):
        m = s.mantle
        prior = m.air(s.t)
        assert m.unplaced is not None and m.t0 == s.t
        m.unplaced = None
        np.testing.assert_array_equal(prior,m.air(s.t))
        assert digest(s.state()) == reference()['250']
        if parent:
            s.parent_frame = 'retain'

    def observe(s,h,st,result,out):
        if s.t >= -210:
            np.testing.assert_array_equal(s.mantle.air(s.t),s.mantle.flow.h_air)
        floor(s,h,st,result,out)

    simulate(name,250,initialise=init,after=observe,gates=False,
             stride=2,collect_maps=True,keep=DATES)


if __name__=='__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--parent',action='store_true')
    run(p.parse_args().parent)
