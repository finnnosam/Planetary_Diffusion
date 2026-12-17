"""Reuse pass 237 controls, loss sampling and contact decisions."""
from pathlib import Path
import sys
from unittest.mock import patch
import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'precheck-p237-refill'))
import replay237 as prior
from replay237 import OUTPUTS, OUT as PREV, BASE, OLD, ROOT, win, forced, mf
from planet_tectonics import ocean_area

OUT = OUTPUTS/'earth-area-238'/'final'


class Monitor(prior.Monitor):
    def holes(self,mask,nbr):
        # Observe the final retained hole selection. The caller still
        # applies the same continental mask to this result.
        h,src = prior.HOLES(mask,nbr)
        local = sys._getframe(1).f_locals
        s = self.sim
        p,w = local['pl'],local['wn']
        i = np.flatnonzero(local['new'] & ~p.cont)
        assert s.new_crust[w[i]].all()
        self.sums['ridge'] += s.g.area[i].sum()/1e6
        self.sums['repeated'] += len(i)-len(np.unique(w[i]))
        return h,src

    def stats(self):
        a = self.sim.ocean_coverage
        np.testing.assert_allclose(a['world_m2'],a['exposed_m2']+a['missing_m2'],rtol=1.e-12)
        return dict(**super().stats(),**a)


def run(arm,age):
    assert arm in ('footprint','footprint-unique')
    with patch.multiple(prior,Monitor=Monitor,OUT=OUT):
        prior.run(arm,age,{42:0,100:70}[age])


if __name__=='__main__':
    run(sys.argv[1],int(sys.argv[2]))
