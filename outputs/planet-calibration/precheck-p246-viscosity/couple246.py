"""Couple a single viscosity experiment to the pass 245 live-debit replay."""
from unittest.mock import patch
import numpy as np
from run246 import OUT, Viscous, run245
import couple245 as paired
from flow245 import mf, save


def main():
    model = Viscous(48,1,8,100,'mean',16,1)
    original = mf.MantleFlow.update

    def update(f):
        if not isinstance(f.record,paired.Record):
            return original(f)
        assert f.record.g is model and f.rho_m==3300 and f.target_power is None
        f.record.layer_loads(f.z_cut,len(f.radii),f.g.radius,f.lmax,f.nthreads,f.factor)
        f.H = model.final['h']
        f.V = model.final['v']*3.15576e7
        f.raw_power = mf.spectrum(f.H,f.lmax)*4*np.pi
        f.__dict__.pop('v_xyz',None)
        f.h_air = mf._synthesis(f.H,f.lmax,f._loc,f.nthreads)
        if f.record.t==0:
            np.savez(OUT/'applied.npz',**model.final)

    with patch.object(paired,'OUT',OUT), patch.multiple(run245,OUT=OUT,Shell=lambda *_:model), \
         patch.object(mf.MantleFlow,'update',update):
        paired.branch('coupled')
    save(OUT/'paired-solver.csv',model.steps)


if __name__=='__main__':
    main()
