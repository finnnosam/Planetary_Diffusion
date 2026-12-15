"""Prescribed uncertainty conditioned on all previous unplaced mantle maps."""
import argparse
import copy
from concurrent.futures import ProcessPoolExecutor
import json

import numpy as np

from planet_grid.fields import spectrum_field
from planet_tectonics.mantle import measured_power_air_m2,placed_share
from scripts.historical_start import SEED
from scripts.earth_window_branch import simulate,departure
from scripts.earth_window_floor import Depth


def weight_table(m):
    proxy = copy.copy(m)
    proxy.unplaced = list(np.eye(len(m.unplaced)))
    return np.stack([proxy._knots_at(proxy.unplaced,-t) for t in range(251)])


def redraw(s,member,bridge):
    m = s.mantle
    t = int(-s.t)
    coeff = weight_table(m)
    # A field is eligible only if it has exactly zero weight throughout the prefix.
    future = ~np.any(coeff[t:]!=0.,axis=0)
    assert future.sum()=={90:3,51:2}[t]
    b = coeff[0,future]
    unit = b/np.linalg.norm(b)
    pw = measured_power_air_m2()
    power = pw*(1.-placed_share(len(pw)-1))
    fresh = np.stack([spectrum_field(s.g.xyz,power,np.random.default_rng([SEED,207,90,member,int(i)]))
                      for i in np.flatnonzero(future)])
    initial = m._knots_at(m.unplaced,s.t)
    present = m._knots_at(m.unplaced,0.)
    original = np.stack([m.unplaced[i] for i in np.flatnonzero(future)])
    # Condition the same draws by fixing just the linear form at the final date.
    if bridge:
        fresh += unit[:,None]*(unit@(original-fresh))[None,:]
    for i,v in zip(np.flatnonzero(future),fresh,strict=True):
        m.unplaced[i] = v
    np.testing.assert_array_equal(initial,m._knots_at(m.unplaced,s.t))
    delta = m._knots_at(m.unplaced,0.)-present
    if bridge:
        np.testing.assert_allclose(delta,0.,rtol=0.,atol=1.e-9)
    transform = np.eye(len(unit))-np.outer(unit,unit) if bridge else np.eye(len(unit))
    share = np.sum((coeff[:,future]@transform)**2,axis=1)
    return dict(draw=member,departure=t,bridge=bool(bridge),future=m.knots_t[future].tolist(),
                present_sd=float(np.sqrt(np.average(delta**2,weights=s.g.area))),
                maximum_power=float(np.max(share)),peak_age=int(np.argmax(share)),end_power=share[0])


def run(job):
    t,i,bridge = job
    def initialise(s,h,out):
        details = redraw(s,i,bridge)
        (out/'conditioning.json').write_text(json.dumps(details))
        print(details,flush=True)
    name = 'bridge' if bridge else 'redraw'
    simulate(f'{name}-{t}-{i}',t,initialise=initialise,after=Depth(),gates=False,collect_maps=True,
             keep=(40,22,21,10),stride=2)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--ages',nargs='+',type=int,default=[90,51])
    p.add_argument('--workers',type=int,default=6)
    p.add_argument('--check',action='store_true')
    args=p.parse_args()
    if args.check:
        for t in args.ages:
            for mode in (False,True):
                s,h,_ = departure(t)
                print(redraw(s,1,mode),flush=True)
                del s,h
    else:
        with ProcessPoolExecutor(args.workers) as pool:
            list(pool.map(run,[(t,i,b) for t in args.ages for i in range(1,7) for b in [False,True]]))
