"""Diagnose the first invalid column without modifying its evolution. Pass 168."""
import sys
import numpy as np
from planet_grid.sphere_graph import CubeSphere
from planet_tectonics.plates import PlateSim
from planet_tectonics import crust_flow

if __name__ == '__main__':
    sim = PlateSim(CubeSphere(217), seed=int(sys.argv[1]), params=dict(arc_load_rule='carry', threads=2))
    erode = sim._erode
    rift = sim._rift
    flow = crust_flow.flow
    sub = sim._subduction_thickening

    def rift_step():
        global stretch, initial
        stretch = rift()
        initial = sim.world['thick'].copy()
        return stretch

    def flow_step(model, thick, dt):
        global spread
        result = flow(model, thick, dt)
        spread = result-initial
        return result

    def sub_step(*args):
        global margin
        margin = sub(*args)
        return margin

    sim._rift = rift_step
    crust_flow.flow = flow_step
    sim._subduction_thickening = sub_step
    def observed(thick):
        global before, tagged, cut
        before = thick
        tagged = sim.world['arc_load'].copy()
        cut, ds = erode(thick)
        return cut, ds
    sim._erode = observed
    for _ in range(250):
        sim.step()
        w = sim.world
        load, thick, cont = w['arc_load'], w['thick'], w['cont']
        bad = ~((load >= 0.) & (load <= thick) & (cont | (load == 0.)))
        if sim.t % 10 == 0:
            print(sim.t, thick.min(), load.max(), flush=True)
        if sim.t == -66.:
            i = 124573
            print('site', i, initial[i], stretch[i], spread[i], margin[i], thick[i],
                  sim.margin_budget, flush=True)
        if bad.any():
            ix = np.flatnonzero(bad)
            print(sim.t, len(ix), 'invalid columns', flush=True)
            for i in ix[:10]:
                print('initial, stretch, flow, margin', initial[i], stretch[i], spread[i], margin[i])
                print('site', i, 'thickness', thick[i], 'load', load[i], 'cont', cont[i],
                      'pre-erosion thickness and load', before[i], tagged[i], 'cut', cut[i],
                      'new continent', sim.new_continent[i], 'z', sim.z_last[i], 'sed', w['sed'][i],
                      'tectonic', sim.tectonic[i], 'excess', load[i]-thick[i], flush=True)
            break
