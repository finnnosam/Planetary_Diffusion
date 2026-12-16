"""Keep the 40 Ma departing grids separate through retirement and check the next step."""
import json
from unittest.mock import patch
import numpy as np

from audit import ROOT, OUT, forced, write
from scripts.earth_windows import water,digest
from scripts.historical_start import Driven


def run():
    root=ROOT/'physical'
    rows=[]
    merge=Driven.merge
    def weld(sim,big,small):
        merge(sim,big,small)
        if sim.t==-40:
            print(small.id,big.id,round(big.thick[big.mask].max(initial=0)))
    for folder in ('burial-215-full','material-215-full'):
        saved=json.loads((OUT/f'{folder}-40.json').read_text())
        for keep in (False,True):
            sim,hosts=forced.resume(root,40,folder)
            for t in (39,38):
                sim.separate_grids=keep and t==39
                with patch.object(Driven,'merge',weld):
                    hosts,stats=forced.drive(sim,hosts,root/'stages',t+1)
                water(sim)
                st=sim.state()
                if not keep:
                    assert digest(st)==saved[40-t]['hash']
                peak=np.argmax(sim.z_last)
                rows.append(dict(folder=folder,keep=keep,age=t,pre=sim.z_last[peak],node=peak,
                                 peak=st['elevation_m'].max(),motion=sim.owner[peak],
                                 material=sim.material_owner[peak],slab=sim.mantle.flow.h_air[peak],
                                 crust_delta=stats['crust_delta_km3'],minimum=st['crust_thickness_m'].min()))
                print(folder,keep,t,round(rows[-1]['pre']),round(rows[-1]['peak']),flush=True)
    write('peak.csv',rows)


if __name__=='__main__':
    run()
