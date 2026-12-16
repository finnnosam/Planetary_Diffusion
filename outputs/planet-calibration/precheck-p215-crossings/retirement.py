"""Inspect the pre-erosion spike at 83 Ma and hold retiring rasters apart for a single step."""
import numpy as np
from unittest.mock import patch

from audit import ROOT, OUT, TRIAL, forced, write
from scripts.earth_windows import digest, water
from scripts.historical_start import Driven


def run():
    rows, logs = [], []
    root = ROOT/'physical'
    merge, world, erode = Driven.merge, Driven._world_from, Driven._erode
    def columns(sim, when, i=-1, j=-1):
        pl = max(sim.plates,key=lambda pl:pl.thick[pl.mask].max(initial=0.))
        site = np.argmax(np.where(pl.mask,pl.thick,-1))
        raster = next((p for p in sim.plates if p.id==37),None)
        logs.append(dict(stage=when, keep=keep, donor=i, receiver=j, maximum=pl.thick[site], grid=pl.id,
                         site=site, target_m=raster.thick[52847] if raster is not None and raster.mask[52847] else ''))
    transfer = forced.transfer
    def handover(sim,hosts,labels,vectors):
        # Keep just the designated retiring grid, still retrying vacancies normally.
        result,info = transfer(sim,hosts,labels,vectors)
        if keep=='one' and any(p.id==66 for p in sim.plates):
            assert host[528].id == 66 and result[529].id == 37 and [528,529] in info['retired']
            sim.remnants[66] = 529
        return result,info
    def weld(sim,big,small):
        if keep=='one' and small.id == 66:
            assert big.id == 37
            return
        merge(sim,big,small)
        columns(sim,'after merge',small.id,big.id)
    def compose(sim,idx,claimed,record=True):
        columns(sim,'before read')
        world(sim,idx,claimed,record)
    def profile(sim,thick):
        ret=erode(sim,thick)
        for i in sorted({61925, int(np.argmax(sim.z_last)), int(np.argmax(thick))}):
            w=sim.world
            rows.append(dict(keep=keep,node=i,material=sim.material_owner[i],motion=sim.owner[i],
                             incoming=w['thick'][i],sediment=w['sed'][i],before=thick[i], z=sim.z_last[i],
                             air=sim.mantle.flow.h_air[i],erosion=ret[0][i]))
        return ret

    for keep in ('none','one','all'):
        sim,host = forced.resume(root,85,TRIAL)
        host,_ = forced.drive(sim,host,root/'stages',85)
        columns(sim,'84 Ma')
        sim.separate_grids = keep == 'all'
        with (patch.object(Driven,'merge',weld),patch.object(Driven,'_world_from',compose),
              patch.object(Driven,'_erode',profile),patch.object(forced,'transfer',handover)):
            host,info=forced.drive(sim,host,root/'stages',84)
        water(sim)
        st=sim.state()
        if keep=='none':
            import json
            saved = json.loads((OUT/(TRIAL+'-85.json')).read_text())[-1]
            assert digest(st)==saved['hash']
        print('retained',keep,'pre',sim.z_last.max(),'post',st['elevation_m'].max(),'inventory',info['crust_delta_km3'])
    write('retirement.csv',logs)
    write('surface.csv',rows)


if __name__=='__main__':
    run()
