"""Trace the tallest pre-erosion column from a recorded checkpoint to its donors."""
import sys
import json
from unittest.mock import patch

import numpy as np
from paired import ROOT, DATA, original_return
from scripts import earth_forced as driver


@original_return()
def investigate(start,mode,end):
    folder = (DATA/f'{mode}-{start}').resolve()
    rows = {int(-r['t']):r for r in map(json.loads,(folder/'history.jsonl').read_text().splitlines())}
    step = start-5
    s,hosts = driver.resume(ROOT/'warm',step,folder)
    assert end<step
    g = s.g
    i = rows[end]['before_node']
    print('target',i,'age',end,'xyz',g.xyz[i])
    transfer = driver.change_host
    for t in range(step-1,end-1,-1):
        gathered,erode,sub = s._world_from,s._erode,s._subduction_thickening
        moved = {}
        def log(grid,src,dst,donors,*args):
            prior = dst.mask.copy()
            old = src.thick[donors].copy()
            area = transfer(grid,src,dst,donors,*args)
            for j in np.flatnonzero(dst.mask & ~prior):
                moved[(dst.id,j)] = (src.id,round(old.max()))
            return area
        def view(*a,**kw):
            gathered(*a,**kw)
            k = s.owner_slot[i]
            x,c,w = s._tent[k]
            r = np.flatnonzero(x==i)
            p = s.plates[k]
            print(t,'read',p.id,round(s.world['thick'][i]),round(s.world['sed'][i]),'donors')
            for j in np.unique(c[r]):
                print(int(j),round(float(w[r][c[r]==j].sum()),3),round(float(p.thick[j]),1),
                      round(float(p.sed[j]),1),'transfer from and group max',moved.get((p.id,j)))
        def spread(h):
            print('post flow',round(h[i]))
            return sub(h)
        def erosion(h):
            cut,dep = erode(h)
            print('pre cut h,z',round(h[i]),round(s.z_last[i]),'erosion',round(-cut[i]),'deposit',round(dep[i]))
            return cut,dep
        with (patch.object(driver,'change_host',log),patch.object(s,'_world_from',view),
              patch.object(s,'_erode',erosion),patch.object(s,'_subduction_thickening',spread)):
            hosts,info = driver.drive(s,hosts,ROOT/'stages',t+1)
        assert rows[t]['prior_m']==float(s.z_last.max())
        print('end h, sediment, z, next collision+tectonic',*[round(x[i]) for x in
              (s.world['thick'],s.world['sed'],s._surface[1],s.tectonic)])


if __name__=='__main__':
    investigate(int(sys.argv[1]),sys.argv[2],int(sys.argv[3]))
