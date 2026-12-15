"""Separate exposed, displaced and hidden credits on the 50 Ma recipient."""
import csv
import json
import numpy as np

from scripts.earth_windows import OUT,ROOT,digest,water,forced
from scripts.earth_event_atlas import save,coords
from scripts.earth_window_read import instrument,Regions
from retire import Trial,plates
from spike_start import check
from follow import DIR,SRC

NODE=211666
ID=13


class Break(Trial):
    def record(self,point,src,grid):
        if grid.id!=ID or self.t!=-51:
            return
        v=float(grid.thick[NODE])
        self.parts.append(dict(method=self.method,step=point,incoming=src,
               plate=ID,site=NODE,thick=v,m3=v*self.g.area[NODE],
               under=grid.under[NODE],cont=grid.cont[NODE],live=grid.mask[NODE]))

    def _merge_shares(self,small,k,j,free,big):
        self.record('start',small.id,big)
        sh,take=super()._merge_shares(small,k,j,free,big)
        self.record('redistributed',small.id,big)
        return sh,take

    def _carry_columns(self,small,P,js):
        self.record('pre-carry',small.id,P)
        result=super()._carry_columns(small,P,js)
        self.record('post-carry',small.id,P)
        return result

    def merge(self,big,small):
        result=super().merge(big,small)
        self.record('post-weld',small.id,big)
        return result

    def _on_host_move(self,src,old,dst,new):
        if src.id==ID and NODE in old:
            self.record('departing',dst.id,src)
        return super()._on_host_move(src,old,dst,new)


def run(method):
    folder=SRC/'spike'
    hashes=json.loads((folder/'hashes.json').read_text())
    original=list(map(json.loads,(SRC/'log.jsonl').read_text().splitlines()))
    s,h=forced.resume(ROOT,55,folder)
    assert digest(s.state())==hashes['55']
    reg=Regions(s.g)
    s.method,s.test,s.test_ages=method,50,[]
    s.x,s.y=coords(s.g.xyz)
    s.prev_credit={}
    s.vacancies,s.remaps,s.origins,s.incoming,s.parts=[],[],[],[],[]
    for t in range(54,49,-1):
        s.previous=plates(s)
        instrument(s,Break)
        h,info=forced.drive(s,h,ROOT/'stages',t+1)
        st=s.state()
        water(s)
        if method=='control' or t>50:
            check(s,st,info,original[250-t],reg,SRC)
            if str(t) in hashes:
                assert digest(st)==hashes[str(t)]
        s.prev_credit=s.curr_credit
    landed=next(p for p in s.plates if p.id==99)
    x=s.moved[99*s.g.size+NODE]
    assert x==ID*s.g.size+NODE
    if method=='reserve':
        assert s.parts[1]['thick']==s.parts[0]['thick']
        expected='control'
    else:
        expected=method
    with (DIR/(expected+'.csv')).open() as f:
        row=next(csv.DictReader(f))
        assert float(landed.thick[NODE])==float(np.float32(row['final']))
    print(method,'host',landed.thick[NODE],[(r['step'],r['incoming'],round(r['thick'])) for r in s.parts],flush=True)
    found=[v for v in s.incoming if v['age']==50 and v['plate']==ID and v['site']==NODE]
    if found:
        save(DIR/(method+'-incoming.csv'),found)
        origins=[v for v in s.origins if v['age']==50 and any(
            v['grid']==r['src_grid'] and v['representative']==r['representative'] for r in found)]
        save(DIR/(method+'-sources.csv'),origins)
        print(found,origins,flush=True)
    save(DIR/(method+'-split.csv'),s.parts)


if __name__=='__main__':
    import sys
    for m in (sys.argv[1:] or ('control','both','reserve')):
        run(m)
