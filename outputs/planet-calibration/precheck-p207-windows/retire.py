"""Trace a single retirement at its own date, including the reappearance of overfull cells."""
import argparse
import copy
import json
from pathlib import Path
import sys
import numpy as np
from planet_grid.fields import nearest_nodes

from scripts.earth_window_read import instrument
from scripts.earth_windows import CACHE,ROOT,OUT,digest,reference,water,forced
from scripts.earth_event_atlas import save
from spikes import Height,read,plates,coords
from missing import complete

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'precheck-p200-hidden'))
import layers


def reserved(sim,small,big):
    """Only the extra destination graph changes. Normal reads and carry stay active."""
    world=sim._forward_nodes(small)
    take=small.mask & small.cont & ~sim._merge_read & (sim.owner[world]==big.id)
    ids=np.flatnonzero(take)
    if not len(ids):
        return big,ids
    dest=np.unique(nearest_nodes(sim.g,(sim.g.xyz[ids]@small.Q.T)@big.Q))
    keep=dest[big.mask[dest]&big.cont[dest]]
    if not len(keep):
        return big,keep
    view=copy.copy(big)
    view.cont=big.cont.copy()
    view.cont[keep]=False
    return view,keep


class Trial(Height):
    def _merge_shares(self,small,k,j,free,big):
        if int(-self.t-1)==self.test and self.method in ('audit','project','both','reserve'):
            complete(self,big,small,k,j,self.vacancies,self.method!='audit')
        sh,take=super()._merge_shares(small,k,j,free,big)
        if int(-self.t-1)==self.test and small.cont[j].any():
            view=big
            if self.method=='reserve':
                view,blocked=reserved(self,small,big)
                original=big.thick[blocked].copy()
            log=layers.exposed(self,small,k,j,view,sh,
                               'dual' if self.method in ('dual','both','reserve') else 'original')
            if self.method=='reserve':
                np.testing.assert_array_equal(big.thick[blocked],original)
                log.update(blocked=len(blocked),blocked_km2=self.g.area[blocked].sum()/1.e6)
            self.remaps.append(log)
        return sh,take

    def merge(self,big,small):
        a,b=self.continental_volume(),self.continental_sediment_volume()
        super().merge(big,small)
        assert abs(self.continental_volume()/a-1.)<1.e-6
        assert abs(self.continental_sediment_volume()/b-1.)<1.e-6


def sites(s,age,at):
    current={p.id:p for p in s.plates}
    for pid,k in at:
        col=current.get(pid)
        active=col is not None and col.mask[k]
        w=int(s._forward_nodes(col)[k]) if col is not None else -1
        if pid in s.ids:
            ws,cs,wt=s._tent[s.ids.index(pid)]
            cover=(wt*(cs==k)).sum(1)
            samples=ws[cover>0]
        else:
            samples=np.empty(0,int)
        idx=samples[np.argmax(s.z_last[samples])] if len(samples) else -1
        yield dict(age=age,grid=pid,cell=k,sampled=len(samples),top=int(idx),
                   world=w,own=int(s.owner[w]) if w>=0 else -1,
                   pre=s.z_last[idx] if idx>=0 else np.nan,post=s._surface[1][idx] if idx>=0 else np.nan,
                   max_wt=cover.max(initial=0.) if pid in s.ids else 0.,
                   thick=col.thick[k] if active else 0.,sed=col.sed[k] if active else 0.,
                   under=col.under[k] if active else -1,
                   entry=s.assembled[pid][1][k] if pid in s.assembled and s.assembled[pid][0][k] else 0.)


def run(case,t,method):
    first,last,focus,targets={
        129:(133,125,53452,[(13,47596),(0,47588),(0,47589),(0,221405)]),
        78:((80 if case.endswith('-6') else 84),72 if case.endswith('-6') else 74,60199,
            [(13,48515),(37,53287),(37,53288),(37,53502),(37,53503)]),
        50:(55,46,60400,[])
    }[t]
    folder=CACHE if case=='control' else OUT/case/'spike'
    ref=reference() if case=='control' else json.loads((folder/'hashes.json').read_text())
    s,h=forced.resume(ROOT,first,folder)
    assert digest(s.state())==ref[str(first)]
    s.method=method
    s.test=t
    s.test_ages=[]
    s.remaps,s.origins,s.incoming=[],[],[]
    s.vacancies=[]
    s.x,s.y=coords(s.g.xyz)
    s.prev_credit={}
    region=(s.x>=73)&(s.x<96)&(s.y>=26)&(s.y<36)
    out=OUT/f'retire-{case}-{t}-{method}'
    out.mkdir(exist_ok=True)
    rows,sources,tracked,logs=[],[],[],[]
    for u in range(first,last,-1):
        age=u-1
        s.previous=plates(s)
        instrument(s,Trial)
        if method=='frame':
            s.separate_grids=age==t
            s.follow_material=True
        h,info=forced.drive(s,h,ROOT/'stages',u)
        st=s.state()
        if method in ('control','audit') or age>t:
            assert digest(st)==ref[str(age)]
        self_water=water(s)
        top,high=read(s,rows,sources,[focus,60630],region)
        tracked.extend(sites(s,age,targets))
        cut=-s.diagnostic['cut']
        z=s.z_last
        load=np.maximum(z-8850.,0.)
        info.setdefault('remnant_grids',0)
        info.setdefault('remnant_km2',0.)
        logs.append(dict(**forced.monitor(s,st),**info,sea=s.sea_level,water=self_water,
                    pre=int(top),prepeak=float(z[top]),post=int(high),erosion=float(cut@s.g.area/1.e9),
                    maxcut=float(cut.max()),excess=load@s.g.area/1.e9,
                    maxcolumn=max(q.thick[q.mask].max(initial=0.) for q in s.plates),
                    buried=sum(float(s.g.area[q.mask&(q.under>0)].sum()/1.e12) for q in s.plates),
                    highland=float(s.g.area[region&(s._surface[1]>=4000)].sum()/1.e12)))
        if age in {t,t-1,74}:
            m=(s.x>=65)&(s.x<=105)&(s.y>=10)&(s.y<=45)
            np.savez_compressed(out/f'local-{age:03}.npz',index=np.flatnonzero(m),
                                pre=z[m].astype('f4'),post=st['elevation_m'][m],cut=cut[m].astype('f4'))
        s.prev_credit=s.curr_credit
        save(out/'events.csv',rows)
        save(out/'budget.csv',logs)
        if tracked:
            save(out/'material.csv',tracked)
        if s.remaps:
            save(out/'shares.csv',s.remaps)
        if s.vacancies:
            save(out/'vacancies.csv',s.vacancies)
        print(case,method,age,top,round(z[top]),round(s._surface[1][high]),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('case')
    p.add_argument('date',type=int)
    p.add_argument('modes',nargs='+',choices=['control','frame','dual','audit','project','both','reserve'])
    arg=p.parse_args()
    for method in arg.modes:
        run(arg.case,arg.date,method)
