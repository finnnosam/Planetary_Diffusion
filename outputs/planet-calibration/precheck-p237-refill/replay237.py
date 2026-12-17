"""Short coupled runs. Reuse the adopted initialization and loss observer."""
import json
from pathlib import Path
import sys
from unittest.mock import patch
import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'precheck-p236-inventory'))
from audit236 import BASE,OLD,ROOT,OUT as PRIOR,win,forced,initializer,diagnostics,OUTPUTS,mf
from contact235 import Contact, replay
from planet_tectonics import composition

OUT = OUTPUTS/'earth-refill-237'
HOLES = composition.plate_holes
CHANGE = forced.change_host
KEYS = np.array([95274,95275,95492])


class Monitor:
    def __init__(self,sim):
        self.sim = sim
        self.reset()

    def reset(self):
        self.sums = dict(ridge=0.,copy=0.,holes=0.,reactivated=0.,blocked=0.,eligible=0.,repeated=0.)
        self.moved = []

    def change(self,g,src,dst,donors,*args,**kwargs):
        ocean = ~src.cont[donors]
        self.sums['eligible'] += g.area[donors[ocean]].sum()/1e6
        old_hook = kwargs.get('on_move')
        def watch(source,old,target,new):
            if source.id==0 and -self.sim.t>=219:
                j = np.isin(old,KEYS)
                self.moved.extend(zip(old[j].tolist(),[target.id]*j.sum(),new[j].tolist()))
            if old_hook:
                old_hook(source,old,target,new)
        kwargs['on_move'] = watch
        result = CHANGE(g,src,dst,donors,*args,**kwargs)
        self.sums['blocked'] += g.area[donors[ocean & src.mask[donors]]].sum()/1e6
        return result

    def holes(self,mask,nbr):
        v = sys._getframe(1).f_locals
        p,new,w = (v[k] for k in ('pl','new','wn'))
        s = self.sim
        h,src = HOLES(mask,nbr)
        i = np.flatnonzero(new & ~p.cont)
        gap = s.new_crust[w[i]]
        g = s.g
        a = g.area[i]/1e6
        self.sums['ridge'] += a[gap].sum()
        self.sums['copy'] += a[~gap].sum()
        self.sums['repeated'] += int(gap.sum())-len(np.unique(w[i[gap]]))
        if s.p['claim_rule'] not in ('virtual','advected'):
            j = np.flatnonzero(h & ~p.cont[src])
            self.sums['holes'] += g.area[j].sum()/1e6
            self.sums['reactivated'] += g.area[j[v['gone'][j]]].sum()/1e6
        return h,src

    def stats(self):
        s = self.sim
        a = s.g.area
        live = sum(a[p.mask & ~p.cont].sum() for p in s.plates)
        gap = a[s.new_crust & ~s.world['cont']].sum()
        ocean = ~s.world['cont']
        return dict(**self.sums,grid=live/1e6,gap=gap/1e6,
                    ocean_myr=np.average(s.t-s.world['born'][ocean],weights=a[ocean]),
                    ocean=a[ocean].sum()/1e6,water=win.water(s),sea=float(s.sea_level),
                    peak=float(s._surface[1].max()))

    def event(self,hosts):
        s = self.sim
        p = next(p for p in s.plates if p.id==0)
        j = s._forward_nodes(p)[KEYS]
        return dict(moved=self.moved,alive=p.mask[KEYS].tolist(),birth=(-p.born[KEYS]).tolist(),
                    under=p.under[KEYS].tolist(),world=j.tolist(),owner=s.material_owner[j].tolist())


def run(arm,start,end):
    folder = OUT/f'{arm}-{start}'
    folder.mkdir(exist_ok=True,parents=True)
    expected = {r['age']:r for r in map(json.loads,(BASE/'history.jsonl').read_text().splitlines())}
    with patch.object(forced,'_restore_driver',initializer):
        if start==250:
            s,hosts,short = win.start(ROOT)
            s.network_rule = forced.DEFAULT_NETWORK_RULE
            forced.configure_motion(s)
        else:
            s,hosts = forced.resume(ROOT,start,BASE if start in (42,85) else OLD)
            short = None
    assert win.digest(s.state())==expected[start]['digest']
    rule = arm.removesuffix('-unique')
    if rule!='copy':
        s.p['claim_rule'] = rule
    joint = arm.endswith('-unique')
    contact = Contact(s,'unique') if joint else None
    m = Monitor(s)
    with (folder/f'replay-{start}.jsonl').open('w') as log, patch.object(replay,'OUT',folder), \
         patch.object(mf.SlabRecord,'deposit',replay.watch), patch.object(forced,'change_host',m.change), \
         patch.object(composition,'plate_holes',m.holes), \
         patch.object(forced,'load_stage',contact.stage if joint else forced.load_stage), \
         patch.object(forced,'transfer',contact.transfer if joint else forced.transfer), \
         patch.object(s,'_ocean_polarity',contact.ocean if joint else s._ocean_polarity), \
         patch.object(s,'_pair_polarity',contact.boundary if joint else s._pair_polarity):
        for age in range(start-1,end-1,-1):
            m.reset()
            hosts,stats = win.advance(s,hosts,short,age+1,ROOT)
            ids = {p.id:k for k,p in hosts.items()}
            ids.update(getattr(s,'remnants',{}))
            if arm=='copy':
                assert win.digest(s.state())==expected[age]['digest'],age
            info = dict(age=age,ids=ids,supply=s.slab_supply,**m.stats(),**diagnostics(s))
            if 219<=age<=239:
                info.update(m.event(hosts))
            if age<=239:
                info['mismatch'] = stats['mismatch_pct']
            print(json.dumps(info,default=lambda a:a.item()),file=log,flush=True)
            if age%5==0 or age==start-1:
                np.savez_compressed(folder/f'surface-{age}.npz',raw=s._surface[1],H=s.mantle.flow.H)
                print(arm,age,info['ridge'],info['copy'],info['holes'],flush=True)
            if age==0:
                flow = s.mantle.flow
                loads = flow.record.layer_loads(flow.z_cut,len(flow.radii),s.g.radius,flow.lmax,factor=flow.factor)
                np.testing.assert_allclose(flow.kernels.surface(loads)[0]/flow.rho_m,flow.H,atol=1.e-7)
                np.savez_compressed(folder/'loads.npz',radii=flow.radii,loads=loads)


if __name__=='__main__':
    run(sys.argv[1],*map(int,sys.argv[2:]))
