"""Prescribed history and controlled branches. Keep Earth Start's initial inversion."""
from pathlib import Path
from contextlib import nullcontext
import sys
import json
from unittest.mock import patch
import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'precheck-p238-footprint'))
from run238 import prior, Monitor, win, BASE, OLD, ROOT, forced, OUTPUTS, mf, OUT as PREVIOUS
from planet_tectonics import ocean_area

OUT = OUTPUTS/'earth-incoming-240'


class Watch(Monitor):
    def holes(self,mask,nbr):
        h,src = prior.HOLES(mask,nbr)
        v = sys._getframe(1).f_locals
        p,w = v['pl'],v['wn']
        i = np.flatnonzero(v['new'] & ~p.cont)
        assert self.sim.new_crust[w[i]].all()
        self.sums['ridge'] += self.sim.g.area[i].sum()/1e6
        self.sums['repeated'] += len(i)-len(np.unique(w[i]))
        return h,src


def run(start,joint):
    arm = 'incoming-unique' if joint else 'incoming'
    folder = OUT/f'{arm}-{start}'
    folder.mkdir(exist_ok=True,parents=True)
    expected = {r['age']:r for r in map(json.loads,(BASE/'history.jsonl').read_text().splitlines())}
    short = None
    with patch.object(forced,'_restore_driver',prior.initializer):
        if start==250:
            s,hosts,short = win.start(ROOT)
            s.network_rule = forced.DEFAULT_NETWORK_RULE
            forced.configure_motion(s,crossing_rule='incoming')
        else:
            s,hosts = forced.resume(ROOT,start,BASE if start==42 else OLD)
            s.crossing_rule = 'incoming'
    assert win.digest(s.state())==expected[start]['digest']
    assert ocean_area.claim_rule(s)=='footprint' and s.retain_continents and s.conserve_refills
    contact = prior.Contact(s,'unique') if joint else None
    m = Watch(s)
    end = 70 if start==100 else 0
    with (folder/f'replay-{start}.jsonl').open('w') as log, patch.object(prior.replay,'OUT',folder), \
         patch.object(mf.SlabRecord,'deposit',prior.replay.watch), patch.object(forced,'change_host',m.change), \
         patch.object(prior.composition,'plate_holes',m.holes), \
         patch.object(forced,'load_stage',contact.stage if joint else forced.load_stage), \
         patch.object(forced,'transfer',contact.transfer if joint else forced.transfer), \
         (patch.object(s,'_ocean_polarity',contact.ocean) if joint else nullcontext()), \
         (patch.object(s,'_pair_polarity',contact.boundary) if joint else nullcontext()):
        for age in range(start-1,end-1,-1):
            m.reset()
            hosts,stats = win.advance(s,hosts,short,age+1,ROOT)
            ids = {p.id:k for k,p in hosts.items()}
            ids.update(getattr(s,'remnants',{}))
            info = dict(age=age,ids=ids,supply=s.slab_supply,**m.stats(),**prior.diagnostics(s),
                        volume=s.continental_volume()/1e9,continent=s.g.area[s.world['cont']].sum()/1e12,
                        digest=win.digest(s.state()))
            if age<=239:
                info['mismatch'] = stats['mismatch_pct']
            print(json.dumps(info,default=lambda a:a.item()),file=log,flush=True)
            if age%5==0 or age==start-1:
                np.savez_compressed(folder/f'surface-{age}.npz',raw=s._surface[1],H=s.mantle.flow.H,
                                    cont=np.packbits(s.world['cont']))
                print(arm,age,round(info['peak']),info['supply'].get('covered'),flush=True)
            if start==250 and age in (100,42):
                forced.save_checkpoint(ROOT,folder,s,hosts)
            if age==0:
                flow = s.mantle.flow
                loads = flow.record.layer_loads(flow.z_cut,len(flow.radii),s.g.radius,flow.lmax,factor=flow.factor)
                np.testing.assert_allclose(flow.kernels.surface(loads)[0]/flow.rho_m,flow.H,atol=1.e-7)
                np.savez_compressed(folder/'loads.npz',radii=flow.radii,loads=loads)


if __name__=='__main__':
    for start in map(int,sys.argv[2:]):
        run(start,sys.argv[1]=='joint')
