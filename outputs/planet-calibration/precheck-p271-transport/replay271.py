"""Read the front carried with a paid parent during the original local replay."""
from unittest.mock import patch
from base271 import OUT,np,save
from verify244 import restart,PATHS,win,ROOT,records,mf,prior
import json
import subprocess
import verify231 as old
import trace234


def main(start=232,end=205):
    path = PATHS['local']
    dest = OUT/'fronts'
    dest.mkdir(exist_ok=True)
    def init(root):
        changes = old.motion_parameters(None)
        s,meta = old.historical(root/'initial.npz',0,changes,sim_class=win.Driven)
        old.restore(root,s)
        meta.update(changes=changes,params_effective=json.loads(json.dumps(s.p)))
        expected = json.loads((old.OUT/'lagged/params.json').read_text())
        assert meta['params_effective']==dict(expected,slab_transport='kinematic')
        return s,meta
    # Reproduce the pre-269 arithmetic only in this historical replay.
    source = '22f8872:packages/planet-tectonics/src/planet_tectonics/mantle_flow.py'
    archived = {}
    exec(compile(subprocess.check_output(['git','show',source]),source,'exec'),archived)
    with patch.object(mf,'FlowKernels',archived['FlowKernels']),patch.object(prior,'initializer',init):
        s,hosts,_ = restart('local',start,path)
    original = records(path,[250])
    rows = []
    with patch.object(trace234,'OUT',dest), patch.object(mf.SlabRecord,'deposit',trace234.watch):
        for t in range(start-1,end-1,-1):
            hosts,_ = win.advance(s,hosts,None,t+1,ROOT)
            saved = original[t]
            ids = {p.id:k for k,p in hosts.items()}
            ids.update(getattr(s,'remnants',{}))
            assert {str(k):v for k,v in ids.items()}==saved['ids']
            exact = win.digest(s.state())==saved['digest']
            assert s.slab_supply==saved['supply'],t
            name = f'loss-{t:03}.npz'
            with np.load(dest/name) as new,np.load(path/name) as original_loss:
                for k in original_loss.files:
                    np.testing.assert_array_equal(new[k],original_loss[k],err_msg=f'{t} {k}')
                rows.append(dict(ma=t,digest=exact,count=len(new['mass']),area=new['area'].sum(),
                                 known=np.isfinite(new['front_time']).sum()))
            print(t,rows[-1],flush=True)
    save(OUT/'replay.csv',rows)


if __name__=='__main__':
    main()
