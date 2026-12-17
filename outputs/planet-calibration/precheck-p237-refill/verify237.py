"""Read the actual world sampler and compare five early frames with archived mapped ages."""
from unittest.mock import patch
import json
import numpy as np
from replay237 import OUT,BASE,KEYS,ROOT,win,forced,initializer
from birth235 import coords, save
from age235 import sample


def main(arm):
    with patch.object(forced,'_restore_driver',initializer):
        s,hosts,short = win.start(ROOT)
        s.network_rule = forced.DEFAULT_NETWORK_RULE
        forced.configure_motion(s)
    if arm!='copy':
        s.p['claim_rule'] = arm
    folder = OUT/f'{arm}-250'
    rows = {r['age']:r for r in map(json.loads,(folder/'replay-250.jsonl').read_text().splitlines())}
    g = s.g
    lon,lat = coords(g.xyz)
    out = []
    for age in range(249,227,-1):
        hosts,_ = win.advance(s,hosts,short,age+1,ROOT)
        if age>232:
            continue
        w = rows[age]['world'][-1]
        assert w==s._forward_nodes(next(p for p in s.plates if p.id==0))[KEYS[-1]]
        k = s.owner_slot[w]
        ws,cs,wt = s._tent[k]
        j = np.searchsorted(ws,w)
        read = '' if s.new_crust[w] else ' '.join(map(str,cs[j].tolist()))
        if read:
            assert ws[j]==w
        ref = sample(np.full(g.size,age),lon,lat)
        valid = np.isfinite(ref)&~s.world['cont']
        local = valid&((g.xyz@g.xyz[w])>np.cos(500e3/g.radius))
        model = s.t-s.world['born']
        def mae(m):
            return np.average(abs(model[m]-ref[m]),weights=g.area[m])
        if age==230:
            with np.load(folder/f'surface-{age}.npz') as f:
                np.testing.assert_array_equal(f['raw'],s._surface[1])
        r = dict(age=age,world=w,grid=s.plates[k].id,read=read,gap=s.new_crust[w],reference=ref[w],
                 sampled=model[w],near_km2=g.area[local].sum()/1e6,near_mae=mae(local),
                 global_km2=g.area[valid].sum()/1e6,global_mae=mae(valid))
        print(r,flush=True)
        out.append(r)
    save(OUT/f'{arm}-verify.csv',out)


if __name__=='__main__':
    import sys
    main(sys.argv[1])
