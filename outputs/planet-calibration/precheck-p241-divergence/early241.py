"""Where did the 228 Ma sample form? Track the actual stencil through host moves."""
import sys
from unittest.mock import patch
import numpy as np
from trace241 import ROOT, OUT, FULL, forced, win, prior, save, read
from birth235 import coords, previous
from age235 import sample
from planet_grid.fields import nearest_nodes, rotation


def main():
    with patch.object(forced,'_restore_driver',prior.initializer):
        s,hosts,short = win.start(ROOT)
        s.network_rule = forced.DEFAULT_NETWORK_RULE
        forced.configure_motion(s)
    expected = {r['age']:r for r in read(FULL/'replay-250.jsonl')}
    g = s.g
    n = g.size
    lon,lat = coords(g.xyz)
    moves,births = {},{}
    def move(a,i,b,j):
        transfers.append(np.array([a.id*n+i,b.id*n+j]))
    def holes(mask,nbr):
        v = sys._getframe(1).f_locals
        p = v['pl']
        i = np.flatnonzero(v['new'] & ~p.cont)
        w = v['wn'][i]
        assert s.new_crust[w].all()
        births[t].update(zip(p.id*n+i,w))
        return prior.HOLES(mask,nbr)
    assert not getattr(s,'_on_host_move',None)
    s._on_host_move = move
    with patch.object(prior.composition,'plate_holes',holes):
        for t in range(249,227,-1):
            transfers,births[t] = [],{}
            hosts,_ = win.advance(s,hosts,short,t+1,ROOT)
            moves[t] = np.hstack(transfers+[np.empty((2,0),int)])
            assert win.digest(s.state())==expected[t]['digest']
            if t%5==0:
                print(t,flush=True)
    w = s._forward_nodes(next(p for p in s.plates if p.id==0))[95492]
    k = s.owner_slot[w]
    p = s.plates[k]
    ws,cs,wt = s._tent[k]
    j = np.searchsorted(ws,w)
    assert ws[j]==w and not s.new_crust[w]
    model = s.t-s.world['born'][w]
    np.testing.assert_allclose(model,(s.t-p.born[cs[j]])@wt[j],atol=1.e-4)
    print('Sample',w,model,sample(np.array([228]),lon[[w]],lat[[w]]))
    rows = []
    for site in np.unique(cs[j]):
        addr = p.id*n+site
        for t in range(228,250):
            if addr in births[t]:
                break
            addr = previous(np.array([addr]),moves[t])[0]
        assert -p.born[site]==t
        node = births[t][addr]
        with np.load(ROOT/f'stages/{t+1:03}.npz') as stage:
            xyz = np.array([g.xyz[node]@rotation(v/a,a) if a else g.xyz[node]
                            for v,a in zip(stage['omega'],np.linalg.norm(stage['omega'],axis=1))])
            owner = stage['owner'][nearest_nodes(g,xyz)]
            hits = stage['ids'][owner==stage['ids']]
            row = dict(grid=p.id,site=site,weight=wt[j][cs[j]==site].sum(),birth=t,origin=addr//n,
                       index=addr%n,node=node,lon=lon[node],lat=lat[node],
                       reference=sample(np.array([t]),lon[[node]],lat[[node]])[0],
                       rigid=' '.join(map(str,hits)),unresolved=int(((owner<0)|np.isin(owner,stage['missing'])).sum()))
            print(row,flush=True)
            rows.append(row)
    save(OUT/'early.csv',rows)


if __name__=='__main__':
    main()
