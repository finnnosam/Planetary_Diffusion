"""Explain discrepancies between live-world and payment-site thermal root counts."""
import numpy as np
from unittest.mock import patch

from scripts.earth_windows import OUT,water
from scripts.earth_event_atlas import save
from generated import Read,PREVIEW,ORIGINAL,composition,pb


class Exact(Read):
    def _spread_collision(self,d):
        result=super()._spread_collision(d)
        self.arrived=result.copy()
        return result


def check(seed):
    s=pb.restore(PREVIEW/f'seed{seed}.npz',217,seed,2)
    s.__class__=Exact
    s.p['collision_lithosphere']='material'
    n=s.g.size
    at={}
    def capture(pl,gain,cleared,t,p):
        m=pl.mask & pl.cont & (gain>0.) & np.isfinite(pl.therm)
        at[pl.id]=np.flatnonzero(m),gain[m]
        ORIGINAL(pl,gain,cleared,t,p)
    with patch.object(composition,'_collision_roots',capture):
        s.step()
    water(s)
    # All raw credits and their addresses, before the consumer's second pass.
    world=np.flatnonzero((s.arrived>0.) & ~s.new_crust)
    src=s._claim_idx[s.owner_slot[world],world]
    key=s.owner[world]*n+src
    expected=np.unique(key[s.world['cont'][world]&np.isfinite(s.world['therm'][world])])
    paid=np.concatenate([v[0]+k*n for k,v in at.items()])
    differ=[]
    matched=0
    for pl in s.plates:
        ix,amount=at[pl.id]
        this=(s.owner[world]==pl.id)
        v=np.bincount(src[this],weights=s.arrived[world[this]],minlength=n)
        np.testing.assert_allclose(v[ix],amount*s.g.area[ix],rtol=1.e-12)
        for w in np.union1d(ix[~(pl.mask[ix]&pl.cont[ix])],
                             np.setxor1d(paid,expected)[np.setxor1d(paid,expected)//n==pl.id]%n):
            i=world[this&(src==w)]
            differ.append(dict(seed=seed,plate=pl.id,index=w,paid=w in ix,
                          mask=pl.mask[w],continental=pl.cont[w],under=pl.under[w],
                          nodes=len(i),read_cont=int(s.world['cont'][i].sum()),m3=v[w],
                          first=i[0] if len(i) else -1))
        matched+=int(np.sum(pl.mask[ix]&pl.cont[ix]))
    print(seed,len(paid),len(expected),matched,differ[:3],flush=True)
    return differ


if __name__=='__main__':
    data=check(1006)
    if data:
        save(OUT/'consumed-1006.csv',data)
