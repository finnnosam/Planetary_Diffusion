"""What happens to the incoming material columns at the original world samples?"""
import sys
import numpy as np
from control242 import OUT, PREV, ROOT, records, restore, win, save
from audit240 import table


def follow(start,end,name='history'):
    path = OUT/name
    log = records(path,[250])
    s,hosts,_ = restore(start,path)
    sites = [int(r['node']) for r in table(PREV,'earth-contacts') if r['arm']=='full' and int(r['t'])==start-1]
    targets,rows = {},[]
    compose = s._world_from
    def observe(idx,claimed,*args,**kwargs):
        if t==start-1:
            for k,p in enumerate(s.plates):
                if log[t]['ids'].get(str(p.id))==901:
                    for w in sites:
                        if claimed[k,w]:
                            i = idx[k,w]
                            targets[p.id,int(i)] = w
        return compose(idx,claimed,*args,**kwargs)
    def move(src,old,dst,new):
        for i,j in zip(old,new):
            w = targets.pop((src.id,i),None)
            if w is not None:
                targets[dst.id,j] = w
    s._world_from = observe
    s._on_host_move = move
    for t in range(start-1,end-1,-1):
        hosts,_ = win.advance(s,hosts,None,t+1,ROOT)
        assert win.digest(s.state())==log[t]['digest'] and s.slab_supply==log[t]['supply']
        plates = {p.id:p for p in s.plates}
        ids = log[t]['ids']
        for (grid,i),w in list(targets.items()):
            p = plates.get(grid)
            alive = p is not None and p.mask[i]
            node = s._forward_nodes(p)[i] if p else None
            rows.append(dict(t=t,w=w,grid=grid,site=i,plate=ids.get(str(grid),-1),alive=int(alive),
                             under=p.under[i] if alive else -1,km2=p.ocean_m2[i]/1e6 if alive else 0,
                             projected=node,over=ids.get(str(s.material_owner[node]),-1) if p else -1))
            if not alive:
                targets.pop((grid,i))
        print(t,len(targets),flush=True)
    save(path/f'follow-{start}.csv',rows)


if __name__=='__main__':
    follow(*map(int,sys.argv[1:3]),*sys.argv[3:])
