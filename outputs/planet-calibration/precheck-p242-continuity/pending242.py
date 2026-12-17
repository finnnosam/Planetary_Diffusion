"""Isolate re-exposure of a still descending, jointly claimed column. Diagnostic only."""
import numpy as np
from control242 import OUT, ROOT, records, restore, win, save
from audit240 import table
from planet_grid.fields import nearest_nodes


def probe():
    path = OUT/'history'
    log = records(path,[250])
    s,hosts,_ = restore(64,path)
    g = s.g
    base = s._ocean_polarity
    tracked = {int(r['site']):int(r['w']) for r in table(path,'follow-64') if r['t']=='63'}
    rows = []
    def apply(claimed,cont,ages,nclaim,top):
        result = base(claimed,cont,ages,nclaim,top)
        pending = s._slab_pending
        if pending is None:
            return result
        key,born,_,_,direction,*_ = pending
        down,site = divmod(key,g.size)
        slot = {p.id:k for k,p in enumerate(s.plates)}
        for pid in np.unique(down):
            if pid not in slot or pid not in frame:
                continue
            k = slot[pid]
            p = s.plates[k]
            j = np.flatnonzero(down==pid)
            i = site[j]
            prev = nearest_nodes(g,g.xyz[i]@frame[pid].T)
            w = s._forward_nodes(p)[i]
            eligible = (p.mask[i]&(p.under[i]>0)&(p.ocean_m2[i]>0)&(p.born[i]==born[j])&
                        (nclaim[w]==2)&claimed[k,w]&~(claimed[:,w]&cont[:,w]).any(0)&(result[w]==k))
            for host in np.unique(cover[prev[eligible]]):
                if host==pid or host not in slot:
                    continue
                b = slot[host]
                a = np.flatnonzero(eligible&(cover[prev]==host)&claimed[b,w])
                v = np.cross(p.omega(g.radius)-s.plates[b].omega(g.radius),g.xyz[w[a]])
                positive = (v*direction[j[a]]).sum(1)>0
                result[w[a[positive]]] = b
        return result
    s._ocean_polarity = apply
    for t in range(63,55,-1):
        frame = {p.id:p.Q.copy() for p in s.plates}
        cover = s.material_owner.copy()
        hosts,_ = win.advance(s,hosts,None,t+1,ROOT)
        p = next(p for p in s.plates if p.id==21)
        matched = s._slab_pending[0] if s._slab_pending is not None else []
        for i,w in tracked.items():
            rows.append(dict(t=t,w=w,site=i,under=p.under[i] if p.mask[i] else -1,
                             matched=int(21*g.size+i in matched)))
        print(t,[(r['under'],r['matched']) for r in rows[-9:]],flush=True)
    save(OUT/'pending.csv',rows)


if __name__=='__main__':
    probe()
