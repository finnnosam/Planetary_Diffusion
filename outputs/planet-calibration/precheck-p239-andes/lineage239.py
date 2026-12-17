"""Identify births, transfers and irreversible removals without using age as identity."""
from collections import Counter, defaultdict
import numpy as np
from trace239 import OUT, ARMS, IDS, CubeSphere, records, save


def cohorts(g):
    left,right = [records(g,path) for path in ARMS.values()]
    hits = defaultdict(list)
    for key,t,ok,w in right:
        hits[key].append((t,ok))
    rows = []
    for key,t,ok,w in left:
        a = hits[key]
        if ok and t<=22 and ((key[0]==5 and len(a)==1 and not a[0][1]) or (key[0]==59 and not a)):
            rows.append((*key,t,a[0][0] if a else -1,w))
    x = np.array(rows)
    np.testing.assert_allclose([x[x[:,0]==p,5].sum() for p in IDS],[1110229.0951323372,1146782.1394911918])
    return x


class History:
    def __init__(self,arm,end=0):
        self.end = end
        self.live,self.moves,self.back,self.new,self.lost = {},{},{},{},{}
        for t in range(42,end-1,-1):
            with np.load(OUT/arm/f'{t}.npz') as f:
                self.live[t] = {p:{int(i):(b,u,c) for i,b,u,c in f[f'live{p}']} for p in IDS if f'live{p}' in f}
                if t==42:
                    continue
                self.moves[t] = {(a,i):(b,j) for a,i,b,j in f['moves'] if a in IDS or b in IDS}
                self.back[t] = {v:k for k,v in self.moves[t].items()}
                assert len(self.moves[t])==len(self.back[t])
                adds = self.new[t] = {}
                for p in self.live[t]:
                    for i,gap,source,w in f[f'fill{p}']:
                        adds[p,i] = ('gap' if gap else 'copy',source,w)
                    for i,source in f[f'hole{p}']:
                        if i in self.live[t][p]:
                            adds[p,i] = ('hole',source,-1)
                self.lost[t] = {(a,i):(b,k,n,c>=0,x) for a,i,b,k,n,c,x,gone in
                                zip(*(f[s] for s in ('down','site','born','over','node','cell','area','gone'))) if gone}

    def origin(self,t,key,born):
        # Reverse each host transfer before moving to the preceding end state.
        assert self.lost[t][key][0]==born
        terminal = t
        while t<42:
            prior = self.back[t].get(key,key)
            if prior[0] not in IDS:
                return ('external',t,*prior,-1,-1)
            b,_,c = self.live[t+1][prior[0]][prior[1]]
            assert not c and b==born,(terminal,t,key,prior,born,b,c)
            t,key = t+1,prior
            if t<42 and key in self.new[t]:
                kind,donor,w = self.new[t][key]
                return kind,t,*key,donor,w
        return ('restart',42,*key,-1,-1)

    def follow(self,key,born):
        # Follow only checkpoint material. A new column at the same site is separate.
        for t in range(41,self.end-1,-1):
            key = self.moves[t].get(key,key)
            p,i = key
            if p not in IDS:
                return 'external',t,p,i,-1,-1
            if key in self.lost[t]:
                b,k,n,ok,x = self.lost[t][key]
                assert b==born
                return ('matched' if ok else 'unmatched'),t,p,i,k,x/1e6
            if p not in self.live[t] or i not in self.live[t][p] or key in self.new[t]:
                return 'other removal',t,p,i,-1,-1
            b,u,c = self.live[t][p][i]
            if c:
                return 'continental',t,p,i,-1,-1
            assert b==born
        return ('hidden' if u else 'exposed'),t,p,i,-1,-1

    def prior(self,t,key):
        for r in range(t,42):
            if key in self.moves[r]:
                return 'moved',r,*self.moves[r][key]
            if key in self.lost[r]:
                return 'consumed',r,-1,-1
        return 'empty',42,-1,-1


def report(g,end=0):
    h,k = [History(arm,end) for arm in ARMS]
    rows = []
    for p,i,b,t,u,w in cohorts(g):
        p,i,t,u = map(int,(p,i,t,u))
        if min(t,u if u>=0 else t)<end:
            continue
        key = (p,i)
        orig,r,a,j,src,node = h.origin(t,key,b)
        prev,when,host,target = h.prior(r,(a,j)) if orig in ('copy','hole','gap') else ('',-1,-1,-1)
        other = ('',-1,-1,-1,-1,-1) if u<0 else k.origin(u,key,b)
        fate = k.follow((a,j),b) if orig=='restart' else ('',-1,-1,-1,-1,-1)
        rows.append(dict(grid=p,site=i,born=b,t=t,u=u,km2=w,origin=orig,start=r,grid0=a,site0=j,
                         donor=src,node=node,prior=prev,when=when,to=host,target=target,
                         other=other[0],same=orig=='restart' and other[:4]==(orig,r,a,j),
                         fate=fate[0],age=fate[1],end_grid=fate[2],end_site=fate[3],over=fate[4],area=fate[5]))
    if end==0:
        save(OUT/'lineage.csv',rows)
    for p in IDS:
        print(p,Counter((x['origin'],x['grid0'],x['other'],x['same'],x['fate'],x['end_grid']) for x in rows if x['grid']==p))
        print(Counter((x['prior'],x['to']) for x in rows if x['grid']==p))


if __name__=='__main__':
    report(CubeSphere(217))
