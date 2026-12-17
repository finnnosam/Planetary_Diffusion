"""Invert the actual removals, host changes and welds through the pass 231 link archive."""
import numpy as np
from trace234 import BASE, OUT, ROOT, save
from compare234 import ledger, coords
from links import Links, SPLIT, SEAM, MIX
from scripts.earth_event_paths import previous, find
from planet_grid.sphere_graph import CubeSphere


def origins(d,sel):
    # Addresses are after transfers but immediately before physical removal.
    n = CubeSphere(217).size
    key = (d['down'][sel]*n+d['site'][sel]).astype('i8')
    confirm = d['confirmation'][sel]
    start = -d['born'][sel]
    origin = np.full_like(key,-1)
    first = np.full_like(key,-1)
    flag = np.zeros(len(key),'u1')
    moves = np.zeros_like(key)
    last_transfer = np.full_like(key,-1)
    donor_grid = np.full_like(key,-1)
    for t in range(int(confirm.min()),251):
        with np.load(BASE/f'{t:03}.npz') as f:
            live = (confirm<t)&(origin<0)
            assert find(f['live'].cumsum(),key[live])[1].all()
            if t==250:
                origin[live],first[live] = key[live],250
                break
            removed = f['removed']
            new = confirm==t
            assert np.isin(key[new],removed).all()
            active = new|live
            entered = find(f['entered'].cumsum(),key)[1]
            assert entered[new].all()
            # A reactivated address is a new cell, even if the local index existed earlier.
            created = live&(~entered|np.isin(key,removed))
            origin[created],first[created] = key[created],t
            i = np.flatnonzero(active&~created)
            old = previous(key[i],f['moves'])
            recent = (moves[i]==0)&(old!=key[i])
            last_transfer[i[recent]] = t
            donor_grid[i[recent]] = old[recent]//n
            moves[i] += old!=key[i]
            marks = np.zeros(len(i),'u1')
            for j in reversed(range(int(f['count']))):
                Links(*(f[f'{j}_{k}'] for k in ('dst','src','flags'))).reverse(old,marks)
            key[i] = old
            flag[i] |= marks
    with np.load(ROOT/'initial.npz') as initial:
        owner,age = initial['owner'],initial['ages']
    inherited = first==250
    assert (owner[origin[inherited]%n]==origin[inherited]//n).all()
    np.testing.assert_allclose(age[origin[inherited]%n],start[inherited]-250,atol=.0001)
    return first,origin,flag,moves,last_transfer,donor_grid


def main():
    d = ledger()
    j = d['mid']
    first,origin,flag,moves,last_transfer,donor_grid = origins(d,j)
    lon,lat = coords(d['pos'][j])
    x,y = coords(d['cross'][j])
    row = np.column_stack((first,origin))
    _,ix,count = np.unique(row,axis=0,return_inverse=True,return_counts=True)
    repeats = count[ix]
    start = -d['born'][j]
    groups = {'middle':np.ones(j.sum(),bool),'pulse':d['pulse'][j]}
    groups.update({str(k):groups['pulse']&(d['donor'][j]==k) for k in (301,926)})
    summary = []
    for name,take in groups.items():
        m = d['mass'][j]
        def share(mask):
            return m[mask&take].sum()/m[take].sum()
        summary.append(dict(group=name,count=take.sum(),kg=m[take].sum(),moved=share(moves>0),
                            initial=share(first==250),ridge=share((first<250)&(abs(first-start)<.0001)),
                            older_at_activation=share((first<250)&(start>first+.0001)),
                            split=share((flag&SPLIT)!=0),ambiguous=share((flag&(SEAM|MIX))!=0),
                            shared_origin=share(repeats>1),max_uses=repeats[take].max()))
    save(OUT/'lineage.csv',summary)
    cols = {k:v[j] for k,v in d.items() if v.ndim==1}
    cols.update(trench_lon=lon,trench_lat=lat,cross_lon=x,cross_lat=y,first=first,origin=origin,
                flags=flag,moves=moves,uses=repeats,last_transfer=last_transfer,donor_grid=donor_grid)
    save(OUT/'sources.csv',[dict(zip(cols,vals)) for vals in zip(*cols.values())])


if __name__=='__main__':
    main()
