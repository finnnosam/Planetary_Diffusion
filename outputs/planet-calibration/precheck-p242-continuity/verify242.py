"""Track actual checkpoint material separately from re-used addresses."""
import sys
from unittest.mock import patch
import numpy as np

from control242 import OUT, PREV, BASE, ROOT, records, restore, win, save, forced, prior
from audit240 import CASES, table, positive, removed


def fresh():
    """Compare the fresh-run configuration path with the continuity trial."""
    with patch.object(forced,'_restore_driver',prior.initializer):
        s,hosts,short = win.start(ROOT)
    s.network_rule = forced.DEFAULT_NETWORK_RULE
    forced.configure_motion(s,contact_rule='continuity')
    assert s.contact_rule=='continuity'
    log = records(OUT/'continuous',[250])
    for t in range(249,237,-1):
        hosts,info = win.advance(s,hosts,short,t+1,ROOT)
        assert win.digest(s.state())==log[t]['digest'] and s.slab_supply==log[t]['supply']
        if t<240:
            assert info['contact_rule']=='continuity'
        print('Verified',t,flush=True)


def track(name='verified'):
    path = OUT/name
    s,hosts,_ = restore(42,BASE)
    s.crossing_rule = 'incoming'
    s.contact_rule = 'geometry' if name=='verified' else 'continuity'
    good = {int(row['site']) for row in table(CASES,'results')
            if row['same']=='1' and float(row['represented'])>0}
    points = {(int(r['grid0']),int(r['site0'])):r for r in table(CASES,'lineage')
              if r['grid']=='5' and int(r['site']) in good}
    assert len(points)==478
    hits = []
    for t in range(41,-1,-1):
        plates = {p.id:p for p in s.plates}
        for (grid,site),r in points.items():
            p = plates[grid]
            assert p.mask[site] and not p.cont[site] and float(p.born[site])==float(r['born'])
        def move(src,old,dst,new):
            for i,j in zip(old,new):
                row = points.pop((src.id,i),None)
                if row is not None:
                    assert (dst.id,j) not in points
                    points[dst.id,j] = row
        s._on_host_move = move
        hosts,_ = win.advance(s,hosts,None,t+1,ROOT)
        frame = records(path,[42])[t]
        assert win.digest(s.state())==frame['digest'] and s.slab_supply==frame['supply']
        with np.load(path/f'loss-{t:03}.npz') as f:
            lost,deposits = removed(f),positive(f)
            for key in list(points):
                r = points[key]
                k = (*key,float(r['born']))
                if k not in lost:
                    continue
                points.pop(key)
                j = deposits.get(k)
                hits.append(dict(original=int(r['site']),grid=key[0],site=key[1],expected=int(r['u']),t=t,
                                 over=f['removed_over'][lost[k]],km2=0 if j is None else f['area'][j]/1e6))
        print(t,len(hits),flush=True)
    save(path/'lineage.csv',hits)
    print(len(points),'left',sum(r['km2']>0 for r in hits),'positive',
          sum(r['expected']==r['t'] for r in hits),'same date',sum(r['km2'] for r in hits),'km²')


def restart(name,start,end):
    path = OUT/name
    log = records(path,[250 if name in ('history','continuous') else 42])
    s,hosts,_ = restore(start,path)
    expected = 'continuity' if name in ('continuous','final42') else 'geometry'
    assert s.contact_rule==expected and win.digest(s.state())==log[start]['digest']
    vote = s._ocean_polarity
    claims = []
    def observe(claimed,cont,ages,nclaim,top):
        result = vote(claimed,cont,ages,nclaim,top)
        for row in table(PREV,'earth-contacts'):
            if row['arm']!='full' or int(row['t'])!=t or t not in (63,29):
                continue
            w = int(row['node'])
            for k in np.flatnonzero(claimed[:,w]):
                pid = s.plates[k].id
                claims.append(dict(t=t,node=w,grid=pid,plate=log[t]['ids'].get(str(pid),-1),
                                   age=ages[k,w],cont=cont[k,w],top=int(result[w]==k)))
        return result
    s._ocean_polarity = observe
    for t in range(start-1,end-1,-1):
        hosts,info = win.advance(s,hosts,None,t+1,ROOT)
        assert win.digest(s.state())==log[t]['digest'] and s.slab_supply==log[t]['supply']
        for key in ('transform_reads','attached_overlaps','attached_edges','continued_burials'):
            if key not in log[t]:
                continue
            assert info[key]==log[t][key]
        for w in {231:[194154,194155],230:[194373],228:[194807]}.get(t,[]):
            k = s.owner_slot[w]
            p = s.plates[k]
            ws,cs,wt = s._tent[k]
            j = np.searchsorted(ws,w)
            assert ws[j]==w and not s.new_crust[w]
            age = s.t-p.born[cs[j]]
            np.testing.assert_allclose(age@wt[j],s.t-s.world['born'][w],atol=.0001)
            print(t,w,p.id,cs[j],age,wt[j],flush=True)
        print('Verified',t,flush=True)
    if claims:
        save(path/f'claims-{start}.csv',claims)


if __name__=='__main__':
    if sys.argv[1:]==['fresh']:
        fresh()
    elif len(sys.argv)==2:
        track(sys.argv[1])
    elif len(sys.argv)>1:
        restart(sys.argv[1],*map(int,sys.argv[2:]))
    else:
        track()
