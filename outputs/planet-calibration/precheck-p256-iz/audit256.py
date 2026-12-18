"""Read retained observations and verify physical payloads across prescribed restarts."""
import numpy as np
from run256 import OUT,PRIOR,read,save
from earth244 import PATHS
from control242 import records
from compare234 import ledger,matched_pair
from hosts254 import velocity,reconstruction
from path250 import load


def compare(start,end,old,d,model):
    dest = OUT/f'branch-{start}'
    data = ledger(dest,start,end,prior_rows=old)
    ix = np.flatnonzero((d['confirmation']<start)&(d['confirmation']>=end))
    for k in ('mass','entry','speed','pos','direction','age','area','confirmation','source'):
        if k=='entry':
            np.testing.assert_array_equal(data[k],-d['burial'][ix])
        else:
            np.testing.assert_array_equal(data[k],d[k][ix])
    ids = {i:j for j,i in enumerate(ix)}
    for row in read(PRIOR/'residuals.csv'):
        i = int(row['index'])
        if i not in ids:
            continue
        j = ids[i]
        t = int(-data['front_time'][j])
        a,b = data['donor'][j],data['host'][j]
        assert a==old[t]['ids'][str(data['front_down'][j])]
        assert b==old[t]['ids'][str(data['front_over'][j])]
        q = data['pos'][j]
        val = (velocity(model,a,t+1,q)-velocity(model,b,t+1,q))@data['direction'][j]
        speed = data['speed'][j]*1000
        assert abs(speed-val)<.01
        yield dict(index=i,stage=t,burial=d['burial'][i],confirmation=d['confirmation'][i],
                   donor=a,matched=b,confirmed=d['host'][i],speed=speed,computed=val)
    valid = np.isfinite(data['front_time'])
    changed = (data['host']!=d['host'][ix])|(data['donor']!=d['donor'][ix])
    assert not (changed&~valid).any()
    print(start,end,'same payload',len(ix),'known',valid.sum(),'changed',changed.sum())


def check():
    old = records(PATHS['local'],[250])
    d = load('local')
    model,_ = reconstruction()
    # A motion identifier can be retired in between the two dates.
    sample = dict(down=[1],over=[3],entry=np.array([-8.]),front_time=np.array([-9.]),
                  front_down=np.array([1]),front_over=np.array([2]))
    row = dict(ids={'1':1,'3':3})
    np.testing.assert_array_equal(matched_pair(sample,{9:dict(ids={'1':1,'2':2})},row),[[1],[2]])
    np.testing.assert_array_equal(matched_pair(sample,{},row),[[-1],[-1]])
    np.testing.assert_array_equal(matched_pair(dict(down=[1],over=[3],entry=[-8]),{},row),[[1],[3]])
    rows = [v for a,b in [(64,58),(100,93),(232,103)] for v in compare(a,b,old,d,model)]
    assert len(set(r['index'] for r in rows))==12
    save(OUT/'verified.csv',rows)


if __name__=='__main__':
    check()
