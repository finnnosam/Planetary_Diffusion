"""Re-observe short prescribed histories without rewriting their old records."""
import sys
from unittest.mock import patch
import numpy as np
from run256 import OUT,save
from earth244 import PATHS,run242
from control242 import records
from verify244 import restart


def run(start,end):
    prior = PATHS['local']
    old = records(prior,[250])
    name = f'branch-{start}'
    dest = OUT/name
    with patch.multiple(run242,OUT=OUT,restore=lambda t,_:restart('local',t,prior),FULL=prior):
        run242.run(start,end,'raster',name)
    now = records(dest,[start])
    rows = []
    for t in range(start-1,end-1,-1):
        assert now[t]['digest']==old[t]['digest']
        assert now[t]['supply']==old[t]['supply']
        with np.load(prior/f'loss-{t:03}.npz') as a,np.load(dest/f'loss-{t:03}.npz') as b:
            for k in a.files:
                np.testing.assert_array_equal(a[k],b[k])
            for i in np.flatnonzero((b['over']!=b['front_over'])&(b['front_over']>=0)):
                stage = int(-b['front_time'][i])
                old_pid = old[stage]['ids'].get(str(b['front_over'][i]),-1)
                rows.append(dict(t=t,stage=stage,cell=b['cell'][i],speed=b['speed'][i]*1000,
                                 donor=old[stage]['ids'].get(str(b['front_down'][i]),-1),
                                 matched=old_pid,confirmed=old[t]['ids'].get(str(b['over'][i]),-1)))
    if rows:
        save(dest/'changes.csv',rows)
    print('verified',start,end,len(rows))


if __name__=='__main__':
    run(*map(int,sys.argv[1:]))
