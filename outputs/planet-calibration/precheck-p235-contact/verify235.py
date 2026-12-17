"""Check intermediate reconstructed dates against the original live plate rasters."""
import numpy as np
from unittest.mock import patch
from contact235 import OUT, OLD, BASE, ROOT, forced, initializer, save


def main():
    with np.load(OUT/'provenance.npz') as f:
        t,q,key = f['tracks'][:,:3].T.astype(int)
    ok = abs(np.load(OUT/'audit.npz')['error'])<.001
    birth = np.load(OUT/'along.npy')+t
    rows = []
    for age in (120,100,90,85):
        with patch.object(forced,'_restore_driver',initializer):
            sim,_ = forced.resume(ROOT,age,BASE if age==85 else OLD)
        j = (t==age)&ok[q]
        ids,idx = np.unique(key[j],return_index=True)
        cells = {p.id:p for p in sim.plates}
        recorded = np.array([-cells[k//sim.g.size].born[k%sim.g.size] for k in ids])
        diff = abs(recorded-birth[j][idx])
        rows.append(dict(age=age,addresses=len(ids),match=(diff<.001).sum(),max_myr=diff.max()))
        print(rows[-1],flush=True)
    save(OUT/'checkpoints.csv',rows)


if __name__=='__main__':
    main()
