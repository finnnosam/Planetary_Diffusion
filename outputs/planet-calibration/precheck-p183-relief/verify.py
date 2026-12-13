"""Check fresh CLI initialization, saved forcing, and the ten-step prescribed replay."""
import json
import numpy as np
from history import OUT, controls, restored, equirect_nodes, reduce_grid


def verify():
    root,probe = OUT/'verified',OUT/'attached-mean-0'
    data = json.loads((root/'initial.json').read_text())
    assert data['mean_start'] and not data['slabs_only']
    for file in ('initial.npz','relief.npz'):
        ref = controls('attached')[0] if file=='initial.npz' else probe
        with np.load(root/file) as a,np.load(ref/file) as b:
            for k in a.files:
                np.testing.assert_array_equal(a[k],b[k])
    s,_ = restored(root,None,True)
    np.testing.assert_array_equal(s.state()['elevation_m'],np.load(probe/'start.npy'))
    np.testing.assert_allclose(s.mantle.air(-250),s.mantle.flow.h_air,atol=1.e-9)
    np.testing.assert_array_equal(s.mantle._knots_at(s.mantle.unplaced,-210),np.load(probe/'future.npy'))
    with np.load(probe/'240.npz') as f:
        z = f['current_z'].astype(np.float32)
    np.testing.assert_array_equal(reduce_grid(z[equirect_nodes(s.g,720)],4),np.load(root/'prescribed.npy')[10])
    replay = json.loads((root/'replay.json').read_text())
    logs = [json.loads(r) for r in (probe/'history.jsonl').read_text().splitlines()]
    for actual,ref in zip(replay['prescribed']['series'],logs[:11],strict=True):
        for key in ('peak','minimum','volume_km3','continent','land'):
            assert actual[key]==ref[key]
    print('Matched starting arrays, initial field, next draw, prescribed monitoring and 240 Ma map.')
    assert replay['mean_start']


if __name__=='__main__':
    verify()
