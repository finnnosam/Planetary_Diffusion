"""Verify that the public connected-coasts option reproduces the independently built probe."""
import json
import numpy as np
from ridge import OUT, read_earth, metrics
from scripts.earth_start import comparison


def verify():
    root = OUT/'verified'
    probe = OUT/'attached'
    for name in ('initial.npz','slabs.npz','relief.npz'):
        with np.load(root/name) as left, np.load(probe/name) as right:
            assert set(left.files)==set(right.files)
            for key in left.files:
                np.testing.assert_array_equal(left[key],right[key])
    info = json.loads((root/'initial.json').read_text())
    assert info['coast_fit']['method']=='attached'
    logs = [json.loads(line) for line in (probe/'run.jsonl').read_text().splitlines()]
    replay = json.loads((root/'replay.json').read_text())
    for mode in ('prescribed','free'):
        maps = np.load(root/f'{mode}.npy')
        rows = replay[mode]['series']
        assert len(maps)==len(rows)==11
        if mode=='prescribed':
            for row,expected in zip(rows,logs[:11],strict=True):
                for k in ('peak','minimum','t','continent','land','volume_km3'):
                    assert row[k]==expected[k],(k,row[k],expected[k])
        for age in (250,245,240):
            z = maps[250-age]
            if mode=='prescribed' or age==250:
                np.testing.assert_array_equal(z,np.load(probe/f'{age}.npy'))
            print(mode,age,np.round(metrics(comparison(read_earth(age),z)['1'],'raw'),2))


if __name__=='__main__':
    verify()
