"""Compare the integrated driver against saved experimental inputs and outcomes."""
import csv
import json
import shutil
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from planet_grid.paths import OUTPUTS
from planet_grid.sphere_graph import CubeSphere
from scripts import earth_forced as forced, earth_network, earth_windows as win

ROOT = OUTPUTS/'earth-response-211'/'physical'
ARM = 'material-215-full'
EXPECTED = OUTPUTS/'earth-carriers-222'/'85'


class Addresses(win.Addresses):
    def _rift(self):
        result = super()._rift()
        if self.t == 0:
            # The motion-domain ID may differ from the reader's material grid.
            ok = self.reader >= 0
            self.reader[ok] = self.material_owner[ok]*self.g.size + self.reader[ok]%self.g.size
        return result


def replay():
    sim, hosts = forced.resume(ROOT, 85, ARM)
    assert sim.network_rule == 'nearest'
    sim.network_rule = forced.DEFAULT_NETWORK_RULE
    sim.__class__ = Addresses
    with (EXPECTED/'persist.csv').open() as stream:
        rows = list(csv.DictReader(stream))
    assert len(rows) == 85
    for t, row in zip(range(85, 0, -1), rows, strict=True):
        assert int(row['older']) == t
        sim.moves = []
        hosts, info = forced.drive(sim, hosts, ROOT/'stages', t)
        assert info['network_rule'] == 'persist'
        for k, field in [('network_changed_km2', 'changed_mkm2'), ('transfer_km2', 'transfer_mkm2')]:
            np.testing.assert_allclose(info[k]/1e6, float(row[field]), rtol=1e-13)
        win.water(sim)
        name = f'{t-1:03}.npz'
        with np.load(EXPECTED/'persist'/name) as f:
            np.testing.assert_array_equal(win.keys(sim), f['live'].cumsum())
            np.testing.assert_array_equal(sim.entered, f['entered'].cumsum())
            moves = np.concatenate(sim.moves+[np.empty((2, 0), int)], axis=1)
            np.testing.assert_array_equal(moves, f['moves'])
            plates = sorted(sim.plates, key=lambda p: p.id)
            np.testing.assert_array_equal([p.id for p in plates], f['ids'])
            np.testing.assert_array_equal([p.Q for p in plates], f['Q'])
            if t == 1:
                np.testing.assert_array_equal(sim.reader, f['reader'])
                np.testing.assert_array_equal(sim.state()['elevation_m'], f['z'])
        if (t-1) % 5 == 0:
            with np.load(EXPECTED/'persist-audit'/name) as f:
                np.testing.assert_array_equal(sim._surface[1], f['z'])
            print(t-1, 'Ma verified', flush=True)
        if t == 41:
            with TemporaryDirectory(dir=OUTPUTS) as tmp:
                del sim.entered, sim.moves
                forced.save_checkpoint(ROOT, Path(tmp), sim, hosts)
                sim, hosts = forced.resume(ROOT, 40, Path(tmp).resolve())
                assert sim.network_rule == 'persist'
                sim.__class__ = Addresses


def fresh():
    """Exercise the ordinary driver across the first change in topology."""
    with TemporaryDirectory(dir=OUTPUTS) as tmp:
        root = Path(tmp)
        for name in ('initial.json', 'initial.npz', 'relief.npz'):
            shutil.copyfile(ROOT/name, root/name)
        (root/'stages').mkdir()
        for name in ('240.npz', '239.npz'):
            shutil.copyfile(ROOT/'stages'/name, root/'stages'/name)
        forced.run(root, 'forced', years=12, checkpoints=[240])
        forced.verify(root, 'forced', 240, 238, observe=lambda sim, *_: win.water(sim))
        rows = [json.loads(s) for s in (root/'forced/history.jsonl').read_text().splitlines()]
        assert rows[0]['network_rule'] == 'persist'
        sim, hosts = forced.resume(root, 240)
        assert sim.network_rule == 'persist'
        sim.network_rule = 'nearest'
        archived = (ROOT/'forced/history.jsonl').read_text().splitlines()
        for i in range(11, 13):
            hosts, info = forced.drive(sim, hosts, root/'stages', 251-i)
            win.water(sim)
            old = json.loads(archived[i])
            for key, value in dict(**forced.monitor(sim, sim.state()), **info).items():
                assert old[key] == value, key
            assert rows[i]['network_changed_km2'] > 0
            print(251-i, rows[i]['network_changed_km2'], info['network_error_km_myr'],
                  rows[i]['network_error_km_myr'])


def proposals():
    g = CubeSphere(217)
    for t in range(240, 0, -1):
        labels, _, _ = forced.load_stage(ROOT/'stages', t, g)
        name = f'{t:03}.npz'
        with np.load(ROOT/'stages'/name) as f:
            valid = np.isfinite(f['velocity']).all(1)
            net = f['network'][valid]
            trial = earth_network.propose(g, labels, np.isin(f['owner'], f['ids']), f['ids'],
                                          f['omega']*g.radius/1e3, net, f['velocity'][valid])
        with np.load(win.OUT/'network'/name) as old:
            expected = labels.copy()
            expected[old['i']] = old['label']
        labels[net] = trial
        np.testing.assert_array_equal(labels, expected, err_msg=name)
        if t % 30 == 1:
            print(t, 'Ma proposal verified', flush=True)


if __name__ == '__main__':
    {'replay': replay, 'proposals': proposals, 'fresh': fresh}[sys.argv[1]]()
