"""Ten matched steps on mature historical and generated states. Run from the repo root."""
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import numpy as np

from delivery import install
from scripts import earth_forced, plate_checkpoint
from scripts.earth_history import equirect_nodes, reduce_grid
from scripts.plate_origins import FIELDS, monitor, check, digest, reference, REFERENCE

DATA = Path('outputs/collision-177')
CACHE = Path('outputs/planet-calibration/preview-20261212-100512-346888')
ROOT = Path('outputs/earth-history-173')
EARTH = Path('outputs/earth-retirement-176/weld-85').resolve()
SEEDS = [0, *range(1001, 1007)]


def initial(seed):
    if seed == 0:
        return earth_forced.resume(ROOT, 20, EARTH)
    path = CACHE/f'seed{seed}.npz'
    assert digest(path) == json.loads(path.with_suffix('.json').read_text())['sha256']
    assert Path(json.loads((CACHE/'verified.json').read_text())['source']).resolve() == REFERENCE.resolve()
    s = plate_checkpoint.restore(path, 217, seed, 2)
    assert s.t == -40
    return s, None


def balance(s):
    return np.array([s.continental_volume(), s.continental_sediment_volume()]), np.array([
        sum(s.ledger.values()), sum(s.sed_ledger.values())])


def launch(task):
    seed, mode = task
    s, hosts = initial(seed)
    if mode in ('both', 'retain', 'combined'):
        assert seed == 0
        s.separate_grids = s.follow_material = True
    out = DATA/f'{mode}-{seed or "earth"}'
    out.mkdir(parents=True)
    if seed:
        src = reference(REFERENCE, seed)
    else:
        expected = {int(-r['t']): r for r in map(json.loads, (EARTH/'history.jsonl').read_text().splitlines())}
    idx = equirect_nodes(s.g, 720)
    metrics = install(s, mode)
    step = s.step
    def measured():
        v, old = balance(s)
        step()
        after, book = balance(s)
        metrics['closure'] = (abs(after-v-(book-old))/v).tolist()
    s.step = measured
    with (out/'log.jsonl').open('x') as f:
        for i in range(11):
            stats = {}
            if i:
                if seed:
                    s.step()
                else:
                    hosts, stats = earth_forced.drive(s, hosts, ROOT/'stages', int(-s.t))
                record = s.mantle.flow.record
                np.testing.assert_allclose(record.total_mass()+record.exited_kg, record.deposited_kg, rtol=1e-10)
            st = s.state()
            t = int(-s.t)
            hidden = sum(s.g.area[p.mask & (p.under > 0)].sum() for p in s.plates)
            row = dict(**monitor(s, st), **stats, **metrics, prior_m=float(s.z_last.max()),
                       before_node=int(s.z_last.argmax()), hidden_km2=hidden/1e6)
            if not seed and (mode == 'base' or i == 0):
                for k, v in row.items():
                    if k in expected[t]:
                        assert expected[t][k] == v, (t, k, expected[t][k], v)
                if t % 10 == 0:
                    with np.load(EARTH/f'{t}.npz') as d:
                        for k in FIELDS:
                            np.testing.assert_array_equal(d[k], st[k])
            if i % 5 == 0:
                if seed and (mode == 'base' or i == 0):
                    with np.load(src/f't{s.t:+07.1f}.npz') as saved:
                        try:
                            check(saved, st, seed)
                            row['archive'] = True
                        except ValueError as exc:
                            if not i:
                                raise
                            row['archive'] = False
                            print(exc, flush=True)
                np.savez_compressed(out/f'{i}.npz', z=reduce_grid(st['elevation_m'][idx], 4),
                                    before=reduce_grid(s.z_last[idx], 4))
                print(mode, seed, i, round(row['prior_m']), flush=True)
            print(json.dumps(row, allow_nan=False), file=f, flush=True)


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument('modes', nargs='+', choices=['base', 'hold', 'front', 'local', 'retain', 'both',
                                                    'balanced', 'combined'])
    parser.add_argument('--seeds', type=int, nargs='+', choices=SEEDS, default=SEEDS)
    args = parser.parse_args()
    with ProcessPoolExecutor(6) as pool:
        list(pool.map(launch, [(seed, mode) for mode in args.modes for seed in args.seeds
                               if seed == 0 or mode not in ('both', 'retain', 'combined')]))
