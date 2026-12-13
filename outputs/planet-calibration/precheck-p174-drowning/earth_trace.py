"""Pass 174. Replay the recorded Earth trajectory with passive material diagnostics."""
import argparse
import json
from pathlib import Path
from unittest.mock import patch

import numpy as np

from scripts import plate_checkpoint
from scripts.earth_drift import AGES
from scripts.earth_forced import drive, prescribe, restored, rotations
from scripts.plate_origins import FIELDS, monitor

ROOT = Path('outputs/earth-history-173')
OUT = Path(__file__).parent
VERSION = 'p174-prescribed-v1'
DATES = (250, 249, 245, 240, 235, 230, 225, 220, 210, 200, 180, 150, 120, 100, 90, 80, 70, 60, 50, 40, 30, 20, 10, 0)


def checkpoint(sim, hosts, path):
    sim.host_keys = {k: p.id for k, p in hosts.items()}
    try:
        plate_checkpoint._write(sim, path, VERSION)
    finally:
        del sim.host_keys


def resume(age):
    sim, _ = restored(ROOT, None, True)
    plate_checkpoint._read(OUT/f'resume{age}.npz', sim.g.n, sim.seed, sim.p['threads'], VERSION, sim)
    byid = {p.id: p for p in sim.plates}
    keys = sim.host_keys
    del sim.host_keys
    assert sim.t == -age
    return sim, {k: byid[pid] for k, pid in keys.items() if pid in byid}


def surface(sim, age, out):
    w = sim.world
    with (out/f'surface{age:03}.npz').open('xb') as f:
        np.savez_compressed(f, t=sim.t, loading=sim.loading_sea_level, sea=sim.sea_level,
                            dyn=sim.dyn, z=sim._surface[1], air=sim.mantle.air(sim.t),
                            **{k: w[k] for k in ('cont','thick','therm','sed','born')})


def small(sim):
    return [[p.id, int(i), float(p.thick[i]), int(sim._forward_nodes(p)[i]), int(p.under[i])]
            for p in sim.plates for i in np.flatnonzero(p.mask & p.cont & (p.thick < 10))]


def original_return():
    """Reproduce comparison runs completed before the pass 174 correction."""
    return patch('planet_tectonics.composition._strain_debit', new=lambda *args: None)


@original_return()
def replay(start=None, label='run', end=0):
    out = OUT/label
    out.mkdir()
    expected = [json.loads(r) for r in (ROOT/'forced/history.jsonl').read_text().splitlines()]
    if start is None:
        start = 250
        sim, meta = restored(ROOT, None, True)
        short = rotations(meta['initial_ids'])
        hosts = dict(zip(meta['initial_ids'], sim.plates, strict=True))
    else:
        sim, hosts = resume(start)
    with (out/'log.jsonl').open('x') as f:
        for age in range(start, end-1, -1):
            if age != start:
                if age >= 240:
                    prescribe(sim, short[249-age])
                    sim.step()
                else:
                    hosts, _ = drive(sim, hosts, ROOT/'stages', age+1)
            st = sim.state()
            row = monitor(sim, st)
            for k, v in row.items():
                if expected[250-age][k] != v:
                    raise ValueError((age, k, v, expected[250-age][k]))
            if age in AGES:
                with np.load(ROOT/'forced'/f'{age:03}.npz') as d:
                    for k in FIELDS:
                        np.testing.assert_array_equal(st[k], d[k], err_msg=f'{age} Ma {k}')
            if age in DATES:
                surface(sim, age, out)
            if label=='run' and age in (105, 85):
                checkpoint(sim, hosts, OUT/f'resume{age}.npz')
            record = dict(age=age, minimum=row['minimum'], node=int(np.argmin(st['crust_thickness_m'])),
                          short_km3=sim.erosion_totals.get('return_shortfall_thick_m3', 0.)/1e9,
                          clamp_km3=sim.erosion_totals.get('return_thick_clamped_m3', 0.)/1e9,
                          tiny=small(sim))
            print(json.dumps(record), file=f, flush=True)
            if age%10 == 0:
                print(age, row['minimum'], len(record['tiny']), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--start', type=int)
    parser.add_argument('--end', type=int, default=0)
    parser.add_argument('--label', default='run')
    args = parser.parse_args()
    replay(args.start, args.label, args.end)
