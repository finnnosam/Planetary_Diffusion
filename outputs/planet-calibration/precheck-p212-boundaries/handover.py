"""Repeat only the 200 to 199 Ma transfer with existing frame choices."""
import json
import numpy as np
from PIL import Image, ImageDraw, ImageFont

from scripts import earth_forced
from scripts.earth_windows import digest
from measure import Edges, coords, near, write
from reference import RUN, OUT
from plates import panel


def run():
    root = RUN/'physical'
    hashes = {r['age']: r['hash'] for r in map(json.loads, (root/'response.jsonl').read_text().splitlines())}
    records = []
    out = Image.new('RGB', (1500, 905), 'white')
    draw = ImageDraw.Draw(out)
    font = ImageFont.load_default(size=20)
    draw.text((18, 12), '199 Ma     /     Same starting plates and rotations     /     Southern interior, centred at 67° E, 48° S',
              '#182f4b', font=font)
    for i, label in enumerate(('Reconstructed contacts', 'Original transfer', 'Parent grid + weld', 'Parent grid + separate remnant')):
        x, y = 12+(i%2)*746, 50+(i//2)*400
        draw.text((x, y), label, '#182f4b', font=font)
    draw.text((12, 859), 'Green   reference      /      Blue   within 100 km of reference      /      Red   farther than 100 km',
              '#182f4b', font=font)
    for k, policy in enumerate(('original', 'weld', 'retain'), 1):
        sim, hosts = earth_forced.resume(root, 200)
        assert digest(sim.state()) == hashes[200]
        if policy != 'original':
            sim.parent_frame = policy
        hosts, stats = earth_forced.drive(sim, hosts, root/'stages', 200)
        if policy == 'original':
            assert digest(sim.state()) == hashes[199]
        e = Edges(sim.g)
        target = earth_forced.load_stage(root/'stages', 199, sim.g)[0]
        ref = e.trace(target)
        actual = e.trace(sim.owner)
        d = near(sim.g, e.mid[actual], e.mid[ref])
        x, y = coords(e.mid[actual]).T
        sel = (x >= 10) & (x < 120) & (y >= -75) & (y < -35) & (d > 250)
        host = {p.id: key for key, p in hosts.items()}
        host.update(getattr(sim, 'remnants', {}))
        ids = np.array([host.get(int(i), -1) for i in range(sim.owner.max()+1)])[sim.owner]
        assert ids.min() >= 0
        pair = np.sort(np.column_stack((ids[e.i[actual]], ids[e.j[actual]])), axis=1)
        key = (pair[:, 0] == 701) & (pair[:, 1] == 801)
        records.append(dict(policy=policy, region_far_km=e.km[actual[sel]].sum(),
                            region_pair_far_km=e.km[actual[sel & key]].sum(), global_km=e.km[actual].sum(),
                            global_far_km=e.km[actual[d > 250]].sum()))
        print(records[-1], flush=True)
        view = (730, 67, -48, 125)
        if k == 1:
            out.paste(panel(e, 199, 'physical', *view, 'reference'), (12, 78))
        with np.load(OUT/'edges/199.npz') as a:
            overlay = dict(a)
        overlay[policy], overlay[policy+'_sim'] = actual, d
        out.paste(panel(e, 199, policy, *view, 'model', data=overlay), (12+k%2*746, 78+k//2*400))
    out.save(OUT/'transfer.png')
    write('transfer.csv', records)


if __name__ == '__main__':
    run()
