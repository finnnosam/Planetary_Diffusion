"""Run the existing integrity probes and check saved state fields for every seed."""
import csv
import json
from pathlib import Path
import subprocess
import sys

import numpy as np
from planet_grid.sphere_graph import CubeSphere

CAL = Path(__file__).resolve().parents[1]
REFS = [('20261204-190046', 'dock_spread-area_thermal_water_rule-whole'),
        ('20261205-200937', 'rift_table-first'),
        ('20261205-214527', 'boundary_length-contour'),
        ('20261207-121816', 'merge_weld-shares_thermal_water_rule-below'),
        ('20261211-174751', 'water_load_rule-displaced'),
        ('20261212-212628', 'lake_fill_rule-exact'),
        ('20261213-212058', 'residual_time-arc')]


def audit(sweep):
    review = sweep/'reviews'
    arms = [sweep/'defaults'] if (sweep/'defaults').exists() else [
        sweep/'claim_rule-nearest', sweep/'claim_rule-local']
    status = json.loads((review/'status.json').read_text())
    print('reviews', len(status), [k for k, v in status.items() if v['exit_code']])
    refs = [str(CAL/f'sweep-{date}'/'reviews/v3_split.txt')+':'+arm for date, arm in REFS]

    def run(probe, name, *args):
        path = review/(name+'.txt')
        with path.open('w') as f:
            subprocess.run([sys.executable, CAL/probe, *args], stdout=f, check=True)
        print(name, path.read_text().strip().splitlines()[-1])

    for probe in ('v3_split', 'v3_per_seed'):
        run('precheck-p95-v3/'+probe+'.py', probe, *arms)
    run('precheck-p115-basement/ocean_thin_net.py', 'ocean_thin_net', *arms)
    for arm in arms:
        split = review/'v3_split.txt'
        run('precheck-p155-below/v3_band.py', 'v3_band_'+arm.name, split, arm.name, *refs)
        run('precheck-p156-merge/v3_terms.py', 'v3_terms_'+arm.name, split, arms[0].name, arm.name, '--', *refs)

    g = CubeSphere(217)
    rows = []
    for arm in arms:
        for k in range(1001, 1007):
            seed = arm/f'seed{k}'
            series = json.loads((seed/'stats.json').read_text())['series']
            assert len(series) == 251
            for ledger, stock in [('sediment_ledger_km3', 'continental_sediment_km3'),
                                  ('crust_ledger_km3', 'continental_volume_km3')]:
                initial = series[0][stock]
                error = max(abs(x[stock]-initial-sum(x[ledger].values()))/initial for x in series)
                assert error < 1.e-10, (seed, stock, error)
            log = (seed/'run.log').read_text()
            assert 'RuntimeWarning' not in log and 'nan' not in log.lower()
            samples = sorted((seed/'snapshots').glob('*.npz'))
            times = set()
            for path in samples:
                with np.load(path) as state:
                    t = float(state['time_myr'])
                    times.add(t)
                    z, dyn = state['elevation_m'], state['dynamic_topography_m']
                    flow = np.linalg.norm(state['flow_topography_alm_m'])
                    dep, held, out = state['slab_record_kg']
                    water = np.maximum(-z, 0)@g.area/1.e9
                    assert np.isfinite(z).all() and np.isfinite(dyn).all() and np.isfinite(flow)
                    assert t == -250 or (held > 0 and (t < -240 or flow > 0))
                    assert np.isclose(dep, held+out, rtol=1.e-10)
                    assert abs(water-1335e6) < 1
                    rows.append(dict(arm=arm.name, seed=k, t=t, sea=state['sea_level_m'].item(),
                                     peak=z.max(), volume_error_km3=water-1335e6,
                                     dyn_rms=np.sqrt(np.average(dyn**2, weights=g.area)), flow=flow,
                                     held=held, mass_error=abs(dep-held-out)/max(1, dep)))
            assert times == set(range(-250, 1, 10)) | set(range(-40, 1, 5)), times
    with (review/'state-checks.csv').open('w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)
    print(len(rows), 'states. Worst water, mass errors',
          max(abs(r['volume_error_km3']) for r in rows), max(r['mass_error'] for r in rows))


def terrain(sweep):
    """Average snapshots within each world before averaging the six worlds."""
    data = json.loads((sweep/'reviews/geography.json').read_text())
    titles = {'land': 'Land, %', 'holes': 'One-cell holes', 'islands': 'One-cell islands',
              'crossings': 'Coast crossings per million km²', 'coast_step': 'Median shore step, m',
              'small_islands': 'Land on islands under 100,000 km², %', 'lowflat4': 'Low flat interior, % of land',
              'far300': 'Land ≥ 300 km inland, %', 'low_far300': 'Inland below 200 m, % of inland',
              'low200': 'Land below 200 m, % of land', 'largest_low': 'Largest lowland, million km²',
              'high2': 'Land ≥ 2 km, %', 'high4': 'Land ≥ 4 km, %',
              'largest_high4': 'Largest area ≥ 4 km, million km²'}
    for phase in ('end', 'window'):
        with (sweep/'reviews'/f'{phase}.md').open('w', encoding='utf8') as f:
            print('| Measure | Raw, control → local | Earth | Marine, control → local | Earth |', file=f)
            print('|---|---:|---:|---:|---:|', file=f)
            for key, title in titles.items():
                cells = [title]
                for suffix in ('', '_marine'):
                    scale = 100 if key == 'land' else 1
                    values = [np.mean([x[phase+suffix][key] for x in data[arm].values()])*scale
                              for arm in ('claim_rule-nearest', 'claim_rule-local')]
                    cells.extend([' → '.join(f'{x:.2f}' for x in values),
                                  f"{data['earth'+suffix][key]*scale:.2f}"])
                print('| '+' | '.join(cells)+' |', file=f)


if __name__ == '__main__':
    folder = Path(sys.argv[1])
    audit(folder)
    if (folder/'claim_rule-local').is_dir():
        terrain(folder)
