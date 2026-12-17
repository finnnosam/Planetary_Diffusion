"""Put the accepted run on the same open-interface comparison as pass 230."""
import csv
import json
import sys
from unittest.mock import patch

import numpy as np

from probe231 import OUT as RETIRE, SOURCE, save
from run231 import ADOPTED
import maps230
import compare230
import report230
from sites229 import HISTORY
from scan229 import interval

OUT = RETIRE if 'retire' in sys.argv else ADOPTED
CACHE = OUT/'maps'


def checks():
    results = []
    original = json.loads((SOURCE/'lagged/params.json').read_text())
    assert json.loads((OUT/'lagged/params.json').read_text()) == original
    periods = {}
    histories = [('open',HISTORY),('weld',SOURCE),('retire',RETIRE)]
    if OUT == ADOPTED:
        histories.append(('shared', ADOPTED))
    for arm,folder in histories:
        log = folder/'lagged/history.jsonl'
        h = list(map(json.loads,log.read_text().splitlines()))
        assert [r['age'] for r in h] == list(range(250,-1,-1))
        assert all(r['minimum']>0 for r in h)
        for r in h[11:]:
            assert r['network_rule']=='persist' and r['parent_frame']=='retain'
            assert r['crossing_rule']=='material' and r['advect_domains']
            assert r.get('retain_continents',False) == (arm in ('retire','shared'))
            assert r.get('conserve_refills',False) == (arm=='shared')
        water = np.array([r['water'] for r in h])
        np.testing.assert_allclose(water,original['water_volume_km3'],rtol=1.e-7)
        peak = max(h,key=lambda r:r['peak'])
        pre = max(h[1:],key=lambda r:r['before_erosion']['peak_m'])
        transient = np.array([r['before_erosion']['peak_m'] for r in h[1:]])
        retiring = np.array([bool(r.get('retired')) for r in h[1:]])
        periods[arm] = h
        results.append(dict(arm=arm,max_water_error=max(abs(water-original['water_volume_km3'])),
                            peak=peak['peak'],peak_age=peak['age'],peak_before=transient.max(),
                            pre_age=pre['age'],pre_committed=pre['before_erosion']['committed_m'],
                            min_crust=min(r['minimum'] for r in h),sea=h[-1]['sea'],
                            p95=np.percentile(transient,95),above20=int((transient>20000).sum()),
                            above30=int((transient>30000).sum()),above40=int((transient>40000).sum()),
                            retirements=int(retiring.sum()),retire_max=transient[retiring].max(),
                            retire_above30=int((transient[retiring]>30000).sum()),
                            remnant_max=max(r.get('remnant_grids',0) for r in h),
                            mismatch=np.mean([r['mismatch_pct'] for r in h[11:]]),
                            max_crust_delta=max(abs(r['crust_delta_km3']) for r in h[11:]),
                            max_sed_delta=max(abs(r['sediment_delta_km3']) for r in h[11:])))
    rows = []
    for before,after,middle in zip(periods['weld'],periods[histories[-1][0]],periods['retire']):
        if after['age'] >= 240:
            assert before['digest'] == after['digest']
        if after['age'] == 250:
            continue
        rows.append(dict(age=after['age'],retired=len(after.get('retired',[])),
                         weld_before=before['before_erosion']['peak_m'],weld_saved=before['peak'],
                         retained_before=middle['before_erosion']['peak_m'],retained_saved=middle['peak'],
                         final_before=after['before_erosion']['peak_m'],final_saved=after['peak']))
    save(OUT/'checks.csv',results)
    save(OUT/'spikes.csv',rows)
    print(results[-1],flush=True)


def paired(a,tr,regions):
    # Compare the handover changes on the same surviving material, at the original dates.
    with np.load(SOURCE/'lagged-tracks.npz') as old:
        np.testing.assert_array_equal(old['site'],a['site'])
        pairs = {'weld':dict(old),'retire':tr['partial']}
    if OUT == ADOPTED:
        with np.load(RETIRE/'lagged-tracks.npz') as mid:
            np.testing.assert_array_equal(mid['site'],a['site'])
            pairs.update(retire=dict(mid),shared=tr['partial'])
    rows = []
    with (OUT/'intervals.csv').open() as f:
        for r in csv.DictReader(f):
            name,o,y = r['region'],int(r['older']),int(r['younger'])
            use = regions[name].copy()
            for v in pairs.values():
                use &= v['key'][250 if r['kind']=='episode 25' else o]>=0
            row = dict(region=name,kind=r['kind'],older=o,younger=y,sites=int(use.sum()))
            for arm,v in pairs.items():
                d = interval(arm,v,name,use,a['area'],o,y)
                row.update({arm+'_'+k:d[k] for k in ('ground','sea','start','end')})
            rows.append(row)
    save(OUT/'retirement.csv',rows)


def report():
    with patch.multiple(maps230, OUT=OUT, CACHE=CACHE):
        maps230.maps()
    if not (OUT/'lagged/000.npz').exists():
        return
    checks()
    with patch.multiple(compare230, OUT=OUT, CACHE=CACHE):
        a,tr,regions,earth = compare230.data()
        compare230.events(a,tr,regions)
        compare230.heights(a,tr,regions,earth)
        paired(a,tr,regions)
        if OUT == RETIRE:
            return
        with patch.multiple(report230, OUT=OUT, CACHE=CACHE):
            report230.main()
    viewer = OUT/'index.html'
    html = viewer.read_text(encoding='utf8')
    for old,new in [
        ('Mantle flow across the 660 km transition','Mantle flow and continental transfers'),
        ('Revised · partial','Adopted · partial flow'),
        ('<th>Revised</th>','<th>Adopted</th>'),
        ('The revised solver limits radial flow at 660 km. Its independent gravity fit worsens, so it remains experimental.',
         'The adopted run limits radial flow at 660 km, preserves unmatched continental columns when plate IDs retire '
         'and shares crust with enclosed gaps. '
         'The partial-flow model still gives a worse independent gravity fit.'),
        ('<a href="geoid.csv">Independent checks</a>',
         '<a href="spikes.csv">Peaks before and after erosion</a> · <a href="retirement.csv">Handover effect</a>')]:
        assert old in html
        html = html.replace(old,new)
    viewer.write_text(html,encoding='utf8')


if __name__ == '__main__':
    report()
