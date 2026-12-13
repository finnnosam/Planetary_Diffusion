"""Compare the two unseen dates to the same pre-existing replay controls."""
import json
import numpy as np
from planet_grid.sphere_graph import CubeSphere
from scripts.earth_history import read_earth
from scripts.earth_start import comparison, start_warnings
from masks import OUT, TRACK, START

OLD = {'original':'control','full':'exchange','original-slabs':'inherited','full-slabs':'both'}
KEYS = ('land', 'low', 'median', 'high', 'enclosed', 'wrong')


def files(name, mode):
    if name in OLD:
        base = OLD[name]
        root = (TRACK if '-slabs' in name else START)/base
        if mode.startswith('draw') or ('-slabs' in name and mode == 'prescribed'):
            return root, TRACK/f"{base}-{mode[-1] if mode.startswith('draw') else 0}"
        if '-slabs' in name:
            return root, TRACK/'combined'/mode if name == 'full-slabs' else None
        return root, root/mode
    return OUT/name, OUT/name/mode


def metrics(row, reading):
    def one(key):
        x = row[key][reading]
        return np.array([x['land_pct'],x['bands_pct_land'][0],x['median_m'],x['above_1km_pct_land'],x['enclosed']])
    return np.r_[abs(one('model')-one('Earth')),row['land_errors'][reading]['disagreement_pct']]


def score(name, mode, ref, area):
    root, prefix = files(name, mode)
    if prefix is None or not prefix.with_suffix('.npy').exists():
        return None
    maps = np.load(prefix.with_suffix('.npy'))
    info = json.loads((root/'initial.json').read_text())
    if mode != 'prescribed':
        main = np.load(files(name,'prescribed')[1].with_suffix('.npy'))
        n = 2 if mode == 'free' else 1
        np.testing.assert_array_equal(main[:n],maps[:n])
    series = (json.loads((prefix.parent/'replay.json').read_text())['free']['series']
              if name == 'full-slabs' and mode == 'free' else json.loads(prefix.with_suffix('.json').read_text()))
    assert len(maps) == len(series) == 11
    frames = {t:comparison(z,maps[250-t]) for t,z in ref.items()}
    stats = {}
    for k in ('1','3'):
        stats[k] = {}
        for reading in ('raw','marine'):
            vals = np.mean([metrics(frames[t][k],reading) for t in (245,240)],axis=0)
            stats[k][reading] = dict(zip(KEYS,vals,strict=True))
    return dict(warnings=start_warnings(frames[250]['1'],info['relief']),
                area_loss=[area*(series[0]['continent']-series[t]['continent']) for t in (5,10)],
                sea_change=series[-1]['sea']-series[0]['sea'] if 'sea' in series[0] else None,
                peak=max(r['peak'] for r in series), minimum=min(r['minimum'] for r in series),
                frames=frames, errors=stats)


def evaluate(names):
    ref = {t:read_earth(t) for t in (250,245,240)}
    area = CubeSphere(217).area.sum()/1.e12
    details = {}
    for name in names:
        group = details[name] = {}
        for mode in ('prescribed','free','draw1','draw2'):
            data = score(name,mode,ref,area)
            if data is not None:
                group[mode] = data
    return details


def show(details):
    for name, group in details.items():
        for mode in ('prescribed','free'):
            if mode not in group:
                continue
            d = group[mode]
            sea = round(d['sea_change'],2) if d['sea_change'] is not None else 'unavailable'
            print(name,mode,d['warnings'],'loss',*np.round(d['area_loss'],2),'sea',sea)
            for key in ('raw','marine'):
                x = [f['1']['land_errors'][key]['disagreement_pct'] for f in d['frames'].values()]
                print(key,'wrong',*np.round(x,2),'errors',*np.round(list(d['errors']['1'][key].values()),2))
        if 'draw2' in group:
            for key in ('raw','marine'):
                vals = [list(g['errors']['1'][key].values()) for k,g in group.items() if k != 'free']
                print('trio',key,*np.round(np.mean(vals,0),2))


if __name__ == '__main__':
    names = ['original','full','forward','distance']
    if (OUT/'local/prescribed.json').exists():
        names.append('local')
    if (OUT/'forward-slabs/prescribed.json').exists():
        names += ['original-slabs','full-slabs','forward-slabs']
    details = evaluate(names)
    show(details)
    (OUT/'score.json').write_text(json.dumps(details,indent=2,allow_nan=False))
