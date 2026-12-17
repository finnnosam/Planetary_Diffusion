"""Use the same cached atlas registration and the two complete prescribed trajectories."""
import json
from pathlib import Path
import numpy as np

from run240 import OUT, OLD, BASE
from compare237 import CONTACT, save, read
from compare240 import terrain, grid, marine_surface, CubeSphere, equirect_nodes, reduce_grid, trench
from compare235 import regions
from scripts.earth_history import COLORS, encode

NEW = OUT/'incoming-250'


def histories():
    original = {r['age']:r for r in read(BASE/'history.jsonl')}
    new = {r['age']:r for r in read(NEW/'replay-250.jsonl')}
    assert new[249]['digest']==original[249]['digest']
    return original,new


def maps(original,new):
    g = CubeSphere(217)
    idx,geo = equirect_nodes(g,720),grid(180)
    frames,rows = [],[]
    for t in range(250,-1,-5):
        if t!=250 and t not in new:
            break
        with np.load(BASE.parent/'maps'/f'{t:03}.npz') as d:
            data = d['z'][0]
            earth = d['earth_display'].ravel()
        raw = data[2]
        if t!=250:
            with np.load(NEW/f'surface-{t}.npz') as d:
                raw = reduce_grid(d['raw'][idx],4).ravel()
        sea = [None,original[t]['sea'],new[t]['sea'] if t!=250 else original[t]['sea']]
        surfaces = [data[0],data[2],raw]
        display = [earth,data[2],raw]
        direct = []
        for side,v in zip(('Earth','previous','incoming'),surfaces):
            for mode,heights in (('raw',v),('marine',marine_surface(v,geo)[0])):
                stats = terrain(heights.reshape(180,360))
                row = dict(t=t,side=side,mode=mode,median=stats['median_m'],land=stats['land_pct'],
                           above=stats['above_1km_pct_land'],inland=stats['enclosed_km2'])
                rows.append(row)
                if mode=='raw':
                    direct.append(row)
        frames.append(dict(t=t,grids=[encode(v) for v in display],sea=sea,stats=direct))
    return frames,rows


def flux(new):
    # Bin by entry age, not date of confirmation. The 85 Ma archive and
    # the late control are verified continuations of the original history.
    e = trench()
    values = []
    def collect(side,age,pos,area,mass,covered):
        for region,j in regions(pos).items():
            if region=='other':
                continue
            for t in np.unique(age[j]):
                take = j&(age==t)
                values.append((side,region,int(t),area[take].sum()/1e6,mass[take].sum(),
                               area[take&covered].sum()/1e6))
    collect('Earth',e['burial'],e['pos'],e['area'],e['mass'],np.zeros(len(e['mass']),bool))
    for side in ('previous','incoming'):
        for t in range(249,min(new)-1,-1):
            folder = (OLD if t>=25 else CONTACT/'baseline') if side=='previous' else NEW
            path = folder/f'loss-{t:03}.npz'
            if not path.exists():
                assert t>=247 and (side=='previous' or new[t]['supply']['supplied_kg']==0)
                continue
            with np.load(path) as d:
                if side=='incoming':
                    np.testing.assert_allclose(d['mass'].sum(),new[t]['supply']['supplied_kg'],rtol=1.e-12)
                collect(side,-d['entry'],d['pos'],d['area'],d['mass'],d['source']>=5)
    # Use common five-million-year bins away from incomplete final confirmations.
    series = []
    for region in ('Andes','East Asia','global'):
        for mid in range(235,min(new)+4,-5):
            for side in ('Earth','previous','incoming'):
                samples = [v[3:] for v in values if v[0]==side and v[1]==region and abs(v[2]-mid)<=2]
                km2,kg,covered = np.sum(samples or [(0.,0.,0.)],axis=0)
                series.append(dict(region=region,side=side,t=mid,km2=km2,kg=kg,covered=covered))
    return series


def main():
    original,new = histories()
    frames,rows = maps(original,new)
    series = flux(new)
    save(OUT/'history.csv',rows)
    save(OUT/'flux.csv',series)
    data = dict(palette=COLORS,frames=frames,series=series)
    page = Path(__file__).with_name('history.html').read_text(encoding='utf8')
    (OUT/'index.html').write_text(page.replace('__DATA__',json.dumps(data,allow_nan=False,
                                                                    separators=(',',':'))),encoding='utf8')
    print('Maps',len(frames),'through',frames[-1]['t'])


if __name__=='__main__':
    main()
