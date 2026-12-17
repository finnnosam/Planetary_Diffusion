"""Coupled comparisons at fixed entry windows and fixed predicted 660 km crossings."""
import json
import numpy as np
from replay237 import OUT,OLD,BASE,PRIOR
from contact235 import OUT as CONTACT
from compare235 import compare,ledger,trench,save,terrain,grid,marine_surface,equirect_nodes,reduce_grid,CubeSphere


def read(path):
    return [json.loads(s) for s in path.read_text().splitlines()]


def budget(run,a):
    def total(k):
        return sum(r[k] for r in a)/1e6
    check = max(abs(r['water']-1335e6) for r in a)
    assert check<.001
    if not run.startswith(('nearest','copy')):
        assert total('copy')==total('holes')==0.
    return dict(run=run,steps=len(a),ridge=total('ridge'),gap=total('gap'),copies=total('copy'),
                holes=total('holes'),repeats=total('repeated')*1e6,grid=a[-1]['grid']/1e6,
                floor=a[-1]['ocean_myr'],sea=a[-1]['sea'],water=check,peak=max(r['peak'] for r in a))


def main():
    e = trench()
    g = CubeSphere(217)
    geo = grid(180)
    idx = equirect_nodes(g,720)
    rows = list(compare(e,e,'E3'))
    surfaces,checks = [],[]
    for name,folder in [('copy',OLD),('unique',CONTACT/'unique')]+[
            (k,OUT/f'{k}-100') for k in ('virtual','advected','virtual-unique','advected-unique')]:
        d = ledger(folder,100,70)
        rows.extend(compare(d,e,name))
    save(OUT/'trench.csv',rows)
    for r in rows:
        if r['region'] in ('pulse','global','East Asia','Andes'):
            print(r['run'],r['region'],*[round(v,3) for v in (r['km2']/1e6,r['kg']/1e19,r['floor_myr'],r['wrong_pct'] or 0)])
    hist = {r['age']:r for r in read(BASE/'history.jsonl')}
    for f in sorted(OUT.glob('*/replay-*.jsonl')):
        run = f.parent.name
        a = read(f)
        assert len(a)=={250:32,100:30,42:42}[int(run.split('-')[-1])]
        b = budget(run,a)
        b.update(closure=max(abs(r['supplied']-r['remaining']-r['exited'])/max(1.,r['supplied']) for r in a),
                 mismatch=a[-1]['mismatch'],blocked=a[-1]['blocked']/1e6,
                 removed=sum(r['supply']['removed_m2'] for r in a)/1e12,
                 matched=sum(r['supply']['matched_m2'] for r in a)/1e12)
        checks.append(b)
        for r in a:
            t = r['age']
            if t%5:
                continue
            with np.load(f.parent/f'surface-{t}.npz') as z:
                model = z['raw']
            with np.load(BASE/f'{t:03}.npz') as z:
                base = z['z'].astype(float)
            delta = model+r['sea']-base-hist[t]['sea']
            for label,x in [(run,model),('original',base)]:
                if label=='original' and not run.startswith('advected-'):
                    continue
                if label=='original' and 'unique' in run:
                    continue
                v = reduce_grid(x[idx],4).ravel()
                raw,wet = [terrain(u.reshape(180,360)) for u in (v,marine_surface(v,geo)[0])]
                surfaces.append(dict(run=label,age=t,median=raw['median_m'],land=raw['land_pct'],
                                     marine_m=wet['median_m'],marine_land=wet['land_pct'],
                                     delta_m=np.average(delta,weights=g.area) if label!='original' else 0))
    save(OUT/'checks.csv',checks)
    save(OUT/'surface.csv',surfaces)
    ref = read(PRIOR/'control-120.jsonl')
    ref = [r for r in ref if 70<=r['age']<100]
    print('100 baseline', {k:sum(r[k] for r in ref)/1e6 for k in ('ridge','copy','hole')})
    free = []
    for f in sorted((OUT/'free').glob('*.jsonl')):
        a = read(f)
        assert len(a)==25
        free.append(budget(f.stem,a))
    assert len(free)==21
    save(OUT/'controls.csv',free)


if __name__=='__main__':
    main()
