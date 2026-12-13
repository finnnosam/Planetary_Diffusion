"""Short and longer checks on fresh and borrowed prescribed histories."""
import json
import numpy as np
from scripts.earth_start import comparison
from ridge import OUT, LAST, CubeSphere, metrics, read_earth, files
from measure import assess, footprint

AGES = (250,245,240,230,220,210)
OLD = ('original','full','forward')
NEW = ('without926','pair','attached')


def grid(name,age):
    if name in OLD:
        case = name+'-slabs'
        if age>=240:
            return np.load(files(case,'prescribed')[1].with_suffix('.npy'))[250-age]
        return np.load(LAST/'extension'/case/f'{age}.npy')
    return np.load(OUT/name/f'{age}.npy')


def measure(name):
    frames = {t:comparison(read_earth(t),grid(name,t)) for t in AGES}
    result = dict(frames=frames)
    for mode in ('raw','marine'):
        out = result[mode] = {}
        for key,ages in [('initial',[250]),('short',[245,240]),('long',[230,220,210])]:
            out[key] = list(np.mean([metrics(frames[t]['1'],mode) for t in ages],axis=0))
            print(name,mode,key,np.round(out[key],2))
    return result


if __name__=='__main__':
    g = CubeSphere(217)
    point,near = footprint(g)
    result = {n:measure(n) for n in (*OLD,*NEW)}
    for name in NEW:
        result[name]['ridge'] = assess(name,g,point,near)
    (OUT/'scores.json').write_text(json.dumps(result,indent=2,allow_nan=False))
