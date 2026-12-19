"""Time refinement of the rounded, open-transition Earth experiment."""
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'precheck-p267-displacement'))
from score267 import CODES, np, OUT as LAST, name, read, save, supply, Study, J, DEGREES, rms
from history267 import run
from smooth267 import Smooth
from area267 import R

OUT = LAST.parent/'earth-forcing-268'
OUT.mkdir(exist_ok=True)
CASES = ('smooth','path','refresh','half','coupled')


def file(code,case):
    if case=='smooth':
        return name(code,case)
    prefix = code+'-limited-262-9-'
    tag = '2-1024' if case=='half' else '1-2048'
    return OUT/case/(prefix+tag+'-open.npz')


def simulate(code,case):
    assert case in CASES[1:] and code in CODES
    d = supply(code,500)
    place = file(code,case).parent
    place.mkdir(exist_ok=True)
    traces = np.lib.format.open_memmap(place/(code+'-all.npy'),mode='w+',dtype='f4',
                                       shape=(50,len(d['mass']),5))
    heat = []
    def sample(g,age,x,r,ids,live,hp,hz,hm):
        if age%10:
            return
        row = traces[int(age//10)]
        row[:] = np.nan
        row[ids,:3] = r.pos
        row[ids,3] = r.z
        row[ids,4] = live
        heat.append(g.loads(hp,hz,-hm))

    kwargs = dict(sub='2',count='1024')
    if case!='half':
        from split268 import split
        kwargs = dict(advance=split(case))
    run(code,'limited',start_age=500,events=d,solver=Smooth(),folder=place,
        snapshot=sample,**kwargs)
    traces.flush()
    assert file(code,case).is_file()
    np.save(place/(code+'-heat.npy'),np.stack(heat[::-1]))


if __name__=='__main__':
    simulate(*sys.argv[1:])
