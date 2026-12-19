"""Change only the older prefix of the two prescribed subduction histories."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'precheck-p264-strain'))
from pulse264 import OUT as PREV,run,events,path,np,read,save

OUT = PREV.parent/'earth-memory-265'
OUT.mkdir(exist_ok=True)
CODES = ('local','earth')
STARTS = tuple(range(250,501,50))


def supply(code,start):
    assert start in STARTS
    young = events(code,False)
    if start==250:
        return young
    d = events(code,True)
    n = len(young['mass'])
    take = np.arange(len(d['mass']))<n
    take[n:] = d['burial'][n:]<start
    for k,v in d.items():
        np.testing.assert_array_equal(v[:n],young[k])
    return {k:v[take] for k,v in d.items()}


def file(code,start,seed=262):
    if seed==262 and start in (250,500):
        return PREV/('older' if start==500 else 'original')/path(code).name
    return OUT/str(start)/path(code).name.replace('-262-',f'-{seed}-')


def history(code,start,seed=262):
    dest = file(code,start,seed).parent
    assert dest.parent==OUT
    dest.mkdir(exist_ok=True)
    run(code,'limited',seed=str(seed),start_age=start,events=supply(code,start),folder=dest)


if __name__=='__main__':
    history(sys.argv[1],*map(int,sys.argv[2:]))
