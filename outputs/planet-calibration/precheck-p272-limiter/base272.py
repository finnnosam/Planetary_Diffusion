"""Run the same prescribed experiments as 270 and 271 with different slopes."""
from pathlib import Path
from functools import partial
from unittest.mock import patch
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'precheck-p271-transport'))
from base271 import OUT as PRIOR, LAST, save, read, np, mf, CODES, supply, areas, R, UNIT
import volume270, matched271, pulse271

OUT = PRIOR.parent/'earth-limiter-272'
OUT.mkdir(exist_ok=True)
SCHEMES = ('minmod','mc','superbee')


def stats(s):
    values = matched271.pulse_stats(s)
    p,z,m = s.pulse()
    if len(m):
        x,y,h = np.average(p,axis=0,weights=m)
        values.update(lon=np.degrees(np.arctan2(y,x)),lat=np.degrees(np.arctan2(h,np.hypot(x,y))),
                      wall=m[z>=2800.e3].sum()/m.sum())
    return values


def run(case,code,scheme,n=32,nz=52):
    out = OUT/scheme
    out.mkdir(exist_ok=True)
    op = partial(volume270.transport,scheme=SCHEMES.index(scheme))
    mod = dict(pure=pulse271,fixed=matched271,history=volume270)[case]
    with patch.multiple(mod,transport=op,OUT=out):
        if case=='pure':
            with patch.object(mod,'pulse_stats',stats):
                mod.main(code)
        elif case=='fixed':
            mod.run(code,n,nz)
        else:
            mod.verify(int(n),int(nz))
            mod.run(code,'exchange',int(n),int(nz))


if __name__=='__main__':
    run(*sys.argv[1:])
