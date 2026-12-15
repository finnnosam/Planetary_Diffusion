"""Build and verify nearby departures with one control replay per consecutive group."""
import argparse

from scripts.earth_windows import CACHE, ROOT, forced, control, reference, digest, water


def nearby(start, points):
    def capture(s,h,st):
        t = int(-s.t)
        if t in points and not (CACHE/f'restart-{t:03}.npz').exists():
            forced.save_checkpoint(ROOT,CACHE,s,h)
    control(start,min(points)-1,capture)
    saved = reference()
    for t in points:
        s,h = forced.resume(ROOT,t,CACHE)
        assert digest(s.state())==saved[str(t)]
        h,_ = forced.drive(s,h,ROOT/'stages',t)
        water(s)
        assert digest(s.state())==saved[str(t-1)]
        print(t,'verified',flush=True)
        del s,h


if __name__=='__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('ages',type=int,nargs='+')
    a = p.parse_args().ages
    nearby(a[0],a[1:])
