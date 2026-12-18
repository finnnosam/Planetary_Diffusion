"""Swap single older Farallon windows on the two end-member histories."""
import sys
from run251 import factors, run

WINDOWS = ((100,125),(125,150),(150,250))


def windows(d,target):
    far,other,recent = factors(d,target)
    t = d['burial']
    return [*(far&(t>=lo)&(t<hi) for lo,hi in WINDOWS),other,recent]


if __name__=='__main__':
    run(sys.argv[1],split=windows)
