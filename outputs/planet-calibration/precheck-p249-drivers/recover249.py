"""Recover skipped geometry in a separate archive, keeping E3 immutable."""
from pathlib import Path
import sys
from concurrent.futures import ProcessPoolExecutor

BASE = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(BASE/'precheck-p49-e3'))
OUT = BASE.parent/'earth-drivers-249'
DATA = BASE.parents[1]/'data'/'Muller2019'


def generate(lo):
    from trenches import run
    path = next(DATA.rglob('SimplifiedFiles'))
    run(str(next(path.glob('*.rot'))),str(next(path.glob('*Networks.gpmlz'))),
        range(lo,min(lo+25,251)),OUT/f'extra-{lo}.npz',supplement_only=True)


if __name__=='__main__':
    OUT.mkdir(exist_ok=True)
    with ProcessPoolExecutor(5) as pool:
        list(pool.map(generate,range(0,251,25)))
