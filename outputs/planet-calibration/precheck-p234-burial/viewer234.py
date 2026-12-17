"""Self-contained geographic view of the burial and crossing coordinates."""
import json
from pathlib import Path
import numpy as np
from trace234 import OUT
from compare234 import ledger, trench, coords


def points(d):
    use = d['pulse']
    arrays = (*coords(d['pos']),*coords(d['cross']),d['when'],d['burial'],d['donor'],d['age'],d['mass']/1.e18)
    return np.column_stack([v[use] for v in arrays]).round(7).tolist()


def main():
    cases = [points(d) for d in (trench(),ledger(),ledger(OUT/'early',100,70),ledger(OUT/'retain',100,70))]
    template = Path(__file__).with_name('viewer.html').read_text(encoding='utf8')
    (OUT/'index.html').write_text(template.replace('@@DATA@@',json.dumps(cases,allow_nan=False)),encoding='utf8')


if __name__=='__main__':
    main()
