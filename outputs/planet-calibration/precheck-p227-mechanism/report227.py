"""Paired changes from each regional start, aligned by elapsed Myr."""
import csv
import json
from pathlib import Path

import numpy as np
from replay227 import OUT, OUTPUTS


def read(file):
    with file.open() as f:
        return list(csv.DictReader(f))


def build():
    steps = read(OUT/'steps.csv')
    totals = read(OUT/'contributions.csv')
    earth = read(OUTPUTS/'earth-vertical-226/movement.csv')
    panels = []
    for name,start in [('Amazon',40),('Parana',40),('North minus South',30)]:
        chosen = sorted([r for r in steps if r['region']==name and start-15<int(r['older'])<=start],
                        key=lambda r:-int(r['older']))
        assert len(chosen)==15
        target = next(r for r in totals if r['region']==name and int(r['older'])==start
                      and int(r['younger'])==start-15)
        fields = {}
        for key in ['ground','run_ground','no_slab','base','air','wet_extra','thermal_extra',
                    'dry_thermal','swell']:
            fields[key] = np.cumsum([0.]+[float(r[key]) for r in chosen]).tolist()
            np.testing.assert_allclose(fields[key][-1],float(target[key]),atol=1.e-7)
        def observed(n):
            return next(r for r in earth if r['region']==n and int(r['older'])==start
                        and int(r['younger'])==start-15)
        if name=='North minus South':
            estimates = [float(observed('North')['earth_relative'])-float(observed('South')['earth_relative'])]
        else:
            estimates = [float(observed(name)[k+'_ground']) for k in ['Miller','Haq']]
        panels.append(dict(start=start,earth=estimates,**fields))
    page = Path(__file__).with_name('viewer.html').read_text(encoding='utf8')
    (OUT/'index.html').write_text(page.replace('__PANELS__',json.dumps(panels,allow_nan=False)),encoding='utf8')


if __name__=='__main__':
    build()
