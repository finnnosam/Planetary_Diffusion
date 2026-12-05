"""Pass 141: is the opening fixture's shortfall a rate or a one-off lag? 30 steps of 'opening' (fixture.py's setup
and step), cumulative created area against the analytic lune; rate = slope of the cumulative created area over steps
11-30 against the analytic per-step area, lag = analytic minus created after 30 steps, in steps of opening.
The environment variable CLAIM_RULE sets the rule.
  python outputs/planet-calibration/precheck-p140-transform/opening_rate.py [steps]"""
import sys, runpy
from pathlib import Path
steps = int(sys.argv[1]) if len(sys.argv) > 1 else 30
sys.argv = [sys.argv[0], '217', '0', '3']
F = runpy.run_path(str(Path(__file__).with_name('fixture.py')), run_name='fixture')
import numpy as np
from planet_grid import fields
g, R = F['g'], F['R']
print('claim_rule', F['RULE'])
for raw in ((0, 0, 1), (1, 2, 3), (2, -3, 1), (-3, 1, 4)):
    axis = np.array(raw, float)/np.linalg.norm(raw)
    e = np.cross(axis, [1., 0., 0.] if abs(axis[0]) < .9 else [0., 1., 0.]); e /= np.linalg.norm(e)
    for v in (1., 3.):
        th = v*1e-2*1e6/R
        A = 2*R**2*2*th
        sim = F['setup'](axis)
        rots = [fields.rotation(e, th), fields.rotation(e, -th)]
        c = np.cumsum([F['step'](sim, rots)[0] for _ in range(steps)])
        x = np.arange(11, steps+1)
        slope = np.polyfit(x, c[10:], 1)[0]
        print(f"{str(raw):10s} {v:.0f} cm/yr: rate (steps 11-{steps}) {slope/A*100:5.1f}% of analytic; after {steps} steps "
              f"{c[-1]/(A*steps)*100:5.1f}% of the lune, lag {(A*steps-c[-1])/A:+.1f} steps", flush=True)
