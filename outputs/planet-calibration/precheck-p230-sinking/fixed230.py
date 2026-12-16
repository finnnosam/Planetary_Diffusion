"""Use the previous depth as a travel clock for matched lower mantle loads."""
import sys
from pathlib import Path

import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'precheck-p229-lowlands'))
from sites229 import OUT as OLD, inputs, OUTPUTS, NAMES
from verify228 import resume
from planet_tectonics.mantle_flow import Z_660_M, MantleFlow, synthesis, spectrum
from scripts.earth_event_atlas import save

OUT = OUTPUTS/'earth-sinking-230'


# Depth-varying vertical velocity, based on the in situ ranges in van der Meer et al.
# (2018), sections 4.2–4.3. The knots interpolate a hypothesis, not a measured curve.
# At 1700 km the speed returns to the 12 mm/yr deep reference. Integrate dz/v(z)
# segment by segment. A clock also lets us advance across several knots in one step.
_SINK_Z = np.array([Z_660_M, 1300e3, 1700e3])
_SINK_V = np.array([25., 6., 12.])*1e-3  # m/yr
_SINK_SLOPE = np.diff(_SINK_V)/np.diff(_SINK_Z)
_SINK_T = np.r_[0., np.cumsum(np.log(_SINK_V[1:]/_SINK_V[:-1])/_SINK_SLOPE)]


def lower_mantle_depth(z, years):
    """Advance depths at or below 660 km using the piecewise linear local speed."""
    # In the last segment v is constant, including past the exit for the removal check.
    i = np.searchsorted(_SINK_Z, z, side='right')-1
    dz = z-_SINK_Z[i]
    slope = np.r_[_SINK_SLOPE, 0.]
    a = slope[i]
    dt = np.divide(np.log1p(a*dz/_SINK_V[i]), a, out=dz/_SINK_V[i], where=a!=0)
    clock = _SINK_T[i]+dt+years
    j = np.searchsorted(_SINK_T, clock, side='right')-1
    elapsed = clock-_SINK_T[j]
    b = slope[j]
    return _SINK_Z[j]+_SINK_V[j]*np.divide(np.expm1(b*elapsed), b, out=elapsed.copy(), where=b!=0)


def fixed():
    sim,_ = resume('lagged',42)
    f = sim.mantle.flow
    partial = MantleFlow(sim.g,dict(sim.mantle.p,mantle_interface='partial'))
    a,tr,masks = inputs()
    w = a['area']
    rows = []
    with np.load(OLD/'terms.npz') as d:
        nodes = d['nodes']
    for path in sorted(OLD.glob('load-*.npz')):
        t = int(path.stem[5:])
        with np.load(path) as d:
            r = f.record
            r.z,r.pos,r.mass = d['z'],d['pos'],d['mass']
            old = r.layer_loads(f.z_cut,len(f.radii),sim.g.radius,f.lmax,factor=f.factor)
            np.testing.assert_allclose(f.kernels.surface(old)[0]/f.rho_m,d['H'],atol=1e-7,rtol=0)
            revised = partial.kernels.surface(old)[0]/f.rho_m
            deep = r.z>=Z_660_M
            z = r.z[deep]
            r.z[deep] = lower_mantle_depth(np.full(len(z),Z_660_M),(z-Z_660_M)/.012)
            loads = r.layer_loads(f.z_cut,len(f.radii),sim.g.radius,f.lmax,factor=f.factor)
            for label,H in [('uniform',d['H']),('atlas',f.kernels.surface(loads)[0]/f.rho_m),
                            ('partial',revised)]:
                h = synthesis(H,f.lmax,sim.g.xyz[nodes[249-t]])
                row = dict(age=t,rule=label,rms=np.sqrt(spectrum(H,f.lmax).sum()))
                for name in NAMES:
                    k = masks[name]&(tr['lagged']['key'][250]>=0)
                    row[name] = np.average(h[k],weights=w[k])
                rows.append(row)
    OUT.mkdir(exist_ok=True)
    save(OUT/'fixed.csv',rows)


if __name__=='__main__':
    fixed()
