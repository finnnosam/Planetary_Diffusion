"""Independent mantle design study. Fixed, linear response to thermal mass in slabs."""
import argparse
import csv
import numpy as np

from planet_grid.paths import DATA, OUTPUTS
from planet_grid.sphere_graph import CubeSphere
from planet_tectonics.mantle import measured_power_air_m2,placed_share
from planet_tectonics.params import PARAMS
from planet_tectonics import mantle_flow as mf
from scripts.earth_event_atlas import save

DATASET = OUTPUTS/'planet-calibration'
SINK = OUTPUTS/'earth-mantle-207'
PRIOR = OUTPUTS/'earth-history-173/prehistory/slabs.npz'


def ref():
    # Same air convention and harmonics as the existing empirical calibration.
    with np.load(DATASET/'precheck-p101-degree/e3_thermo_H.npz') as d:
        lm = int(d['lmax'])
        H = d['H']
    initial = mf.spectrum(H,lm)*4*np.pi
    measured = np.zeros(lm+1)
    measured[:31] = measured_power_air_m2()
    target = measured*placed_share(lm)
    gain = np.sqrt(np.divide(target,initial,out=np.zeros_like(target),where=initial>0))
    np.testing.assert_allclose(target,initial*gain**2,rtol=1.e-12)
    return H,initial,measured,gain


def response_checks():
    SINK.mkdir(exist_ok=True)
    H,initial,measured,gain = ref()
    lmax=len(gain)-1
    with np.load(DATASET/'precheck-p50-geoid/e3_loads.npz') as d:
        assert int(d['lmax'])==lmax==31
        r=d['radii']
        x=d['loads_0']*mf.thermo_ratio((6371.e3-r)/1e3)[:,None]
    base,eta=mf.read_viscosity(DATA/'mantle'/'visc.sh08')
    K=mf.FlowKernels(6371.e3,r,base,eta,lmax)
    def solve(load):
        h,v=K.surface(load)
        return h/PARAMS['rho_mantle'],v*3.15576e7
    h,v=solve(x)
    err=np.abs(H-h)
    print('max absolute error on E3',err.max(),'L2 relative',np.linalg.norm(err)/np.linalg.norm(H))
    print('error by degree',np.sqrt(mf.spectrum(h-H,lmax)))
    # Preserve the initially failed comparison. Check calibration and
    # proportionality separately on a *single* set of reference harmonics.
    print('independent replay within original per-component tolerance',
          np.allclose(h,H,rtol=1.e-8,atol=1.e-8))
    print('RMS raw, calibrated, whole observed',*(round(np.sqrt(y.sum()/4/np.pi),4)
           for y in (initial,initial*gain**2,measured)))
    print('gain range',gain[gain>0].min(),gain.max(),'max degree',gain.argmax())
    print('power values',','.join(f'{v:.15g}' for v in initial[1:31]))
    tags = mf.alm_l(lmax)
    def evaluate(load,mode):
        h,v=solve(load)
        if mode=='measured':
            y=mf.spectrum(h,lmax)*4*np.pi
            scale=np.sqrt(np.divide(measured*placed_share(lmax),y,out=np.zeros_like(y),where=y>0))
        elif mode=='response':
            scale=gain
        else:
            scale=np.ones_like(gain)
        return h*scale[tags],v*scale[tags]
    # Split by depth. The two records generate different patterns.
    a = x.copy()
    a[::2] *= 0
    b = x-a
    for m,n in zip(evaluate(x,'measured'),evaluate(x,'response')):
        print('E3 independent relative norm change',np.linalg.norm(m-n)/np.linalg.norm(m))
    # Reference signal as saved in pass 101.
    np.testing.assert_allclose(mf.spectrum(H*gain[tags],lmax)*4*np.pi,
                               measured*placed_share(lmax),rtol=1.e-12)
    rows=[]
    for mode in ('flow','measured','response'):
        full=evaluate(x,mode)
        split_a,split_b=evaluate(a,mode),evaluate(b,mode)
        for frac in (0.,.001,1.,2.):
            vals=evaluate(frac*x,mode)
            for name,y,ref_y,q,r in zip(('height','velocity'),vals,full,split_a,split_b):
                if frac==0.:
                    assert not y.any()
                split=np.linalg.norm(q+r-ref_y)/np.linalg.norm(ref_y)
                change=np.linalg.norm(y)/np.linalg.norm(ref_y)
                error=np.linalg.norm(y-frac*ref_y)/np.linalg.norm(ref_y)
                if mode!='measured':
                    assert split<1.e-8 and error<1.e-8
                rows.append(dict(mode=mode,quantity=name,fraction=frac,response=change,error=error,split=split))
    save(SINK/'signals.csv',rows)
    with np.load(PRIOR) as d:
        r = mf.SlabRecord(PARAMS['slab_dip_deg'],PARAMS['lm_sink_mm_yr'])
        for k in ('pos','z','mass','born','dirn','speed'):
            setattr(r,k,d[k])
        r.deposited_kg,r.exited_kg=float(d['deposited']),float(d['exited'])
    np.testing.assert_allclose(r.total_mass()+r.exited_kg,r.deposited_kg,rtol=1.e-11)
    flow=mf.MantleFlow(CubeSphere(217),dict(PARAMS,threads=2,flow_power='flow'))
    flow.record=r
    flow.update()
    coeff=flow.H*gain[tags]
    print('500-250 RMS raw / fixed',np.sqrt(flow.raw_power.sum()/4/np.pi),
          np.sqrt(mf.spectrum(coeff,lmax).sum()))
    save(SINK/'spectrum.csv',[dict(degree=i,P_E3_m2=initial[i],observed=measured[i],share=placed_share(lmax)[i],
        factor=gain[i],inherited=flow.raw_power[i],predicted=flow.raw_power[i]*gain[i]**2) for i in range(lmax+1)])


def time_series():
    """Read the per-step raw powers gathered alongside the verified material ledger."""
    SINK.mkdir(exist_ok=True)
    _,_,measured,gain=ref()
    with (OUTPUTS/'earth-windows-207/ledger-250/flow.csv').open() as f:
        records=list(csv.DictReader(f))
    assert [int(r['age']) for r in records]==list(range(250,-1,-1))
    history=[]
    for row in records:
        t=int(row['age'])
        raw=np.array([float(row[f'l{k}']) for k in range(len(gain))])
        fixed=raw*gain**2
        rms=lambda y:np.sqrt(y.sum()/4/np.pi)
        np.testing.assert_allclose(rms(measured*placed_share(31)*(raw>0)),float(row['placed']),atol=1.e-6)
        history.append(dict(age=t,raw=rms(raw),rescaled=float(row['placed']),
             response=rms(fixed),whole=rms(measured),mass=float(row['mass']),
             **{f'd{i}':k for i,k in enumerate(fixed)}))
    save(SINK/'time.csv',history)
    tail=np.array([q['response'] for q in history[-41:]])
    print('RMS late',tail.min(),tail.mean(),tail.max(),'peak anywhere',
          max((v['response'],v['age']) for v in history),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('action',choices=['check','history'])
    args=p.parse_args()
    (response_checks if args.action=='check' else time_series)()
