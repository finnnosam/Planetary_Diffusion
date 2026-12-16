"""Independent geoid response of the measured subduction reconstruction and tomography."""
import numpy as np

from fixed230 import OUT, OUTPUTS, save
from planet_grid.paths import DATA
from planet_tectonics import mantle_flow as mf
from planet_reviews import mantle_flow_earth as earth


def measure(h,kind):
    pattern = ('oceanic_measurements_circles' if kind=='ocean' else 'continental_measurements_seismic')
    path, = (DATA/'residual_topography').rglob(pattern+'_1_deg.xyz')
    data = np.loadtxt(path)
    lon,lat = np.radians(data[:,:2].T)
    xyz = np.stack([np.cos(lat)*np.cos(lon),np.cos(lat)*np.sin(lon),np.sin(lat)],axis=1)
    prediction = mf.synthesis(h,31,xyz)/(2270. if kind=='ocean' else 3300.)
    observed = data[:,2]*1000
    result = {kind+'_correlation':np.corrcoef(prediction,observed)[0,1]}
    if kind=='ocean':
        result.update(ocean_ratio=prediction.std()/observed.std(),
                      ocean_rmse=np.sqrt(np.mean((prediction-observed)**2)))
    return result


def compare():
    radius = 6371e3
    def layers(*rows):
        return (np.r_[mf.CMB_RADIUS_M/radius,[1-z*1e3/radius for z,_ in rows[1:]]],
                np.array([v*1e21 for _,v in rows]))
    profiles = dict(sh08=mf.read_viscosity(DATA/'mantle'/'visc.sh08'),
                    R93=layers((2891,37),(670,1),(100,11)),
                    LR98=layers((2891,50),(670,1),(130,10)),H84=layers((2891,30),(670,1)))
    degree = mf.alm_l(31)
    weights = np.where(mf.alm_m(31)==0,1.,2.)*((degree>=2)&(degree<=8))
    def product(a,b):
        return np.sum(weights*(a*b.conj()).real)
    def observation(path):
        tok = path.read_text().split()
        return earth.real_to_alm(np.array(tok[6:],float).reshape(-1,2),31)
    obs = [observation(DATA/'mantle'/f'egm2008-hc-geoid.{label}.ab')
           for label in ('chambat.31','nakiboglu')]
    with np.load(OUTPUTS/'planet-calibration/precheck-p50-geoid/e3_loads.npz') as d:
        radii = d['radii']
        cases = {label:(radii,d['loads_0']*factor((radius-radii)/1000)[:,None])
                 for label,factor in [('E3 historical check',mf.alpha_ratio),('E3 thermodynamic',mf.thermo_ratio)]}
    for arm in ('open','partial'):
        path = OUT/f'{arm}-loads.npz'
        if path.exists():
            with np.load(path) as d:
                cases['prescribed '+arm] = radii,d['loads']
    for fast in (True,False):
        _,layers = earth.density_loads('smean2',fast,300.)
        cases['fast' if fast else 'full'] = ([radius-z*1000 for z,_ in layers],np.stack([a for _,a in layers]))
    results = []
    for key,(r,loads) in cases.items():
        for model,interface in ((m,i) for m in profiles for i in ('open','partial')):
            base,eta = profiles[model]
            K = mf.FlowKernels(radius,r,base,eta,31,interface=interface)
            N = K.geoid(loads)
            h,v = K.surface(loads)
            row = dict(source=key,model=model,interface=interface,rms=np.sqrt(mf.spectrum(h/3300.,31).sum()),
                       speed_cm_yr=np.sqrt(mf.gradient_power(v,31))*3.15576e9)
            row.update(measure(h,'ocean'))
            row.update(measure(h,'continent'))
            for label,o in zip(('chambat','nakiboglu'),obs):
                row[label+'_VR'] = 1-product(o-N,o-N)/product(o,o)
                row[label+'_correlation'] = product(o,N)/np.sqrt(product(o,o)*product(N,N))
                row[label+'_ratio'] = np.sqrt(product(N,N)/product(o,o))
            results.append(row)
    save(OUT/'geoid.csv',results)


if __name__=='__main__':
    compare()
