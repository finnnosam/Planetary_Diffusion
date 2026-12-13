"""Cross the mantle dependence of initial sediment placement and inferred crust."""
import json
from unittest.mock import patch
import numpy as np

from compensation import ROOT, OUT, historical, Driven, masks, surface_fn, slope
from ensemble import sample, REF
from planet_tectonics.start import start_sediment
from scripts.earth_history import read_earth
from scripts.earth_mantle import omit_background
from scripts.earth_relief import infer, install


def initial(background=None):
    root = ROOT/'warm'
    def place(crust,area,xyz,cont,rng,p,bare):
        if background is not None:
            bare = bare-background[cont]
        return start_sediment(crust,area,xyz,cont,rng,p,bare)
    with patch('scripts.historical_start.start_sediment',place):
        return historical(root/'initial.npz',0,sim_class=Driven,slabs=root/'slabs.npz')[0]


def describe(s,bg,base,draws):
    far = masks(s)['interior']
    a = s.g.area[far]
    def regress(v):
        return slope(bg[far],v[far],a)
    f = surface_fn(s)
    def wet(d):
        z = f(base+d)[far]
        return float(100*np.average(z<=0,weights=a))
    return dict(without=regress(f(base)),crust=regress(s.world['thick']),cover=regress(s.world['sed']),
                wet=wet(bg),absent=wet(0.),redraw=[wet(d) for d in draws])


def run():
    ref = initial()
    m = ref.mantle
    bg = m._knots_at(m.unplaced,-250)
    base = m.flow.h_air+m.swells(-250)
    np.testing.assert_allclose(ref.dyn,base+bg,atol=1e-8)
    draws = [sample(m,250,k)[2] for k in range(1,17)]
    assert m.knots_t[2]==-210
    results = {}
    for cover in (True,False):
        for fit in (True,False):
            s = initial(None if cover else bg)
            for k in ('thick','therm','cont'):
                np.testing.assert_array_equal(s.world[k],ref.world[k])
            if not fit:
                omit_background(s)
            prior = describe(s,bg,base,[])
            thick,meta = infer(s,read_earth(250),spatial=True)
            install(s,thick,meta['sea_m'])
            if cover:
                folder = REF if fit else REF.parent/'slabs'
                with np.load(folder/'250.npz') as d:
                    for k in ('crust_thickness_m','sediment','elevation_m'):
                        np.testing.assert_array_equal(d[k],s.state()['sediment_m' if k=='sediment' else k])
            final = describe(s,bg,base,draws)
            r = dict(cover=cover,fit=fit,prior=prior,final=final,rms=meta['rms_m'],volume=meta['volume_change_pct'])
            results[f'{int(cover)}{int(fit)}'] = r
            print(cover,fit,'prior',np.round(list(prior.values())[:3],2),'final',
                  np.round(list(final.values())[:5],2),'redraw median',round(np.median(final['redraw']),2),
                  'rms',round(r['rms'],2),flush=True)
    (OUT/'initial.json').write_text(json.dumps(results,indent=2,allow_nan=False))


if __name__=='__main__':
    run()
