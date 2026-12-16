"""Check the Amazon step against the plume inventory at the initial condition."""
import numpy as np
from sites229 import OUT, inputs
from run228 import win, ROOT
from scripts.earth_event_atlas import coords, save


def main():
    a,_,masks = inputs()
    sim,_,_ = win.start(ROOT)
    mantle = sim.mantle
    k = masks['Amazon']
    w = a['area'][k]
    with np.load(OUT/'terms.npz') as x:
        nodes = x['nodes'][:,k]
        swell = x['swell'][:,k]
    candidates = [h for h in mantle.hotspots if -103<h['end']<=-102]
    assert len(candidates)==1
    h = candidates[0]
    lon,lat = coords(h['pos'][None,:])
    p = mantle.p
    disc = p['hotspot_swell_m']*mantle._disc(h['pos'],p['hotspot_swell_radius_km']*1000)
    rows = []
    for t in range(249,98,-1):
        mantle.advance(-t,1.)
        if t>104:
            continue
        j = nodes[249-t]
        observed = swell[249-t]
        np.testing.assert_allclose(mantle.swells(-t)[j],observed,rtol=0,atol=1.e-7)
        effect = disc[j] if -t<h['end'] else np.zeros_like(observed)
        rows.append(dict(age=t,longitude=lon[0],latitude=lat[0],expiry_ma=-h['end'],
                         total=np.average(observed,weights=w),plume=np.average(effect,weights=w),
                         remaining=np.average(observed-effect,weights=w),
                         if_kept=np.average(disc[j],weights=w)))
    save(OUT/'hotspot.csv',rows)


if __name__=='__main__':
    main()
