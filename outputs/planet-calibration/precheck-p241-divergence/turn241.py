"""Screen for local reversal on the very same reconstructed segment and entry date."""
import numpy as np
from trace241 import OUT, FULL, save
from flux241 import combined, ledger, trench
from compare234 import coords


def dominant(d,e,t):
    # Restrict to the same unordered pair on both histories. Archived plate
    # identities describe confirmation, so this is only an onset screen.
    lo,hi = np.searchsorted(d['burial'],[t,t+1],sorter=d['order'])
    i = d['order'][lo:hi]
    k = np.flatnonzero(e['burial']==t)
    dots = d['pos'][i]@e['pos'][k].T
    ref = k[dots.argmax(1)]
    near = dots.max(1)>=np.cos(150/6371)
    a,b = d['donor'][i],d['host'][i]
    m = d['mass'][i]
    s,o = e['donor'][ref],e['host'][ref]
    x = np.bincount(ref,weights=m*near*((a==s)&(b==o)),minlength=len(e['mass']))[k]
    y = np.bincount(ref,weights=m*near*((a==o)&(b==s)),minlength=len(e['mass']))[k]
    return k,x-y


def main():
    e = trench()
    arms = [combined(),ledger(FULL,250,0)]
    for d in arms:
        d['order'] = np.argsort(d['burial'])
    rows = []
    for t in range(249,-1,-1):
        (k,x),(_,y) = [dominant(d,e,t) for d in arms]
        i = np.flatnonzero(x*y<0)
        lon,lat = coords(e['pos'][k[i]])
        for j,u,v in zip(i,lon,lat):
            r = k[j]
            rows.append(dict(t=t,segment=r,lon=u,lat=v,lower=e['donor'][r],upper=e['host'][r],
                             old_net=x[j],full_net=y[j],reference_km2=e['area'][r]/1e6))
    save(OUT/'reversals.csv',rows)
    for region in ('global','East Asia'):
        keep = [r for r in rows if region=='global' or (120<=r['lon']<150 and 30<=r['lat']<60)]
        print(region,keep[0])
        for pair in sorted({(int(r['lower']),int(r['upper']),bool(r['full_net']>0)) for r in keep}):
            ages = {r['t'] for r in keep if (r['lower'],r['upper'],r['full_net']>0)==pair}
            first = max((t for t in ages if set(range(t-4,t+1))<=ages),default=None)
            if first:
                print(pair,first)


if __name__=='__main__':
    main()
