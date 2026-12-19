"""Power due to the velocity of removal versus Stokes mobility of the stored anomalies."""
from loads260 import generated,PATHS,evaluate,budget,D,save,OUT,R,np
from work259 import G,TW
from motion258 import UNIT
from parcels244 import data,deposit,RADII


def main():
    rows = []
    r = RADII
    h = (R-r)/1000
    # Entire lower mantle bins below the 650-700 km bin.
    deep = h>700.
    def mass(x):
        return x[:,0].real*np.sqrt(4*np.pi)*r**2
    with np.load(PATHS['local']/'loads.npz') as f:
        ref = f['loads']
        np.testing.assert_array_equal(r,f['radii'])
    for name in ('seed45','seed44','local','earth'):
        if name.startswith('seed'):
            f = generated(int(name[4:])).mantle.flow
            assert f.record.v_lm==.012
            x = f.record.layer_loads(f.z_cut,len(r),R,31,f.nthreads,f.factor)
            np.testing.assert_allclose(mass(x),f.record.mass_by_layer(f.z_cut,len(r))*f.factor,rtol=1.e-8)
        elif name=='earth':
            x = deposit(data(name))[0]
        else:
            x = ref
        assert mass(x).min()>0.
        for label,a in [('actual',x),('total',x*mass(ref).sum()/mass(x).sum()),
                        ('layers',x*(mass(ref)/mass(x))[:,None])]:
            if label=='layers':
                np.testing.assert_allclose(mass(a),mass(ref))
            stack = np.stack([a,a*deep[:,None],a*(~deep)[:,None]])
            _,w = evaluate(r,stack,np.zeros((3,len(D))),'open',None)
            total,lower,upper = [budget(w,i,1,24)['body'] for i in range(3)]
            power = (total+lower-upper)/2
            imposed = mass(a)[deep].sum()*G*12/UNIT/TW
            rows.append(dict(name=name,normalization=label,mass=mass(a).sum()/1e18,
                             total=total,lower=power,imposed=imposed,mm_yr=power*12/imposed))
    save(OUT/'record.csv',rows)


if __name__=='__main__':
    main()
