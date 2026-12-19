"""Independent release reconstruction and scales of the displacement velocity."""
from score267 import np,save,read,OUT,name,supply,CODES,sys
from area267 import areas,R,mf,W
from volume267 import angular,potentials
from stream267 import Stream,L


def source(code,d):
    r = mf.SlabRecord()
    area = areas(code,d)
    limit = d.get('confirmation',d['burial'])-1
    transit = 660.e3/(1.e6*d['speed']*r.sd)
    time = np.minimum(limit,np.floor(d['burial']-transit))
    delta = 660.e3*r.cd/(R*r.sd)
    entry = d['pos']*np.cos(delta)+d['direction']*np.sin(delta)
    q = np.zeros((500,len(W)),complex)
    win = angular()[mf.alm_l(31)]
    vol = np.zeros(500)
    for age in range(500):
        use = time==age
        weight = area[use]*95.e3
        q[age] = mf.point_alm(entry[use],weight/1.e6,31)*win
        vol[age] = weight.sum()
    return vol,q


def main(cases):
    g = Stream(paired=True)
    u,v = potentials(g)
    rows = []
    def magnitude(r,h):
        return 1000*np.sqrt(((abs(r)**2+L*abs(h)**2)@W)/(4*np.pi))
    for code in CODES:
        vol,q = source(code,supply(code,500))
        for case in cases:
            data = read(OUT/case/(code+'-volume.csv'))
            np.testing.assert_allclose([float(r['added']) for r in data[::-1]],vol,rtol=1.e-10,atol=1.)
            with np.load(name(code,case)) as f:
                series = f['x']
            for i,x in enumerate(series):
                age = i*5
                a = g.op.coefficients(x)
                # Compare at the radial stream knots, averaging the one-sided
                # angular velocities for the displacement component.
                h = .5*(v+np.vstack([v[0],v[:-1]]))*g.r[:,None]
                kinematic = magnitude(q[age]*u[:-1]/g.r[:,None]**2,q[age]*h)
                stokes = magnitude(a[:,0],a[:,1])
                for depth in (675,1025,1725,2525,2725):
                    j, = np.flatnonzero(g.z==depth*1.e3)
                    rows.append(dict(code=code,case=case,age=age,depth=depth,
                                     kinematic=kinematic[j],stokes=stokes[j]))
    save(OUT/'source.csv',rows)


if __name__=='__main__':
    main(sys.argv[1:] or ('volume','both','exchange'))
