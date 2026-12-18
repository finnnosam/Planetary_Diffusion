"""Independent flux, density, harmonic and phase checks."""
import numpy as np
from flow245 import OUT, mf, Shell, check, transport, synth, adjoint, PARTIAL, response, L, save
from exchange245 import Exchange
from compare245 import reference, sheet
from run245 import Events
from compare234 import coords


def pulse():
    g = Shell(48,1,8)
    rows = []
    for name in ('continuity','earth'):
        e = Events(name)
        d = e.d
        i,j = g.bin(d['cross'])
        # Both additive experiments peak in this 84.375 N, 45 W crossing cell.
        near = (i==1)&(j==84)&(e.enter>=123)&(e.enter<127)
        pairs = np.stack((d['donor'][near],d['host'][near]),axis=1)
        for down,over in np.unique(pairs,axis=0):
            take = near&(d['donor']==down)&(d['host']==over)
            lon,lat = coords(d['pos'][take])
            rows.append(dict(source=name,down=down,over=over,kg=d['mass'][take].sum(),
                             km2=d['area'][take].sum()/1e6,first=d['burial'][take].max(),
                             last=d['burial'][take].min(),floor=d['age'][take].mean(),
                             lon=lon.mean(),lat=lat.mean()))
    save(OUT/'peak.csv',rows)


def test(n):
    g = Shell(n,1,8)
    rng = np.random.default_rng(245)
    pos = np.zeros(g.shape[1:])
    pos[0,0],pos[-1,-1],pos[n//2,n] = 2e15,1.e15,5.e15
    p = Exchange(g)
    added = p.flux(pos)
    np.testing.assert_allclose(-added[0][0].sum(),pos.sum(),rtol=1.e-11)
    zero = np.zeros_like(added[0])
    zero[g.layer] = 1.
    assert not any(a.any() for a in g.faces_from_potential(zero))
    # Compare analytic radial speed with the finite-volume flux on a degree-two field.
    v = np.zeros(45,complex)
    v[mf.alm_index(2,1,8)] = 1.
    ref = synth(v,n,8)
    q = g.faces_from_potential(np.broadcast_to(ref,zero.shape))
    expected = -6*ref*g.area
    radial_error = np.linalg.norm(q[0][0]-expected)/np.linalg.norm(expected)
    assert radial_error<.01
    # Check the quadrature and layout independently of the forward map.
    th = (np.arange(n)+.5)*g.delta
    ph = np.arange(2*n)*g.delta
    xx = np.sin(th[:,None])*np.cos(ph)
    xyz = np.stack([xx,np.sin(th[:,None])*np.sin(ph),np.cos(th[:,None])+0*xx],axis=2)
    np.testing.assert_allclose(ref,mf.synthesis(v,8,xyz.reshape(-1,3)).reshape(ref.shape),atol=1.e-8)
    d = rng.normal(size=ref.shape)
    np.testing.assert_allclose(adjoint(d,8),mf.point_alm(xyz.reshape(-1,3),d.ravel(),8),atol=1.e-6)
    x = reference('continuity')
    s = sheet(x)
    u,h = response(x,s)
    np.testing.assert_allclose(u,PARTIAL.geoid(x),atol=1.e-7)
    np.testing.assert_allclose(h,PARTIAL.surface(x)[0]/3300,atol=1.e-7)
    flow = g.flux(x[:,L<=8],s[L<=8])
    np.testing.assert_allclose(flow[0].sum((1,2)),0.,atol=1.e-12*abs(flow[0]).sum((1,2)).max())
    faces = tuple(a+b for a,b in zip(added,flow))
    cfl,err = check(faces,g.volume,g.layer,pos)
    assert err<1.e-10
    dt = .45/cfl
    c = np.ones(g.shape)
    transport(c,g.volume,faces,dt,1.)
    c[g.layer] += pos*dt/g.volume[g.layer]
    uniform = np.max(abs(c-1))
    assert uniform<1.e-10
    # A localized cold anomaly bows the interface downward (negative sheet).
    raw = np.zeros(g.shape)
    assert not g.phase(raw,31).any()
    raw[7,n//2,0] = 1.e22
    a = g.phase(raw,31)
    np.testing.assert_allclose(a,g.phase(raw*2,31))
    assert synth(a,n,31)[n//2,0]<0
    return dict(n=n,radial_error=radial_error,uniform=uniform,volume_error=err)


if __name__=='__main__':
    OUT.mkdir(exist_ok=True)
    pulse()
    rows = [test(n) for n in (48,72)]
    assert rows[1]['radial_error']<.6*rows[0]['radial_error']
    print(rows)
    save(OUT/'numerics.csv',rows)
