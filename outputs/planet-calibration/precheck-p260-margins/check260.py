"""Check the strain in physical space and verify the independent runs agree."""
from run260 import OUT,np,mf
from membrane260 import Shell
from states259 import read


def strain():
    # Compare a mixed poloidal and toroidal mode with centered directional
    # derivatives of the actual 3-D surface velocity in a tangent frame.
    layer = Shell(12,64)
    rng = np.random.default_rng(260)
    v = rng.normal(size=(2,len(layer.d)))+1j*rng.normal(size=(2,len(layer.d)))
    v[:,layer.w==1] = v[:,layer.w==1].real
    div,s = layer.strain(v)
    i,j = rng.integers(0,64,64),rng.integers(0,128,64)
    z = np.polynomial.legendre.leggauss(64)[0][::-1][i]
    a = j*np.pi/64
    h = np.sqrt(1-z*z)
    p = np.stack([h*np.cos(a),h*np.sin(a),z],axis=1)
    e = np.stack([-np.sin(a),np.cos(a),0*z],axis=1)
    t = np.cross(e,p)
    def velocity(pos):
        return mf.gradient(v[0],12,pos)+np.cross(pos,mf.gradient(v[1],12,pos))
    def derivative(b):
        step = 1.e-5
        c,d = np.cos(step)*p,np.sin(step)*b
        return (velocity(c+d)-velocity(c-d))/(2*step)
    def dot(x,y):
        return (x*y).sum(1)
    u,w = derivative(t),derivative(e)
    tr = dot(u,t)+dot(w,e)
    shear = np.hypot(dot(u,t)-dot(w,e),dot(u,e)+dot(w,t))
    np.testing.assert_allclose(div[0,i,j],tr,atol=.0001)
    np.testing.assert_allclose(np.hypot(*s[:,i,j]),shear,atol=.0001)


def main():
    strain()
    def table(name,n):
        rows = read(OUT/(name+'.csv'))
        assert len(rows)==n,(name,len(rows))
        return rows
    dated = table('dated',14*51)
    for r in table('profiles',14):
        t = [a for a in dated if all(a[k]==r[k] for k in ('code','profile','phase_law'))]
        assert [int(a['age']) for a in t]==list(range(0,251,5))
        assert max(float(a['error']) for a in t)<1.e-6
        np.testing.assert_allclose(float(r['rmse']),float(r['thick_rmse']))
    for r in table('heat',8):
        key = 'full' if r['law']=='P' else 'dynamic'
        log = table(f"{r['code']}-{key}-{r['mode']}",250)
        assert max(float(a['error']) for a in log)<1.e-10
    for r in table('coupled',36):
        assert float(r['closure'])<1.e-6 and float(r['error'])<1.e-7
    for r in table('record',12):
        if r['normalization']=='actual' and r['name']!='earth':
            v, = [a for a in table('loads',45) if a['name']==r['name'] and a['region']=='total']
            np.testing.assert_allclose(float(v['power']),float(r['total']))
    for r in table('network',48):
        if r['n']=='512' and r['mask']=='edge':
            a, = [a for a in table('plates',96) if all(a[k]==r[k] for k in ('age','degree','sigma'))]
            np.testing.assert_allclose(float(r['cost']),float(a['w200']))
    rows = table('replace',72)
    sites = table('places',576)
    for r in table('deep',16):
        same = lambda a:all(a[k]==r[k] for k in ('model','law','code'))
        a, = [a for a in rows if same(a) and a['change']=='deep']
        np.testing.assert_allclose(float(a[r['ref']+'_VR']),float(r['both']))
        b = [float(b['total']) for b in sites if same(b) and b['ref']==r['ref']]
        np.testing.assert_allclose(sum(b),float(r['both'])-float(r['start']))
        assert float(r['start'])<=float(r['scalar'])<=float(r['separate'])+1.e-10
    print('Strain, power, transport, gravity and attribution checks passed.')


if __name__=='__main__':
    main()
