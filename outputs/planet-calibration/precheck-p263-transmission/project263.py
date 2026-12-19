"""Project static and actual flow onto pass 262 entrant directions below 2,500 km."""
import ducc0
from common263 import Compare,KEYS,CODES,OUT,path,mf,D,W,SCALES,np,save,BANDS,YEAR
from paths263 import CUT


def adjoint(c,p,z,vec):
    result = np.zeros((len(c.z),len(D)),complex)
    index = c.j[c.g.index(z)]
    for j in np.unique(index):
        take = index==j
        loc = mf.fields.node_loc(p[take])
        a = np.array([(vec[take]*b).sum(1) for b in mf._tangent_basis(loc)])
        x = ducc0.sht.experimental.adjoint_synthesis_general(
            map=a,spin=1,lmax=31,loc=loc,epsilon=1.e-10,nthreads=1)
        result[j] = x[0]*np.sqrt(D*(D+1))*W
    return result


def paths(c,code):
    with np.load(OUT/(code+'.npz')) as f:
        p,z,vec,age,expected = [f[k] for k in ('p','z','vec','age','expected')]
    j = c.j[c.g.index(z)]
    a = adjoint(c,p,z,vec)
    for key in KEYS:
        u = c.coeff(key,'middle')
        direct = c.op.velocity(u,p,CUT+(j+.5)*mf.LAYER_M,CUT)[1]
        np.testing.assert_allclose((vec*direct).sum(),np.vdot(a,u[:,1]).real,atol=1.e-6)
    # Pull the functional back onto source shells. Its units include
    # chord length, residence, spherical geometry, and the mass weights.
    response = np.zeros_like(a)
    for l in range(1,32):
        response[:,D==l] = YEAR*c.op.response[l,:,1].T@a[:,D==l]
    np.testing.assert_allclose(np.vdot(response,c.load(code)),np.vdot(a,c.coeff(code)[:,1]),atol=1.e-6)
    np.save(OUT/(code+'-gradient.npy'),response)
    rows = []
    for key in KEYS:
        for rule in ('center','split'):
            for band in BANDS:
                u = c.coeff(key,band,rule)[:,1]
                for scale,mask in SCALES.items():
                    km = np.vdot(a,u*mask).real
                    rows.append(dict(path=code,key=key,rule=rule,band=band,scale=scale,km=km))
    temporal = []
    with np.load(path(code)) as f:
        series = f['x']
    for lo in range(0,250,25):
        use = (age>=lo)&(age<lo+25)
        if not use.any():
            continue
        b = adjoint(c,p[use],z[use],vec[use])
        row = dict(path=code,lo=lo,actual=expected[use].sum())
        for key in KEYS:
            row[key] = np.vdot(b,c.coeff(key,'middle')[:,1]).real
        approx = 0.
        for t in range(lo,lo+25,5):
            take = (age>=t)&(age<t+5)
            if not take.any():
                continue
            avg = .5*(series[t//5]+series[t//5+1]) if t<245 else .5*series[-1]
            u = c.g.op.coefficients(avg*((c.g.z>=660e3)&(c.g.z<1700e3))[:,None])
            approx += np.vdot(adjoint(c,p[take],z[take],vec[take])[c.j],u[:,1]).real
        temporal.append(dict(**row,interpolated=approx))
    return rows,temporal


if __name__=='__main__':
    c = Compare()
    pairs = [paths(c,code) for code in CODES]
    save(OUT/'paths.csv',pairs[0][0]+pairs[1][0])
    save(OUT/'dated.csv',pairs[0][1]+pairs[1][1])
