"""Motion at cold sites versus all directions at identical depths and forcing."""
from pulse264 import OUT,path,CUT,np,mf,save,D,W
from score264 import model,ledger


def main():
    rows = []
    for state in ('original','older'):
        for code in ('local','earth'):
            d = ledger(code,state=='older')
            with np.load(OUT/state/path(code).name) as f:
                x = f['x'][0]
                use = (f['z']>=1700.e3)&(f['live']>0)
                p,z,ids,live = [f[k][use] for k in ('pos','z','ids','live')]
            m = d['mass'][ids]*live
            for case in ('original','mean','full','normalized'):
                g = model(case)
                j = g.index(z)
                v = g.op.coefficients(x)
                u,h = g.op.velocity(v,p,CUT+(j+.5)*mf.LAYER_M,CUT)
                south = mf._tangent_basis(mf.fields.node_loc(p))[0]
                toward = np.sign(p[:,2])*(south*h).sum(1)
                # The poloidal and toroidal vector harmonics are orthogonal.
                angular = (abs(v[:,1:])**2*(W*D*(D+1))).sum((1,2))/(4*np.pi)
                radial = (abs(v[:,0])**2*W).sum(1)/(4*np.pi)
                wall = np.minimum(1.,(2891.e3-z)/(.5*g.width))
                for tag,ix in [('deep',z<2500.e3),('base',z>=2500.e3)]:
                    def avg(a):
                        return np.average(a[ix],weights=m[ix])
                    rows.append(dict(code=code,state=state,case=case,band=tag,
                               coldH=1000*np.sqrt(avg((h*h).sum(1))),allH=1000*np.sqrt(avg(angular[j])),
                               coldR=1000*np.sqrt(avg((wall*u)**2)),allR=1000*np.sqrt(avg(wall**2*radial[j])),
                               descent=-1000*avg(wall*u),toward=1000*avg(toward)))
    save(OUT/'motion.csv',rows)


if __name__=='__main__':
    main()
