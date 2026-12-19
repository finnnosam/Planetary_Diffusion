"""Compare the power of every sampled parcel against independently integrated viscous work."""
from run261 import OUT,RADII,FACTORS,np,mf,R,save
from plates260 import generated
from planet_tectonics.slab_transport import Interior,YEAR
from audit259 import evaluate,D,budget
from profiles247 import kernels


def main():
    rows = []
    f = generated(45).mantle.flow
    for mode,k,law in zip(('open','partial'),kernels('sh08',tuple(RADII)),('open','P')):
        op = Interior(k)
        for code in ('local','earth','generated'):
            if code=='generated':
                r = f.record
                pos,z,mass = r.pos,r.z,r.mass
                x = r.layer_loads(f.z_cut,len(f.radii),R,31,factor=f.factor)
            else:
                with np.load(OUT/f'{code}-{mode}-stokes-1.npz') as file:
                    pos,z,mass,x = file['pos'],file['z'],file['mass'],file['x'][0]
            ids = z>=300.e3
            c = op.coefficients(x)
            u,v = op.velocity(c,pos[ids],z[ids],300.e3)
            layer = ((z[ids]-300.e3)//mf.LAYER_M).astype(int)
            weight = mass[ids]*FACTORS[layer]
            work = -mf.G*(weight@u)/YEAR/1.e12
            _,w = evaluate(RADII,x[None],np.zeros((1,len(D))),law,None)
            a = budget(w,0,1,31)
            error = abs(work+a['phase']-a['diss'])/a['diss']
            assert error<1.e-6
            h = np.linalg.norm(v,axis=1)
            deep = z[ids]>=2500.e3
            rows.append(dict(code=code,law=mode,work=work,phase=a['phase'],diss=a['diss'],error=error,
                             tangent_peak=h.max()*1.e3,basal=np.average(h[deep],weights=weight[deep])*1.e3))
    save(OUT/'power.csv',rows)


if __name__=='__main__':
    main()
