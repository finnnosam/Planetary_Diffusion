"""Distinguish inventory, coherent loading and propagation at matched Smean2 radii."""
import numpy as np

from budget232 import mf, earth, R, L, OUT, DEPTHS, save, rms, kernels, sources


def main():
    cases = {name:(r,x) for name,r,x in sources() if name in ('adopted','E3 thermodynamic')}
    _,ls = earth.density_loads('smean2',True,300.)
    cases['fast'] = (R-np.array([z for z,_ in ls[:-1]])*1000,np.stack([v for _,v in ls[:-1]]))
    ranges = DEPTHS+[('above',500,650),('below',700,850)]
    rows,individual = [],[]
    for name,(r,x) in cases.items():
        np.testing.assert_array_equal(r,cases['fast'][0])
        z = (R-r)/1e3
        k = kernels(tuple(r))[0]
        h = k.KH[L].T*x/3300
        factor = mf.thermo_ratio(z) if name!='fast' else np.ones(len(z))
        mass = x[:,0].real*np.sqrt(4*np.pi)*r**2
        for j,centre in enumerate(z):
            individual.append(dict(source=name,centre=centre,kg=mass[j],
                                   original_kg=mass[j]/factor[j] if name!='fast' else None,
                                   density_rms=rms(x[j],1,31)/mf.LAYER_M,relief_m=rms(h[j],1,31)))
        for lo,hi in [(1,31),(2,8)]:
            for tag,a,b in ranges:
                ix = (z>=a)&(z<b)
                def norm(v):
                    return rms(v,lo,hi)
                total = sum(map(norm,x[ix]))
                force = norm(x[ix].sum(0))
                relief = norm(h[ix].sum(0))
                rows.append(dict(source=name,depth=tag,band=f'{lo}-{hi}',layers=ix.sum(),
                                 kg=mass[ix].sum(),original_kg=(mass[ix]/factor[ix]).sum() if name!='fast' else None,
                                 sum_rms=total,summed_field_rms=force,coherence=force/total,
                                 relief=relief,response=relief/force))
    save(OUT/'inventory.csv',rows)
    save(OUT/'layers.csv',individual)


if __name__ == '__main__':
    main()
