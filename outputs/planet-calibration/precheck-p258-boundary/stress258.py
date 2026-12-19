"""Account for gravity changes from tractions at three radii on fixed volume loads."""
import numpy as np
from run258 import OUT,L,R,base,dest,save,CODES
from profiles247 import prod,rms,OBS
from lid258 import Lid,D
from bird258 import velocity


def responses():
    g = base.Thermal(48,1,L)
    modern = velocity()
    for key in ('full','dynamic','buriedP','buriedT'):
        lid = Lid(g,key)
        law = 'T' if lid.pressure else 'P'
        for code in CODES:
            for source in ('P','T',key):
                with np.load(dest(code,48,source)/'result.npz') as f:
                    x,s,ref = f['x'],f['T'][2],f[law]
                free = lid.background(x,s,D)[1]
                for name,u in [('stage',lid.velocity(1)[0]),('bird',modern*lid.radius/R)]:
                    y = lid.endpoint(x,u,s)
                    terms = lid.terms[:,D]*(u-free)
                    np.testing.assert_allclose(terms.sum(0),y[0]-ref[0],atol=1.e-8)
                    for lo,hi in [(2,8),(2,2),(3,3),(4,8)]:
                        row = dict(code=code,key=key,source=source,name=name,lo=lo,hi=hi,
                                   change=rms(y[0]-ref[0],lo,hi))
                        for label,a in zip(('surface','core','transition'),terms,strict=True):
                            row[label] = rms(a,lo,hi)
                        for k,o in OBS.items():
                            # Midpoint residual splits quadratic cross terms equally.
                            def credit(a):
                                return prod(a,2*o-y[0]-ref[0],lo,hi)/prod(o,o)
                            total = credit(y[0]-ref[0])
                            row[k] = total
                            parts = [credit(a) for a in terms]
                            np.testing.assert_allclose(sum(parts),total,atol=1.e-10)
                            for label,v in zip(('surface','core','transition'),parts,strict=True):
                                row[k+'_'+label] = v
                        yield row


if __name__=='__main__':
    save(OUT/'stress.csv',list(responses()))
