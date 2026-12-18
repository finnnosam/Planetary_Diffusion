"""Score all endpoints, keeping transport fixed for the stress-only comparisons."""
import numpy as np
from pressure253 import OUT, Thermal, Interface, solve, save, L, DRHO, RHO
from boundary252 import finish
from compare252 import main as score
from compare251 import metrics, places, compare_depth
from flow245 import rms


def main():
    score(OUT)
    g = Thermal()
    law = Interface(g,'pressure')
    table = []
    for path in sorted(OUT.glob('*/final.npz')):
        name = path.parent.name
        code,mode,degree,parts = name.split('-')
        with np.load(path) as f:
            x,y = f['x'],f['y']
        if mode not in ('pressure','spread'):
            continue
        p = law.pressure[L]
        if mode=='spread':
            thermal = y[2]
            total = solve(law.pressure,x,thermal,31)
        else:
            total = y[2]
            thermal = total-DRHO/RHO*((p[:,:-1]*x.T).sum(1)+p[:,-1]*total)
            np.testing.assert_allclose(solve(law.pressure,x,thermal,31),total,atol=1.e-9)
        for case,s in [('pressure',total),('spread',thermal)]:
            a,h,_ = finish(g,x,s)
            d = compare_depth(s)[0]
            if mode==case:
                np.testing.assert_allclose([a,h],y[:2],atol=1.e-9)
            table.append(dict(name=name,stress=case,**metrics(a,h),**places(a),cap_km=d['cap_km'],
                              cap_corr=d['cap_corr'],difference=rms(total-thermal,1,31)/(DRHO*1000.)))
    save(OUT/'stress.csv',table)


if __name__=='__main__':
    main()
