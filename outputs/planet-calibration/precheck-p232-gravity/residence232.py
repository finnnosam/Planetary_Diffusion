"""Follow the same slab crossings under two vertical-speed assumptions."""
import numpy as np
from replay232 import OUT, save


def main():
    with np.load(OUT/'crossings.npz') as d:
        age,mass,speed = d['flow'].T
        above,below = float(d['above']),float(d['below'])
    assert np.all(speed>0) and np.all(mass>0) and age.min()>=0
    complete = speed >= 190/42
    rows = []
    for label,use in [('all tracked',np.ones_like(complete)),('complete',complete)]:
        def band(v):
            z = age*v
            return mass[use & (z>=40)&(z<190)].sum()
        actual,continued = band(12.),band(speed)
        rows.append(dict(group=label,crossings=int(use.sum()),tracked_kg=mass[use].sum(),
                         above_kg=above,below_kg=below,unmerged_kg=actual,continued_kg=continued,
                         at10_kg=band(10.),at25_kg=band(25.),at40_kg=band(40.),
                         ratio=actual/continued,mean_speed=np.average(speed[use],weights=mass[use]),
                         residence_speed=1/np.average(1/speed[use],weights=mass[use]),
                         earliest_Ma=age[use].max()))
    save(OUT/'residence.csv',rows)


if __name__=='__main__':
    main()
