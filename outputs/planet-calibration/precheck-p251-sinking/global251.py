"""Use the additional archive only in explicitly labelled sensitivity runs."""
import sys
import numpy as np
from run251 import OUT, Path, history, run, save, select, PAIRS, read
from path250 import rotations, geometry
from supply251 import archive
from compare234 import P, mf, annotate

STAGES = OUT/'global_stages.npz'


def extra():
    ref = archive()
    with np.load(OUT/'inferred.npz') as a:
        j = a['index']
        assert len(np.unique(j))==len(j) and not np.isfinite(ref['age'][j]).any()
        assert (ref['speed'][j]>0).all()
        area = ref['area'][j]*1.e6
        mass = area*mf.thermal_mass_excess(a['age'],P['rho_mantle'],P['rho_water'])
        d = annotate(dict(burial=ref['burial'][j],age=a['age'],mass=mass,speed=ref['speed'][j]/1000,
                          pos=ref['pos'][j],direction=ref['direction'][j],area=area,
                          donor=ref['donor'][j],host=ref['host'][j]))
    d['confirmation'] = d['burial']
    return d


def qualified(d):
    checks = read(OUT/'age_checks.csv')
    passed = []
    for label in ('held','edge'):
        passed.append({int(a['test'][1:]) for a in checks if a['group']==label and a['test'].startswith('p')
                       and int(a['n']) and float(a['mae'])<10 and abs(float(a['bias']))<5})
    return np.isin(d['donor'],list(passed[0]&passed[1]))


def prepare():
    d = extra()
    rotations(d['host'],STAGES)
    e = Path('global','both',d,np.zeros(len(d['mass']),bool),stages=STAGES)
    inside = geometry(d)[1]['Laramide']
    rows = []
    for label,j in [('all',~e.missing),('missing',e.missing),('corridor',inside&~e.missing),
                    ('qualified',qualified(d)&~e.missing),
                    ('older',select(d,PAIRS[0])&(d['burial']>=100)&(d['burial']<125))]:
        rows.append(dict(label=label,n=j.sum(),area=d['area'][j].sum()/1.e6,kg=d['mass'][j].sum()))
    print(rows)
    save(OUT/'global_inputs.csv',rows)


def experiment(test,degree):
    d,tag,target = history('EEE')
    a = extra()
    e = Path('global','both',a,np.zeros(len(a['mass']),bool),stages=STAGES)
    inside = geometry(a)[1]['Laramide']
    valid = ~e.missing
    if test=='outside':
        valid &= ~inside
    elif test=='qualified':
        valid &= qualified(a)
    elif test!='whole':
        raise ValueError(test)
    # The monitored population is unchanged even when the extra corridor
    # loads are present, so its motion remains comparable.
    d = {k:np.concatenate((v,a[k][valid])) for k,v in d.items()}
    tag = np.r_[tag,inside[valid].astype(int)*3]
    target = np.r_[target,np.zeros(valid.sum(),bool)]
    run(test,degree=degree,inputs=(d,tag,target),stages=STAGES)


if __name__=='__main__':
    if len(sys.argv)==1:
        prepare()
    else:
        experiment(sys.argv[1],int(sys.argv[2]) if len(sys.argv)>2 else 8)
