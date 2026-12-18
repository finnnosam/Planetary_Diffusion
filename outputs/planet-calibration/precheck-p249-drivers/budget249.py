"""Aggregate full signed velocity contributions, retaining both independent decompositions."""
import numpy as np
from run249 import OUT, SOURCES, folder, save, read
from split249 import ORIGINS


def main():
    total,drivers = [],[]
    for name in SOURCES:
        for row in read(folder(name,'partial')/'split.csv'):
            info = dict(source=name,**{k:row[k] for k in ('pair','selection','lo')})
            prefix = 'far' if row['pair']=='Farallon' else 'iza'
            sums = dict(same=0.,rest=0.,other=0.,same_shallow=0.,shallow=0.,
                        shallow_direct=0.,deep_direct=0.,direct=0.,sheet=0.)
            for label in ORIGINS:
                for layer in ('shallow','deep'):
                    a,b = [float(row[f'{label}_{layer}_{k}']) for k in ('direct','sheet')]
                    net = a+b
                    drivers.append(dict(**info,label=label,layer=layer,direct=a,sheet=b,net=net))
                    sums['direct'] += a
                    sums['sheet'] += b
                    sums[layer+'_direct'] += a
                    if layer=='shallow':
                        sums['shallow'] += net
                        if label.startswith(prefix):
                            sums['same_shallow'] += net
                    if label.startswith(prefix):
                        sums['same' if label.endswith('age') else 'rest'] += net
                    else:
                        sums['other'] += net
            q = {k:float(row[k]) for k in ('return','diffusion','wave1','wave2','wave3_4','wave5_8')}
            for keys in [('same','rest','other'),('direct','sheet')]:
                np.testing.assert_allclose(sum(sums[k] for k in keys)+q['return']+q['diffusion'],
                                           float(row['km']),atol=.001)
            total.append(dict(**info,km=row['km'],kg=row['kg'],**sums,**q))
    save(OUT/'budget.csv',total)
    save(OUT/'drivers.csv',drivers)


if __name__=='__main__':
    main()
