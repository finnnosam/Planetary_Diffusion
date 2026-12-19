"""Measurement uncertainty and signed thermal estimates from the two seismic models."""
import numpy as np
from audit259 import (OUT,DATA,base,L,MODELS,observed,save,evaluate,thermal,
                      R,mf,RHO,sites)
from phase259 import cap


def main():
    g = base.Thermal(48,1,L)
    xyz,depth = sites()
    sigma = np.loadtxt(DATA/'Wang660/MTZ_TOPO.dat')[:,5]
    good = sigma<=np.median(sigma)
    masks = {'all':np.ones(len(depth),bool),'precise':good}
    records = []
    def compare(name,v):
        for mask,m in masks.items():
            records.append(dict(name=name,mask=mask,n=m.sum(),measured=depth[m].std(),spread=v[m].std(),
                                rms_error=np.std(v[m]-depth[m]),correlation=np.corrcoef(v[m],depth[m])[0,1]))
    print('uncertainty median',np.median(sigma),'independent error adjustment',
          np.sqrt(depth.var()-(1-1/len(sigma))*np.mean(sigma**2)))
    with np.load(OUT/'responses.npz') as f:
        for name in f.files:
            compare(name,cap(f[name][0,2],xyz))
    lon,theta = np.meshgrid(np.arange(2*g.n)*g.delta,(np.arange(g.n)+.5)*g.delta)
    points = np.stack([np.sin(theta)*np.cos(lon),np.sin(theta)*np.sin(lon),np.cos(theta)],axis=-1)
    for model in MODELS:
        z,fast,slow = observed(model)
        x = fast+slow
        # Undo each layer's mass integration before averaging the overlap.
        edges = np.r_[300., (z[1:]+z[:-1])/2, 2891.]
        overlap = (np.minimum(685.,edges[1:])-np.maximum(635.,edges[:-1])).clip(min=0)
        np.testing.assert_equal(overlap.sum(),50.)
        density = (overlap/50./np.diff(edges)/1000)@x
        temp = mf.synthesis(density/(RHO*mf.ALPHA_UM[-1][1]),31,
                            points.reshape(-1,3)).reshape(theta.shape)
        outside = (temp < -200.) | (temp >= 550.)
        print(model,temp.min(),temp.max(),(g.area*outside).sum()/(4*np.pi))
        for sign,t in [('cold',temp.clip(min=0)),('signed',temp)]:
            for mode,linear in [('curve',False),('linear',True)]:
                sheet = thermal(g,t,linear)
                y,_ = evaluate(R-z*1000,x[None],sheet[None],'T',None)
                name = f'{model}-{sign}-{mode}'
                compare(name,cap(y[0,2],xyz))
    save(OUT/'bracket.csv',records)


if __name__=='__main__':
    main()
