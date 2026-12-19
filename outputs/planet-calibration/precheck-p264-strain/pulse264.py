"""Signed contributions to equatorward motion at 45 degrees, 2700 km depth."""
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'precheck-p263-transmission'))
from common263 import Compare,inputs,mf,save,OUT as LAST,PRIOR,path,YEAR,R,D,W,grid,read,prod,rms
from wall262 import Grid,CUT
from run262 import run
from run261 import OUT as DRIFT

OUT = LAST.parent/'earth-strain-264'
OUT.mkdir(exist_ok=True)
J = mf.alm_index(2,0,31)
FACTOR = -1.5*np.sqrt(5/(4*np.pi))*1000
BANDS = ('upper','middle','deep','base')


def events(code,older):
    d = inputs(code)
    if not older:
        return d
    fields = ('pos','direction','mass','speed')
    arrays = []
    with np.load(DRIFT/'older.npz') as f:
        for t in range(500,250,-5):
            item = {k:f[str(t)+k] for k in fields}
            assert np.all(item['mass']>=0.)
            item = {k:v[item['mass']>0] for k,v in item.items()}
            for age in range(t-1,t-6,-1):
                epoch = np.full(len(item['mass']),float(age))
                arrays.append(dict(**item,burial=epoch,confirmation=epoch,donor=-np.ones_like(epoch),
                                   host=-np.ones_like(epoch)))
    return {k:np.concatenate([d[k]]+[a[k] for a in arrays]) for k in arrays[0] if k in d}


def simulate(code,older,turn=0):
    assert turn in (0,1,2) and (older or not turn)
    dest = OUT/(f'cycle{turn}' if turn else ('older' if older else 'original'))
    dest.mkdir(exist_ok=True)
    d = events(code,older)
    c = Compare()
    response = FACTOR*YEAR*c.op.response[2,c.at,1,c.j]
    band = np.searchsorted([660.e3,1700.e3,2500.e3],c.g.z,side='right')
    pairs = 100000*d['donor'].astype(int)+d['host'].astype(int)
    names = {'iza':92600380,'pha':91900701,'phu':91900801,'far':90200101,'older':-100001}
    labels = np.full(len(pairs),len(names))
    for j,pair in enumerate(names.values()):
        labels[pairs==pair] = j
    rows = []
    def snap(g,age,x,r,ids,live,hp,hz,hm):
        if age==250 and turn:
            assert (d['burial'][ids]>=250).all()
            before = mf.spectrum(g.k.geoid(x),31)
            for a in (r.pos,r.dirn,hp):
                a[:] = np.roll(a,turn,axis=1)
            x[:] = g.loads(np.concatenate((r.pos,hp)),np.r_[r.z,hz],np.r_[r.mass*live,-hm])
            np.testing.assert_allclose(mf.spectrum(g.k.geoid(x),31),before,atol=1.e-8,rtol=1.e-6)
        def parts(p,z,m,lab):
            take = z>=CUT
            idx = g.index(z[take])
            scale = m[take]*g.factor[idx]/g.r[idx]**2*np.minimum(1.,(2891.e3-z[take])/(.5*g.width))
            w = response[idx]*scale*np.sqrt(5/(16*np.pi))*(3*p[take,2]**2-1)
            return np.bincount(4*lab[take]+band[idx],weights=w,minlength=4*(len(names)+1)).reshape(-1,4)
        cold = parts(r.pos,r.z,r.mass*live,labels[ids])
        hot = parts(hp,hz,-hm,np.zeros(len(hz),int))[0]
        total = response@x[:,J].real
        np.testing.assert_allclose(cold.sum()+hot.sum(),total,atol=1.e-7)
        row = dict(age=age,net=total,cold=cold.sum(),heat=hot.sum())
        for key,value in zip([*names,'other','hot'],[*cold,hot]):
            for tag,v in zip(BANDS,value):
                row[key+'_'+tag] = v
            row[key] = value.sum()
        rows.append(row)
    run(code,'limited',start_age=500 if older else 250,events=d,folder=dest,snapshot=snap)
    save(dest/(code+'.csv'),rows[::-1])
    if not older:
        with np.load(path(code)) as a,np.load(dest/path(code).name) as b:
            for key in a.files:
                np.testing.assert_array_equal(a[key],b[key])


if __name__=='__main__':
    simulate(sys.argv[1],len(sys.argv)>2,int(sys.argv[3]) if len(sys.argv)>3 else 0)
