"""Matched Earth histories with old trajectories and signed heat loads."""
from area267 import sys,OUT,LAST,CODES,supply,run,Grid,np,CUT
from stream267 import Stream

CASES = ('control','stream','paired','midpoint','volume','both','smooth','exchange')


def simulate(code,case):
    assert case in CASES and code in CODES
    d = supply(code,500)
    place = OUT/case
    place.mkdir(exist_ok=True)
    if case=='control':
        g = Grid()
    elif case in ('smooth','exchange'):
        from smooth267 import Smooth,SmoothExchange
        g = Smooth() if case=='smooth' else SmoothExchange(code,d)
    elif case in ('volume','both'):
        from volume267 import Exchange
        g = Exchange(code,d,midpoint=case=='both')
    else:
        g = Stream(paired=case!='stream',midpoint=case=='midpoint')
    old = d['burial']>=250
    positions = np.full((len(old),),-1,int)
    positions[old] = np.arange(old.sum())
    path = np.lib.format.open_memmap(place/(code+'-traces.npy'),mode='w+',dtype='f4',
                                    shape=(50,int(old.sum()),5))
    heat = []
    def sample(g,age,x,r,ids,live,hp,hz,hm):
        if age%10:
            return
        i = int(age//10)
        take = old[ids]&r.released
        idx = positions[ids[take]]
        path[i] = np.nan
        path[i,idx,:3] = r.pos[take]
        path[i,idx,3] = r.z[take]
        path[i,idx,4] = live[take]
        heat.append(g.loads(hp,hz,-hm))
    run(code,'limited',start_age=500,events=d,solver=g,folder=place,snapshot=sample,
        on_release=getattr(g,'release',None))
    path.flush()
    name = code+'-limited-262-9-1-2048-open.npz'
    if case=='control':
        with np.load(LAST/case/name) as a,np.load(place/name) as b:
            for k in a.files:
                np.testing.assert_array_equal(a[k],b[k])
    if hasattr(g,'finish'):
        g.finish(place,code)
    np.save(place/(code+'-heat.npy'),np.stack(heat[::-1]))


if __name__=='__main__':
    simulate(*sys.argv[1:])
