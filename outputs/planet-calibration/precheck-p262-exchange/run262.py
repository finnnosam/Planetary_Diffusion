"""Prescribed histories. Retain separate rock labels and thermal markers."""
import time
from wall262 import (sys,OUT,Grid,data,save,np,R,mf,CUT,LIMIT,wall_volume,
                     inject,diffuse,UNIT,WALL,KAPPA)


def run(code,mode,seed='262',n='9',sub='1',count='2048',law='open',*,trace=None,
        start_age=250,events=None,solver=None,folder=None,snapshot=None,
        power_tw=15.,initial_heat=None,on_release=None,advance=None):
    assert mode in ('closed','sink','flux','fixed','limited','uniform')
    key = '-'.join((code,mode,seed,n,sub,count,law))
    n,sub,count = map(int,(n,sub,count))
    dt = 1./sub
    cold,hot,wall = [np.random.default_rng(q) for q in np.random.SeedSequence(int(seed)).spawn(3)]
    g = Grid(n,law) if solver is None else solver
    d = data(code) if events is None else events
    dest = OUT if folder is None else folder
    when = d.get('confirmation',d['burial'])
    r = mf.SlabRecord()
    r.released = np.empty(0,bool)
    ids = np.empty(0,int)
    live = np.empty(0)
    maximum = np.empty(0)
    hp,hz,hm = np.empty((0,3)),np.empty(0),np.empty(0)
    if initial_heat is not None:
        hp,hz,hm = initial_heat
        assert hp.shape==(len(hm),3) and hz.shape==hm.shape and (hm>=0.).all()
        assert ((hz>=CUT)&(hz<LIMIT)).all()
    inherited = hm.sum()
    export = geoloss = absorbed = discharged = 0.
    log,series = [],[]
    volume = wall_volume(dt)*WALL
    start = time.monotonic()

    def field():
        return g.loads(np.concatenate((r.pos,hp)),np.r_[r.z,hz],np.r_[r.mass*live,-hm])

    for k in range(start_age*sub):
        age = start_age-(k+1)*dt
        yrs = r._descend(dt,R,-age,~r.released)
        if on_release is not None:
            new = ~r.released & (r.z>=660.e3)
            on_release(age,dt,ids[new],r.pos[new])
        r.released |= r.z>=660.e3
        left = np.where(r.released,yrs*1.e-6,0.)
        # A delayed confirmation can include time after release. Advect
        # all existing hot markers for exactly one global step.
        first = True
        contacts = np.zeros(len(ids),bool)
        reclaim = 0.
        while (left>1.e-12).any() or (first and len(hz)):
            take = np.flatnonzero(left>1.e-12)
            h = len(hz) if first else 0
            step = np.r_[np.minimum(left[take],dt),np.full(h,dt)]
            x = field()
            size = len(take)
            pos = np.concatenate((r.pos[take],hp[:h]))
            depth = np.r_[r.z[take],hz[:h]]
            if advance is None:
                p,z = g.advect(x,pos,depth,step)
            else:
                def reload(a,b):
                    # Move only the active batch. Retain attached slabs and
                    # any inactive thermal markers in the mid-step load.
                    xyz = np.concatenate((r.pos,hp))
                    dep = np.r_[r.z,hz]
                    xyz[take],dep[take] = a[:size],b[:size]
                    xyz[len(ids):len(ids)+h],dep[len(ids):len(ids)+h] = a[size:],b[size:]
                    return g.loads(xyz,dep,np.r_[r.mass*live,-hm])
                p,z = advance(g,x,pos,depth,step,reload)
            if trace is not None:
                trace.track(g,x,r,ids,live,hp,hz,hm,take,step[:size],p[:size],age)
            maximum[take] = np.maximum(maximum[take],z[:size])
            if mode!='closed':
                p[:size],z[:size],hit = diffuse(cold,p[:size],z[:size],step[:size])
                if mode!='uniform':
                    contacts[take[hit]] = True
                maximum[take] = np.maximum(maximum[take],z[:size])
                maximum[take[hit]] = LIMIT
            if trace is not None:
                trace.diffusion(p[:size])
            r.pos[take],r.z[take] = p[:size],z[:size]
            if h:
                hp,hz,hit = diffuse(hot,p[size:],z[size:],step[size:])
                if mode=='uniform':
                    hit[:] = False
                reclaim += hm[hit].sum()
                export -= hm[(hz<CUT)&~hit].sum()
                keep = (hz>=CUT)&~hit
                hp,hz,hm = hp[keep],hz[keep],hm[keep]
            left[take] -= step[:size]
            gone = r.released & (r.z<CUT)
            if gone.any():
                geoloss += r.mass[gone].sum()
                assert not np.any(gone&contacts)
                export += (r.mass[gone]*live[gone]).sum()
                contacts = contacts[~gone]
                keep = ~gone
                r._take(keep)
                ids,live,maximum,left = ids[keep],live[keep],maximum[keep],left[keep]
            first = False
        # Dirichlet boundary. Net heat = erased cold + emitted warm - recaptured warm.
        demand = (r.mass[contacts]*live[contacts]).sum()
        budget = power_tw*UNIT*dt+reclaim
        lose = min(demand,budget) if mode=='limited' else demand
        if demand:
            live[contacts] *= 1.-lose/demand
        emit = {'closed':0.,'sink':0.,'fixed':volume}.get(mode,budget-lose)
        if emit:
            p,z = inject(wall,count,dt)
            if mode=='uniform':
                # Heat entering at a uniform time spreads over the remaining
                # time with a reflecting half-space kernel.
                z = LIMIT-abs(wall.normal(size=count))*np.sqrt(2*KAPPA*dt*wall.random(count))
            hp = np.concatenate((hp,p))
            hz = np.r_[hz,z]
            hm = np.r_[hm,np.full(count,emit/count)]
        q = lose+emit-reclaim
        absorbed += lose
        discharged += emit-reclaim
        if (k+1)%sub==0:
            ii = np.flatnonzero(when==round(age))
            r.deposit(d['pos'][ii],d['direction'][ii],d['mass'][ii],d['speed'][ii],-d['burial'][ii])
            ids = np.r_[ids,ii]
            live = np.r_[live,np.ones(len(ii),bool)]
            maximum = np.r_[maximum,np.zeros(len(ii))]
        retained = (r.mass*live).sum()-hm.sum()
        err = abs(retained+export+absorbed+discharged+inherited-r.deposited_kg)
        error = max(err,abs(r.total_mass()+geoloss-r.deposited_kg))/max(UNIT,inherited,r.deposited_kg)
        assert error<1.e-10
        gap = LIMIT-max(r.z.max(initial=0.),hz.max(initial=0.))
        assert gap>=0 and np.isfinite(retained)
        log.append(dict(age=age,tw=q/(dt*UNIT),cold_tw=lose/(dt*UNIT),warm_tw=(emit-reclaim)/(dt*UNIT),
                        wall_K=1500*emit/volume,source=r.deposited_kg,thermal=retained,export=export,
                        rock_exit=geoloss,cold_loss=absorbed,net_hot=discharged,error=error,gap=gap))
        if (k+1)%(5*sub)==0:
            series.append(field())
            if snapshot is not None:
                snapshot(g,age,series[-1],r,ids,live,hp,hz,hm)
        if (k+1)%(50*sub)==0:
            print(key,age,len(ids),len(hz),round(q/(dt*UNIT),2),round(time.monotonic()-start,1),flush=True)
    np.testing.assert_array_equal(r.mass,d['mass'][ids])
    np.testing.assert_allclose(r.deposited_kg,d['mass'].sum(),rtol=1.e-11)
    if trace is not None:
        trace.finish(ids,r.pos,r.z,live,series[::-1])
        return
    save(dest/(key+'.csv'),log)
    np.savez(dest/(key+'.npz'),x=np.stack(series[::-1]),pos=r.pos,z=r.z,ids=ids,live=live,
             maximum=maximum,hp=hp,hz=hz,hm=hm,radii=g.r)


if __name__=='__main__':
    run(*sys.argv[1:])
