"""Audit the actual particle steps including changes of layer and return from the basal region."""
from run261 import run,OUT,sys,np,mf,save,data,FACTORS
from unittest.mock import patch
from planet_tectonics.slab_transport import Interior,YEAR

CUT = 300.e3
J = YEAR*1.e6*1.e12   # one TW Myr


def factor(z):
    i = np.floor((z-CUT)/mf.LAYER_M).astype(int)
    return np.where(z>=CUT,FACTORS[i.clip(0,len(FACTORS)-1)],0.)


def potential(r):
    return (r.mass*factor(r.z))@(mf.Z_EXIT_M-r.z)*mf.G/J


def audit(code,law):
    # The unmerged record retains exact source ids. Reproduce its endpoint
    # before assigning individual destinations to past depth ranges.
    key = f'{code}unmerged-{law}-stokes-1'
    with np.load(OUT/(key+'.npz')) as f:
        expected = f['x'][0]
    advance = mf.MantleFlow.advance_record
    descend = mf.SlabRecord._descend
    deposit = mf.SlabRecord.deposit
    velocity = Interior.velocity
    leave = mf.SlabRecord._exit
    history = []
    maximum = np.empty(0)
    basal = np.empty(0)
    r = None

    def deposit_markers(rec,*args):
        nonlocal maximum,basal
        old = rec.size
        deposit(rec,*args)
        maximum = np.r_[maximum,np.zeros(rec.size-old)]
        basal = np.r_[basal,np.zeros(rec.size-old)]

    def pre(rec,*args):
        nonlocal remaining
        remaining = descend(rec,*args)
        row = history[-1]
        row['source'] = potential(rec)-row['start']
        return remaining

    def pair(op,c,p,z,cut):
        u,v = velocity(op,c,p,z,cut)
        idx = np.flatnonzero(r.released & (remaining>0.))
        np.testing.assert_array_equal(r.z[idx],z)
        dt = np.minimum(remaining[idx],1.e6)
        remaining[idx] -= dt
        z1 = z-u*dt
        maximum[idx] = np.maximum(maximum[idx],z1)
        basal[idx] += (z>=2500.e3)*dt/1.e6
        m = r.mass[idx]*mf.G/J
        row = history[-1]
        row['work'] += (m*factor(z))@(-u*dt)
        row['thermal'] += (m*(factor(z1)-factor(z)))@(mf.Z_EXIT_M-z1)
        row['max_arc'] = max(row['max_arc'],np.max(np.linalg.norm(v,axis=1)*dt/(op.k.a-z)))
        return u,v

    def exit_step(rec,out):
        nonlocal remaining,maximum,basal
        if out.any():
            history[-1]['export'] += (rec.mass[out]*factor(rec.z[out]))@(mf.Z_EXIT_M-rec.z[out])*mf.G/J
            maximum,basal,remaining = maximum[~out],basal[~out],remaining[~out]
            leave(rec,out)

    remaining = None
    def step(flow,dt,*,arrival):
        nonlocal r
        r = flow.record
        row = dict(age=-arrival,start=potential(r),source=0.,thermal=0.,export=0.,work=0.,max_arc=0.)
        history.append(row)
        advance(flow,dt,arrival=arrival)
        row['finish'] = potential(r)
        row['error'] = abs(row['finish']-row['start']-row['source']-row['thermal']+row['export']+row['work'])
        assert row['error']<1.e-8,row

    with patch.object(mf.MantleFlow,'advance_record',step),patch.object(mf.SlabRecord,'_descend',pre),\
         patch.object(mf.SlabRecord,'deposit',deposit_markers),patch.object(mf.SlabRecord,'_exit',exit_step),\
         patch.object(Interior,'velocity',pair):
        run(code,law,'stokes',1,'unmerged')
    with np.load(OUT/(key+'.npz')) as f:
        np.testing.assert_array_equal(f['x'][0],expected)
    save(OUT/(code+'-energy.csv'),history)
    active = np.load(OUT/(key+'.npy'))
    d = data(code)
    pair = (d['donor'][active]==902)&(d['host'][active]==101)
    z = r.z/1.e3
    lon = np.degrees(np.arctan2(r.pos[:,1],r.pos[:,0]))
    target = (z>=1700)&(z<2500)&(lon>=-60)&(lon<0)&(r.pos[:,2]>=0)&(r.pos[:,2]<.5)
    rows = []
    for name,mask in [('all',target),('farallon',target&pair),('global',(z>=1700)&(z<2500))]:
        m = r.mass[mask]
        def mean(a):
            return np.average(a[mask],weights=m)
        rows.append(dict(group=name,mass=m.sum(),basal=mean(maximum>2500.e3),time=mean(basal),depth=mean(z),
                         burial=mean(-r.born)))
    save(OUT/(code+'-returns.csv'),rows)


if __name__=='__main__':
    audit(*sys.argv[1:])
