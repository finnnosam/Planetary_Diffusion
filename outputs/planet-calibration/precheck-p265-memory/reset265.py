"""Counterfactual initial geometry. No change to the thermal inventory."""
from history265 import OUT,CODES,file,supply,run,np,sys
from pulse264 import R,CUT
from wall262 import LIMIT

ARMS = ('angles','radius','both','repeat')


def store(code,arm):
    return OUT/arm/file(code,500).name


def simulate(code,arm):
    assert code in CODES and arm in ARMS
    dest = store(code,arm).parent
    dest.mkdir(exist_ok=True)
    rng = np.random.default_rng(266 if arm=='repeat' else 265)
    d = supply(code,500)
    peak = np.zeros(len(d['mass']))
    with np.load(file(code,500)) as f:
        control = f['x'][50]

    def reset(g,age,x,r,ids,live,hp,hz,hm):
        if age<250:
            peak[ids] = np.maximum(peak[ids],r.z)
        if age!=250:
            return
        np.testing.assert_array_equal(x,control)
        use = r.released
        assert (d['burial'][ids]>=250).all() and (r.z[use]>=CUT).all()
        m = r.mass*live
        p = rng.normal(size=(use.sum(),3))
        p /= np.linalg.norm(p,axis=1)[:,None]
        z = R-np.cbrt(rng.uniform((R-LIMIT)**3,(R-CUT)**3,len(p)))
        if arm!='radius':
            # Released particles never use their incident tangent again.
            r.pos[use] = p
        if arm!='angles':
            r.z[use] = z
        np.testing.assert_array_equal(m,r.mass*live)
        peak[ids] = r.z
        x[:] = g.loads(np.concatenate((r.pos,hp)),np.r_[r.z,hz],np.r_[m,-hm])
        np.savez(dest/(code+'-initial.npz'),ids=ids[use],m=m[use],p=r.pos[use],z=r.z[use])
    run(code,'limited',start_age=500,events=d,folder=dest,snapshot=reset)
    np.save(dest/(code+'-peak5.npy'),peak)


if __name__=='__main__':
    simulate(*sys.argv[1:])
