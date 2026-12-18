"""Kinematic end members above the free mantle. All distances in km and time in Myr."""
from pathlib import Path
import sys
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'precheck-p249-drivers'))
from run249 import (R, OUT as BEFORE, Events, data, nearest, select, PAIRS, Thermal, Exchange,
                    velocity, transport, endpoint, coordinate, read, save, folder as old)
from flow245 import DIP
from scripts.historical_start import reconstruction

OUT = BEFORE.parent/'earth-paths-250'
OUT.mkdir(exist_ok=True)
KM = R/1000
BEND = np.radians(32.)
HISTORIES = ('local','continuity','repaired')
MODES = ('original','bend','moving','both','flat')
AXIS = KM*np.array([np.sin(np.radians(65)),np.cos(np.radians(65)),0])


def load(name):
    if name=='repaired':
        with np.load(BEFORE/'repaired.npz') as f:
            return dict(f)
    return data(name)


def folder(name,mode,n=48,degree=8):
    return OUT/f'{name}-{mode}-{n}-{degree}'


def spin(x,axis,angle):
    a = np.asarray(angle)[...,None]
    c = np.cos(a)
    return c*x+np.sin(a)*np.cross(axis,x)+(1.-c)*(x*axis).sum(-1,keepdims=True)*axis


def rotations(extra=(),dest=OUT/'stages.npz'):
    # Integrate stages in time order. A missing stage contributes no motion.
    ids = np.unique(np.concatenate([load(s)['host'] for s in HISTORIES]+[np.asarray(extra)])).astype(int)
    model,_ = reconstruction()
    shape = 251,len(ids)
    frame = np.broadcast_to(np.eye(3),(*shape,3,3)).copy()
    axis = np.zeros((*shape,3))
    angle = np.zeros(shape)
    missing = np.zeros(shape,bool)
    for t in range(250,0,-1):
        for i,k in enumerate(ids):
            rot = model.get_rotation(float(t-1),int(k),float(t),use_identity_for_missing_plate_ids=False)
            if rot is None:
                missing[t,i] = True
                continue
            pole,angle[t,i] = rot.get_euler_pole_and_angle()
            axis[t,i] = pole.to_xyz()
        frame[t-1] = spin(frame[t].transpose(0,2,1),axis[t,:,None,:],angle[t,:,None]).transpose(0,2,1)
    np.testing.assert_allclose(frame@frame.swapaxes(-1,-2)-np.eye(3),0.,atol=1.e-12)
    np.savez(dest,ids=ids,frame=frame,axis=axis,angle=angle,missing=missing)


def geometry(d):
    # Retain pass 249's two original groups and add the newly resolved segment.
    ref = data('earth')
    target = {}
    t = d['burial']
    for pair,label in zip(PAIRS,('Farallon','Izanagi')):
        _,dist = nearest(d,ref,t,select(ref,pair))
        target[label] = select(d,pair)&(dist<=150)&(t>=100)&(t<125)
    with np.load(BEFORE/'supplement.npz') as a:
        geom = dict(pos=a['xyz'],burial=a['t'])
        _,km = nearest(d,geom,t,a['conv_mm_yr']>0)
    under = km<=150
    target['Laramide'] = under&(t>=50)&(t<100)
    return under,target


class Path(Events):
    def __init__(self,name,mode,d,under,*,stages=OUT/'stages.npz'):
        super().__init__(name,d)
        assert mode in MODES
        self.mode = mode
        self.moving = mode in ('moving','both','flat')
        self.dip = BEND if mode in ('bend','both','flat') else DIP
        self.extra = under*(1000.-125./np.tan(self.dip)) if mode=='flat' else np.zeros(len(under))
        self.v = d['speed']*1.e3
        self.length = 125./np.sin(self.dip)+self.extra+535./np.sin(DIP)
        if self.dip!=DIP:
            self.when = d['burial']-self.length/self.v
            self.enter = np.minimum(self.when,self.confirm-1)
        self.birth = d['burial'].astype(int)
        np.testing.assert_array_equal(self.birth,d['burial'])
        self.missing = np.zeros(len(self.v),bool)
        if self.moving:
            with np.load(stages) as f:
                self.frame,self.axis,self.angle = f['frame'],f['axis'],f['angle']
                self.pid = np.searchsorted(f['ids'],d['host'])
                np.testing.assert_array_equal(f['ids'][self.pid],d['host'])
                failed = f['missing'][::-1].cumsum(0)[::-1]
            end = np.floor(self.when.clip(min=0)).astype(int)
            self.missing = self.gaps(failed,end)
        # No future rotation is needed for a parcel that has yet to arrive.
        self.cross = d['cross'].copy()
        now = self.when>=0
        if mode!='original':
            self.cross[now] = self.position(now,self.length[now],self.when[now])[0]
        np.testing.assert_allclose(np.linalg.norm(self.cross,axis=1),1.,atol=1.e-10,rtol=0.)

    def gaps(self,failed,end):
        counts = np.vstack([failed,np.zeros_like(failed[:1])])
        return counts[end+1,self.pid]>counts[self.birth+1,self.pid]

    def move(self,x,j,t):
        high = np.ceil(t).astype(int)
        k = self.pid[j]
        start = self.frame[self.birth[j],k]
        a = np.einsum('nji,nj->ni',start,x)
        b = np.einsum('nij,nj->ni',self.frame[high,k],a)
        return spin(b,self.axis[high,k],self.angle[high,k]*(high-t))

    def position(self,j,length,t):
        first = 125./np.sin(self.dip)
        shallow = np.minimum(length,first)
        level = np.clip(length-first,0.,self.extra[j])
        deep = np.maximum(length-first-self.extra[j],0.)
        z = shallow*np.sin(self.dip)+deep*np.sin(DIP)
        s = shallow*np.cos(self.dip)+level+deep*np.cos(DIP)
        a = (s/KM)[:,None]
        p = np.cos(a)*self.d['pos'][j]+np.sin(a)*self.d['direction'][j]
        return (self.move(p,j,t) if self.moving else p),z

    def upper(self,t):
        if self.mode=='original':
            return super().upper(t)
        j = (self.confirm>t)&(self.when<t)
        p,z = self.position(j,self.v[j]*(self.birth[j]-t),t)
        ok = z>=300
        return p[ok],((z[ok]-300)//50).astype(int),self.d['mass'][j][ok]


if __name__=='__main__':
    rotations()
