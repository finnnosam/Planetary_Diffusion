"""Capture material, merge, erosion and deposition around the 50 Ma spike."""
import json
import sys
from unittest.mock import patch

import numpy as np

from pathway import OUT, ROOT, REF, original_return, resume, drive, verify
from planet_landscape import graph_landscape as gl
from planet_tectonics import shelf

CENTER = 56089


def observe(s):
    g = s.g
    points = np.r_[CENTER,g.nbr[CENTER]]
    near = g.xyz@g.xyz[CENTER] > np.cos(450e3/g.radius)
    trace = {}
    def record(label, **arrays):
        for name,v in arrays.items():
            trace[label+'_'+name] = v.copy()
    def local(label):
        columns = []
        for p in s.plates:
            j = np.flatnonzero(p.mask)
            w = s._forward_nodes(p)[j]
            sel = near[w]
            if sel.any():
                k = j[sel]
                columns.extend(zip(p.thick[k],p.sed[k],np.full(len(k),p.id),k,w[sel],p.cont[k],p.under[k]))
        rows = np.asarray(columns,float)
        trace[label+'_material'] = rows
        print(label,'largest local plate columns, thickness / sediment / plate / cell / map / continent / hidden')
        print(np.round(rows[rows[:,0].argmax()],1),np.round(rows[rows[:,1].argmax()],1))

    def world(label):
        record(label,thick=s.world['thick'],sed=s.world['sed'],cont=s.world['cont'],plate=s.owner)
    def wrap(name,before=None,after=None):
        old = getattr(s,name)
        def call(*args,**kwargs):
            if before:
                before(*args,**kwargs)
            result = old(*args,**kwargs)
            if after:
                after(result)
            return result
        setattr(s,name,call)

    def gathered(_):
        world('read')
        inputs = []
        for k,(ws,cs,wt) in s._tent.items():
            p = s.plates[k]
            for r in np.flatnonzero(np.isin(ws,points)):
                for j in np.unique(cs[r]):
                    inputs.append((ws[r],p.id,j,wt[r,cs[r]==j].sum(),p.thick[j],p.sed[j]))
        trace['source'] = np.asarray(inputs)
    def merge(big,small):
        print('weld',small.id,'into',big.id)
    def shares(small,k,j,free,big):
        trace['pull'] = np.bincount(j,weights=g.area[k],minlength=g.size)
        trace['premerge'] = np.array([small.thick,small.sed,small.cont,small.mask])
        trace['small_id'] = small.id
    def shared(result):
        sh,_ = result
        print('maximum shares', float(sh['thick'].max()),float(sh['sed'].max()))
        if sh['thick'].max()>100000 or sh['sed'].max()>20000:
            label = 'weld'+str(trace['small_id'])
            record(label, before=trace['premerge'],pull=trace['pull'],thick=sh['thick'],sed=sh['sed'])
    def erosion(h):
        record('before',thick=h,sed=s.world['sed'],cont=s.world['cont'],z=s.elevation(h))
    def eroded(result):
        record('erode',cut=result[0],dep=result[1],z=s.z_last+s.erode_dz)
    def spread(v):
        record('collision',arrival=v/g.area)
    def register():
        world('prior')
        record('prior',z=s._surface[1])
        local('prior')
    wrap('merge',merge,lambda _:local('welded'))
    wrap('_merge_shares',shares,shared)
    wrap('step',lambda:local('transfer'))
    wrap('_world_from',after=gathered)
    wrap('_rift',after=lambda change:record('rift',change=change))
    wrap('_subduction_thickening',lambda h:record('flow',thick=h),lambda change:record('sub',change=change))
    wrap('_erode',erosion,eroded)
    wrap('_spread_collision',spread,lambda v:record('collision',spread=v/g.area))
    wrap('_update_rasters',lambda *a,**k:world('before_return'),lambda _:local('returned'))
    return trace,register,world,points,near


@original_return()
def study(t):
    s,hosts = resume(t+1)
    rows = [json.loads(line) for line in (REF/'history.jsonl').read_text().splitlines()]
    verify(s,t+1,rows)
    trace,register,world,points,near = observe(s)
    register()
    step,fill,coast = gl.surface_step,gl.fill_and_spill,shelf.shelf_step_column
    stages = dict(kernel=0,spill=0,shelf=0)
    def accumulate(k,v):
        stages[k] += v
    def kernel(*a,**kw):
        r = step(*a,**kw)
        accumulate('kernel',r['solid'])
        return r
    def spill(z,vol,nbr,area,*a,**kw):
        r = fill(z,vol,nbr,area,*a,**kw)
        new = r[0] if isinstance(r,tuple) else r
        accumulate('spill',(new-z)*area/s.g.area)
        return r
    def shelf_flux(*a,**kw):
        r = coast(*a,**kw)
        accumulate('shelf',r[3])
        return r
    with patch.object(gl,'surface_step',kernel),patch.object(gl,'fill_and_spill',spill),patch.object(shelf,'shelf_step_column',shelf_flux):
        hosts,stats = drive(s,hosts,ROOT/'stages',t+1)
    verify(s,t,rows)
    print('verified',t,stats['retired'],stats['created'])
    world('final')
    trace.update(stages, z=s._surface[1],points=points,dyn=s.dyn)
    for label in ('prior_z','prior_thick','prior_sed','read_plate','read_thick','read_sed','flow_thick',
                  'before_thick','before_z','erode_cut','erode_dep','kernel','spill','shelf','erode_z',
                  'final_thick','final_sed','collision_spread','z'):
        v = trace.get(label)
        if isinstance(v,np.ndarray):
            print(label, np.rint(v[points]).astype(int), 'local max',round(v[near].max()))
    # Fixed end state, undo one input at a time. Scalar sea level re-solved each time.
    w = s.world
    old = s.sea_level
    s.sea_level = s.loading_sea_level
    np.testing.assert_allclose(s.elevation(),trace['z'],atol=.01,rtol=0)
    for label,h,sed in [('prior crust',np.where(near & w['cont'],trace['prior_thick'],w['thick']),w['sed']),
                        ('no deposit',w['thick'],w['sed']-np.maximum(trace['erode_dep'],0.)),
                        ('before erosion',trace['before_thick'],trace['before_sed'])]:
        z = s.elevation(h,sed)
        print(label,'center',round(z[CENTER]),'local max',round(z[near].max()))
    s.sea_level = old
    np.savez_compressed(OUT/f'spike{t}.npz',**trace)


if __name__=='__main__':
    for age in sys.argv[1:] or (50,51,49):
        study(int(age))
