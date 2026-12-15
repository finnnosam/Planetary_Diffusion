"""Reproduce and follow the 50 Ma column that failed the material test."""
import csv
import json
import numpy as np

from scripts.earth_event_atlas import save,coords
from scripts.earth_windows import OUT,ROOT,digest,water,forced
from scripts.earth_window_read import instrument,Regions
from retire import Trial,plates
from spike_start import check

SRC=OUT/'infer-fade-1'
DIR=OUT/'follow-50'


def see(s,focus):
    n=s.g.size
    pid,site=divmod(focus,n)
    old=s.moved.get(focus,focus)
    p0,j0=divmod(old,n)
    p=next((q for q in s.plates if q.id==pid),None)
    have=p and p.mask[site]
    entered=(pid in s.assembled and s.assembled[pid][0][site])
    old0=(p0 in s.previous and s.previous[p0][0][j0])
    i=np.array([],int)
    w=np.array([])
    if pid in s.ids:
        ws,cs,wt=s._tent[s.ids.index(pid)]
        coeff=np.sum(wt*(cs==site),axis=1)
        i=ws[coeff>0]
        w=coeff[coeff>0]
    j=i[np.argmax(s.z_last[i])] if len(i) else -1
    pre=s.assembled[pid][1][site] if entered else 0.
    own=s._forward_nodes(p)[site] if have else -1
    paid=s.curr_credit[pid][site] if entered else 0.
    value=p.thick[site] if have else 0.
    return dict(age=int(-s.t),arm=s.method,plate=pid,site=site,old=p0,previous=j0,
        was=s.previous[p0][1][j0] if old0 else np.nan,raw=pre,credit=paid,other=value-pre-paid,
        final=value,mask=int(bool(have)),under=p.under[site] if have else -1,world=own,
        owner=s.owner[own] if have else -1,lon=s.x[own] if have else np.nan,lat=s.y[own] if have else np.nan,
        count=len(i),fraction=w.max(initial=0.),node=j,
        read=s.initial[j] if len(i) else np.nan,before=s.z_last[j] if len(i) else np.nan,
        after=s._surface[1][j] if len(i) else np.nan,
        cut=s.diagnostic['cut'][j] if len(i) else np.nan,
        mincut=s.diagnostic['cut'][i].min(initial=0.),maxcut=s.diagnostic['cut'][i].max(initial=0.),
        global_pre=s.z_last.max(),global_post=s._surface[1].max())


def track(method,focus=None):
    path=SRC/'spike'
    expected=json.loads((path/'hashes.json').read_text())
    original=list(map(json.loads,(SRC/'log.jsonl').read_text().splitlines()))
    with (OUT/f'retire-infer-fade-1-50-{method}/budget.csv').open() as f:
        prior={-int(float(v['t'])):v for v in csv.DictReader(f)}
    s,h=forced.resume(ROOT,55,path)
    assert digest(s.state())==expected['55']
    reg=Regions(s.g)
    s.method=method
    s.test=50
    s.test_ages=[]
    s.prev_credit={}
    s.x,s.y=coords(s.g.xyz)
    s.vacancies,s.remaps,s.origins,s.incoming=[],[],[],[]
    live=None
    results=[]
    for t in range(54,-1,-1):
        s.previous=plates(s)
        instrument(s,Trial)
        h,info=forced.drive(s,h,ROOT/'stages',t+1)
        st=s.state()
        water(s)
        if method=='control' or t>50:
            check(s,st,info,original[250-t],reg,SRC)
            if str(t) in expected:
                assert digest(st)==expected[str(t)]
        if t in prior:
            for key,u in [('prepeak',s.z_last.max()),('peak',float(st['elevation_m'].max())),
                          ('maxcolumn',max(x.thick[x.mask].max(initial=0.) for x in s.plates))]:
                assert float(prior[t][key])==float(str(u)),(t,key,prior[t][key],u)
        if t==50:
            if focus is None:
                pick=max(s.plates,key=lambda q:q.thick[q.mask].max(initial=0.))
                focus=pick.id*s.g.size+np.argmax(pick.thick*pick.mask)
            live=focus
            a,b=divmod(focus,s.g.size)
            print(method,'selected',a,b,flush=True)
            inputs=[v for v in s.incoming if v['plate']==a and v['site']==b]
            if inputs:
                save(DIR/(method+'-incoming.csv'),inputs)
            projections=[v for v in s.vacancies if v['new']==a and v['dst']==b]
            if projections:
                save(DIR/(method+'-project.csv'),projections)
        elif live is not None:
            cells={v:k for k,v in s.moved.items()}
            live=cells.get(live,live)
        s.prev_credit=s.curr_credit
        if t>50:
            continue
        if live is not None:
            hit=see(s,live)
            if not hit['mask']:
                live=None
        else:
            hit=see(s,-1)
        results.append(hit)
        save(DIR/(method+'.csv'),results)
        print(method,t,hit['site'],*(round(float(hit[k]),2) for k in ('raw','credit','other','final','before','after')),flush=True)
        if t<=40 and (live is None or hit['final']<=s.p['eclogite_thick_m']):
            break
    return focus


if __name__=='__main__':
    DIR.mkdir(exist_ok=True)
    key=track('both')
    track('control',key)
