"""Separate changes to the physical loss list from changes in trench matching.

Use nominal area in this diagnostic across all arms. The two different
accounting conventions must not change the attribution of missing sites.
"""
import numpy as np
from run238 import OUT,PREV
from compare237 import CONTACT,read,save,CubeSphere
from compare235 import regions


def records(g,path):
    series = []
    for r in read(path/'replay-42.jsonl'):
        t = r['age']
        if not 8<=t<=32:
            continue
        with np.load(path/f'loss-{t:03}.npz') as f:
            mask = regions(g.xyz[f['removed_node']])['Andes']
            over = f['removed_over']
            down = f['removed_down']
            for src in (5,59):
                j = mask&(over==42)&(down==src)
                for i in np.flatnonzero(j):
                    key = (src,int(f['removed_site'][i]),float(f['removed_born'][i]))
                    series.append((key,t,bool(f['removed_match'][i]),g.area[key[1]]/1.e6))
    return series


def main():
    g = CubeSphere(217)
    arms = {'direction':records(g,CONTACT/'late'),
            'advected':records(g,PREV/'advected-unique-42'),
            'footprint':records(g,OUT/'footprint-unique-42')}
    counts,overlap = [],[]
    for name,rows in arms.items():
        for src in (5,59):
            for early in (True,False):
                v = [(match,w) for (grid,_,_),t,match,w in rows if grid==src and (t>=23)==early]
                a = sum(w for _,w in v)
                m = sum(w for ok,w in v if ok)
                counts.append(dict(run=name,grid=src,window='32-23' if early else '22-8',sites=len(v),
                                   lost_km2=a,matched_km2=m,unmatched_km2=a-m))
    # Identical address and formation date is a consistency check only.
    # Exclude ambiguous duplicates and count both missing and new matches.
    for name in ('advected','footprint'):
        for left,right in [('direction',name),(name,'direction')]:
            other = {}
            for key,t,ok,w in arms[right]:
                other.setdefault(key,[]).append((t,ok))
            for src in (5,59):
                sums = dict(absent=0.,ambiguous=0.,still_matched=0.,now_unmatched=0.)
                for key,t,ok,w in arms[left]:
                    if key[0]!=src or not ok or t>=23:
                        continue
                    hits = other.get(key,[])
                    if len(hits)!=1:
                        sums['ambiguous' if hits else 'absent'] += w
                    else:
                        sums['still_matched' if hits[0][1] else 'now_unmatched'] += w
                overlap.append(dict(original=left,compared=right,grid=src,**sums))
    save(OUT/'pairs.csv',counts)
    save(OUT/'overlap.csv',overlap)


if __name__=='__main__':
    main()
