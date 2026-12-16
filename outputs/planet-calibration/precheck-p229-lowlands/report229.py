"""Self-contained browser for the material paths, with maps in today's coordinates."""
import csv
import json
from pathlib import Path
import numpy as np
from sites229 import OUT,HISTORY,inputs
from scan229 import reference
from scripts.earth_event_atlas import BOXES


def main():
    a,tracks,masks = inputs()
    earth = reference(a)
    with (OUT/'selected.csv').open() as f:
        picks = list(csv.DictReader(f))
    with np.load(HISTORY/'maps/000.npz') as f:
        maps = f['z'][0].reshape(3,180,360)
    data = {}
    full = np.logical_and.reduce([v['key'][250]>=0 for v in tracks.values()])
    for name,k in masks.items():
        left,right,bottom,top = BOXES.get(name,(-105,-80,29,55))
        left,right,bottom,top = left-4,right+4,bottom-3,top+3
        cells = a['cells'][k]
        ix = (cells//360-90+top)*(right-left)+(cells%360-180-left)
        assert ix.min()>=0 and ix.max()<(top-bottom)*(right-left)
        m = maps[:,90-top:90-bottom,left+180:right+180].reshape(3,-1)
        data[name] = dict(w=a['area'][k].tolist(),ix=ix.tolist(),fixed=full[k].tolist(),
                          width=right-left,height=top-bottom,maps=m.round().astype(int).tolist(),
                          bounds=[left,top],picks={r['kind']:[int(r['older']),int(r['younger'])]
                            for r in picks if r['region']==name and r['arm']=='lagged'})
    tr = {arm:dict(sea=v['sea'].tolist(),
                   h=np.where(np.isfinite(v['ground']),v['ground']*10,-999999).round().astype(int).tolist())
          for arm,v in tracks.items()}
    for name,k in masks.items():
        data[name]['ids'] = np.flatnonzero(k).tolist()
        data[name]['ref'] = round(float(np.average(earth[0,0,k],weights=a['area'][k])))
    template = Path(__file__).with_name('viewer.html').read_text(encoding='utf-8')
    text = json.dumps(dict(regions=data,tracks=tr),allow_nan=False,separators=(',',':'))
    (OUT/'index.html').write_text(template.replace('__DATA__',text),encoding='utf-8')


if __name__=='__main__':
    main()
