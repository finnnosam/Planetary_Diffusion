"""Offline comparison of the release's own dates and three modern surfaces."""
from base64 import b64encode
from io import BytesIO
import json
from pathlib import Path

from PIL import Image

from audit import OUT, csv, np


def png(rgb):
    buf = BytesIO()
    Image.fromarray(np.rint(rgb).astype('uint8')).save(buf,format='PNG')
    return 'data:image/png;base64,' + b64encode(buf.getvalue()).decode()


def terrain(z):
    colors = [[10,37,65],[23,69,99],[55,126,159],[88,171,191],[115,201,133],
              [115,201,133],[213,201,133],[178,133,95],[160,105,82],[251,241,223]]
    return np.stack([np.interp(z,[-6000,-2000,-201,0,.001,200,200.001,1000,2300,5000],col)
                     for col in np.array(colors).T],axis=-1)


def main():
    with np.load(OUT/'maps.npz') as d, np.load(OUT/'fractions.npz') as masks:
        modern = [png(terrain(d[k])) for k in ['ETOPO','PALEOMAP','v0_0']]
        frames = []
        with (OUT/'levels.csv').open() as f:
            for r in csv.DictReader(f):
                t = r['age']
                z = d['v0_'+t]
                alpha = masks[t][:,:,None].clip(0,1)
                bg = np.where((z>0)[:,:,None],[75,100,107],[14,40,63])
                highlight = (1-alpha)*bg+alpha*[255,181,54]
                frames.append(dict(t=int(t),z=png(terrain(z)),peak=png(highlight),
                                   level=float(r['level_m']),area=float(r['exact_mkm2']),
                                   dry=float(r['exposed_mkm2']),below=float(r['below25_mkm2']),
                                   above=float(r['above25_mkm2'])))
    text = Path(__file__).with_name('viewer.html').read_text(encoding='utf8')
    data = json.dumps(dict(modern=modern,frames=frames),separators=(',',':'))
    (OUT/'index.html').write_text(text.replace('/*DATA*/',data),encoding='utf8')


if __name__=='__main__':
    main()
