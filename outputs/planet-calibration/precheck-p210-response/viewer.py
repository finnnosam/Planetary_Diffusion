"""Offline comparison of the two prescribed replays with the three available Earth frames."""
from base64 import b64encode
from io import BytesIO
import json

import numpy as np
from PIL import Image, ImageColor

from planet_grid.paths import OUTPUTS
from planet_reviews.atlas_terrain import readings
from scripts.earth_history import COLORS, LINK, code, projection, read_earth

OUT = OUTPUTS/'earth-response-210'
MASK, I, J = projection(360)
PALETTE = np.array([ImageColor.getrgb(c) for c in COLORS], dtype=np.uint8)


def frame(z, row=None):
    image = np.full((*MASK.shape, 3), 255, dtype=np.uint8)
    image[MASK] = PALETTE[code(z[I, J])]
    buf = BytesIO()
    Image.fromarray(image).save(buf, format='PNG')
    stats = readings(z)['raw']
    if row is not None:
        np.testing.assert_allclose(stats['median_m'], row['median'])
    return dict(src='data:image/png;base64,'+b64encode(buf.getvalue()).decode(),
                median=stats['median_m'], land=stats['land_pct'], rms=row['rms'] if row else None)


def build():
    earth = {i: frame(read_earth(250-i)) for i in (0, 5, 10)}
    frames = [[earth[min(earth, key=lambda j: abs(i-j))] for i in range(11)]]
    for mode, folder in [('measured', 'earth-start-209'), ('bounded', 'earth-start-210-bounded')]:
        rows = json.loads((OUT/f'ordinary-{mode}.json').read_text())['series']
        z = np.load(OUTPUTS/folder/'prescribed.npy')
        frames.append([frame(m, r) for m, r in zip(z, rows, strict=True)])
    data = dict(frames=frames, colors=COLORS)
    page = PAGE.replace('@@DATA@@', json.dumps(data, allow_nan=False)).replace('@@LINK@@', LINK)
    (OUT/'index.html').write_text(page, encoding='utf8')


PAGE = """<!doctype html><html lang="en"><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>First slab response · Prescribed Earth</title>
<style>
body{font:16px/1.45 system-ui,sans-serif;color:#15354a;background:#f4f3ee;margin:0}
main{max-width:1400px;margin:auto;padding:2.5vw} h1{font-size:clamp(24px,3vw,42px);margin:0}
header,nav,#key{display:flex;gap:14px;align-items:center;flex-wrap:wrap}
nav{margin:1.4em 0}button{padding:6px 14px;color:inherit;border:1px solid #acbdbf;border-radius:5px;background:white}
button,input{cursor:pointer;font:inherit}input{flex:1;accent-color:#087566} output{font-size:24px;font-weight:700}
#maps,#plots{display:grid;gap:12px;grid-template-columns:repeat(3,1fr)} #plots{grid-template-columns:1fr 1fr}
section{background:white;padding:14px;border-radius:8px;min-width:0}h2{font-size:17px;margin:0 0 6px}
img,svg{display:block;width:100%;margin:10px 0}#key,footer{font-size:13px;margin:16px 0}
b{display:inline-block;width:15px;height:11px;margin-right:5px} a{color:inherit}
@media(max-width:850px){#plots,#maps{grid-template-columns:1fr}nav{position:sticky;top:0;background:#f4f3ee;padding:10px 0}}
</style><main><header><h1>When the first slabs reach 300 km</h1></header>
Same starting crust, plate rotations and water inventory. The trial limits each wavelength to the weaker of the raw flow and the calibrated response.
<nav><button id="prev" aria-label="Earlier">←</button><output id="age"></output>
<input aria-label="Million years since 250 Ma" id="step" type="range" min="0" max="10" value="4">
<button id="next" aria-label="Later">→</button><button id="first">First deep slabs</button></nav>
<div id="maps"></div><div id="key"></div><div id="plots"></div>
<p>At 246 Ma, only 12 slab parcels have reached the cutoff. The original rule magnifies the degree-two signal
385 times. At 240 Ma, 10.65 million km² of the original lowlands are underwater in the control and 5.26 million km² in the trial.</p>
<footer>Equal-area maps · 1° cells · Elevation relative to each sea. Earth shows the nearest available date, labelled above the map.
Only 250 Ma relief informs the simulations. <a href="@@LINK@@">PALEOMAP, Scotese &amp; Wright (2018)</a>,
regridded and coloured under <a href="https://creativecommons.org/licenses/by/4.0/">CC BY 4.0</a>.
Plate reconstruction from Müller et al. (2019).</footer></main>
<script>
const data=@@DATA@@, el=id=>document.getElementById(id), step=el('step');
const colors=['#15354a','#b54d26','#087566'], names=['Earth','Original','Bounded'];
el('key').innerHTML=['≤ −4 km','−4 to −2','−2 to −0.2','Shallow water','0–200 m','200–500 m','0.5–1 km','1–2 km','2–4 km','>4 km']
 .map((s,j)=>'<span><b style="background:'+data.colors[j]+'"></b>'+s+'</span>').join('');
function chart(i,k,label,lo,hi){
 const x=t=>45+49*t,y=v=>146-126*(v-lo)/(hi-lo);
 let svg='<svg viewBox="0 0 572 183" role="img" aria-label="'+label+'" font-size="13" fill="#425866">';
 for(const v of [lo,(lo+hi)/2,hi])svg+='<text x="5" y="'+(y(v)+5)+'">'+v+'</text><path stroke="#e1e5e5" d="M45 '+y(v)+'h490"/>';
 for(let t=0;t<=10;t+=2)svg+='<text text-anchor="middle" x="'+x(t)+'" y="170">'+(250-t)+' Ma</text>';
 svg+='<path d="M'+x(i)+' 14v138" stroke="#677885" stroke-dasharray="4 3"/>';
 for(const j of [1,2]){
  const a=data.frames[j];
  svg+='<polyline fill="none" stroke="'+colors[j]+'" stroke-width="3" points="'+a.map((r,t)=>x(t)+','+y(r[k])).join(' ')+'"/>';
  svg+='<circle fill="'+colors[j]+'" cx="'+x(i)+'" cy="'+y(a[i][k])+'" r="5"/>';
 }
 return '<section><h2>'+label+'</h2>'+svg+'</svg></section>';
}
function render(t){
 step.value=t;const i=+step.value; el('age').textContent=(250-i)+' Ma';
 el('prev').disabled=i===0;el('next').disabled=i===10;
 el('maps').innerHTML=data.frames.map((seq,j)=>{
  const f=seq[i],name=names[j]+' · '+(250-(j?i:5*Math.round(i/5)))+' Ma';
  return '<section><h2 style="color:'+colors[j]+'">'+name+'</h2><img alt="'+name+'" src="'+f.src+'">'+
  f.land.toFixed(1)+'% land · Median '+Math.round(f.median)+' m<br>'+(j?'Slab RMS '+f.rms.toFixed(2)+' m':'Reconstructed relief')+'</section>';
 }).join('');
 el('plots').innerHTML=chart(i,'rms','Slab relief · global RMS in metres',0,200)+chart(i,'median','Median land elevation · metres',300,460);
}
step.oninput=()=>render(step.value);el('prev').onclick=()=>render(+step.value-1);
el('next').onclick=()=>render(+step.value+1);el('first').onclick=()=>render(4);
step.addEventListener('wheel',e=>{e.preventDefault();render(+step.value+Math.sign(e.deltaY))},{passive:false});
render(4);
</script></html>"""

if __name__ == '__main__':
    build()
