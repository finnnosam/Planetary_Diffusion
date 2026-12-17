"""Standalone, nearest-cell view of the two Andean histories."""
import json
from collision239 import read, collision, layers
from trace239 import CubeSphere, np, ss, OUT, ARMS


def build():
    g = CubeSphere(217)
    y,x = np.mgrid[-15:-42:-.06,-84:-63:.06]*np.pi/180
    pos = np.stack([np.cos(y)*np.cos(x),np.cos(y)*np.sin(x),np.sin(y)],axis=2)
    i,m = np.unique(ss.nearest_nodes(g,pos.reshape(-1,3)),return_inverse=True)
    edges = {(r['arm'],int(r['t'])):r for r in read('edges')}
    series = {}
    for t in range(41,-1,-1):
        series[t] = []
        for arm in ARMS:
            with np.load(OUT/arm/f'{t}.npz') as f:
                d = {k:f[k] for k in ('owner','material_owner','b_other','btype','cont','conv_rate','trench',
                                      'aliases','down','site','Q5','Q59') if k in f}
            c = np.flatnonzero(collision(d))
            over = c[layers(g,d,c)>0]
            p = (d['owner']==5)&(d['b_other']==42)&(d['conv_rate']>0)
            color = np.where(d['cont'],1,0)
            color[p] = 2
            color[p&d['trench']] = 3
            color[over] = 4
            series[t].append([edges[arm,t],''.join(map(str,color[i]))])
    data = dict(w=x.shape[1],h=x.shape[0],m=m.ravel().tolist(),series=series)
    (OUT/'index.html').write_text(PAGE.replace('ATLAS',json.dumps(data,separators=(',',':'))),encoding='utf-8')


PAGE = """<!doctype html><html lang=en><meta charset=utf-8><meta name=viewport content="width=device-width,initial-scale=1">
<title>Andean trench · 42 Ma replay</title>
<style>
body{background:#f7f5ef;color:#143149;font:16px/1.5 system-ui;max-width:920px;padding:15px;margin:auto}
h1,h2{font:normal 32px Georgia;margin:.4em 0}h2{font-size:23px}small{letter-spacing:.1em;color:#245d78}
main,.legend,header{display:flex;gap:15px}header{align-items:center;margin:14px 0}input{flex:1;accent-color:#087870}
article{flex:1;min-width:0}canvas{width:100%;display:block;image-rendering:pixelated}button{font:inherit;background:white;border:1px solid #9aa;width:40px;cursor:pointer}
.legend{flex-wrap:wrap;font-size:14px}i{display:inline-block;width:12px;height:12px;margin-right:5px}
section{background:white;padding:12px 18px;margin-top:20px}a{color:#086467}output{font-weight:bold}
</style>
<small>PRESCRIBED EARTH &nbsp; / &nbsp; ANDES &nbsp; / &nbsp; PASS 239</small>
<h1>Where did the trench go?</h1>
Both replays use the same reconstructed trench direction experiment. Red marks a continental collision where South American material covers a descending ocean grid. The model excludes these cells from its trench search.
<header><button id=back aria-label=Older>−</button><input id=bar type=range min=0 max=41 value=15 aria-label="Time from 41 Ma to present"><button id=next aria-label=Younger>+</button><output id=age></output></header>
<div class=legend id=legend></div>
<main><article><h2>Earlier coverage</h2><canvas></canvas><div></div></article><article><h2>Measured area</h2><canvas></canvas><div></div></article></main>
<p>Maps show 84°W–63°W, 15°S–42°S. Counts cover the full study region, 85°W–65°W and 45°S–0°. They count grid cells at each frame, so they do not measure area consumed.</p>
<section><h2>Two losses recorded at 22 Ma</h2>
<p><b>Grid 5, site 243759.</b> The crosshair at <a id=jump href="#">26 Ma</a> marks the earlier trench cell. The same site moves underneath South America at 25 Ma in both runs. In the measured-area replay the nearest accepted trench is already too far away. Removal is confirmed at 22 Ma.</p>
<p><b>Grid 59, site 142658.</b> At 40 Ma both runs move the original column onto grid 5. The earlier run fills the vacant address again that same step. At 26 Ma it makes another copy, and at 22 Ma both this copy and its neighbour match the same trench cell.</p>
<a href="lineage.csv">Column histories</a> · <a href="lookup.csv">Trench lookups</a> · <a href="edges.csv">Boundary counts</a></section>
<script>
const data=ATLAS,colors=['#184164','#dfc999','#8996a4','#45f4cf','#e43d33'],bar=document.querySelector('#bar');
const rgb=colors.map(c=>c.slice(1).match(/../g).map(v=>parseInt(v,16)));
document.querySelector('#legend').innerHTML=['Ocean','Continental crust','Other closing edge','Trench','Collision over ocean'].map((v,j)=>'<span><i style="background:'+colors[j]+'"></i>'+v+'</span>').join('');
function draw(){
let t=41-bar.value;document.querySelector('#age').textContent=t+' Ma';
document.querySelectorAll('canvas').forEach((el,k)=>{
let [e,c]=data.series[t][k];el.width=data.w;el.height=data.h;
let ctx=el.getContext('2d'),a=ctx.createImageData(data.w,data.h);
data.m.forEach((j,n)=>{let p=rgb[c[j]],q=n*4;a.data[q]=p[0];a.data[q+1]=p[1];a.data[q+2]=p[2];a.data[q+3]=255});
ctx.putImageData(a,0,0);
if(t===26){ctx.fillStyle='white';for(let j of [-14,5]){ctx.fillRect(228+j,300,10,1);ctx.fillRect(228,300+j,1,10)}}
el.nextElementSibling.textContent=e.trench+' trench cells · '+e.hidden+' collisions over ocean'
})}
bar.oninput=draw;document.querySelector('#back').onclick=()=>{bar.stepDown();draw()};document.querySelector('#next').onclick=()=>{bar.stepUp();draw()};
document.querySelector('#jump').onclick=()=>{bar.value=15;draw()};draw();
</script></html>"""


if __name__=='__main__':
    build()
