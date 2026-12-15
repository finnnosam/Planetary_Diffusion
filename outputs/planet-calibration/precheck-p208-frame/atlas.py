"""Offline 1° comparison. No hidden changes to plate positions after initialization."""
import base64
import json
import numpy as np
from scripts.earth_history import COLORS, encode
from planet_reviews.atlas_terrain import weights
from measure import OUT, ATLAS, AGES, CubeSphere, maps, sample, matrix, pg, reconstruction


def corrected(earth):
    lon,lat=np.meshgrid(np.arange(-179.5,180.),np.arange(89.5,-90.,-1))
    lon,lat=np.radians(lon.ravel()),np.radians(lat.ravel())
    x=np.column_stack([np.cos(lat)*np.cos(lon),np.cos(lat)*np.sin(lon),np.sin(lat)])
    m,_=reconstruction()
    p=pg.RotationModel(str(ATLAS/'PALEOMAP_PlateModel.rot'))
    for t,z in zip(AGES,earth,strict=True):
        r=matrix(p,701,t)@matrix(m,701,t).T
        yield sample(z,x@r.T).reshape(z.shape) if t else z


def pack(series):
    out=[]
    for z in series:
        a=np.broadcast_to(weights(180),z.shape)
        if z.shape!=(180,360) or not np.isfinite(z).all():
            raise ValueError('Invalid comparison map')
        out.append(dict(map=encode(z),land=100*a[z>0].sum()/a.sum(),
                        low=100*a[(z>0)&(z<=200)].sum()/a[z>0].sum()))
    return out


def main():
    g=CubeSphere(217)
    series={}
    for kind in ('prescribed','free'):
        fields=maps(g,kind=='prescribed')
        earth=fields.pop('earth')
        for key,v in fields.items():
            series[kind+key]=pack(v)
    series['earth']=pack(earth)
    series['registered']=pack(corrected(earth))
    assert series['registered'][-1]==series['earth'][-1]
    for case in ('original','africa','smooth'):
        assert series['prescribed'+case][0]==series['free'+case][0]
    assert all(len(v)==len(AGES) and all(len(base64.b64decode(r['map']))==64800 for r in v)
               for v in series.values())
    from measure import CASES
    history=[json.loads(s) for s in (CASES['smooth']/'log.jsonl').read_text().splitlines()]
    peak=max(history,key=lambda row:row['peak'])
    payload=dict(ages=AGES,colors=COLORS,series=series,peak=peak['peak'],peakAge=int(-peak['t']))
    (OUT/'index.html').write_text(PAGE.replace('@@DATA@@',json.dumps(payload,allow_nan=False)),encoding='utf-8')


PAGE="""<!doctype html>
<html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>Earth at 250 Ma · Initial relief and its legacy</title>
<style>
*{box-sizing:border-box}body{margin:0;background:#f8f7f1;color:#183744;font:16px/1.45 system-ui,sans-serif}
main{max-width:1640px;margin:auto;padding:3vh 3vw}h1{font:normal clamp(26px,3vw,44px) Georgia,serif;margin:5px 0}
h2{font-size:17px;margin:0 0 14px}p{margin:8px 0}small,footer,.note{color:#52666b;font-size:14px}
section,.bar,.key,.head{display:flex;align-items:center;gap:12px;flex-wrap:wrap}
.head{justify-content:space-between}.bar{padding:16px 0;border-block:1px solid #c5ceca;margin:24px 0}
.maps{display:grid;grid-template-columns:repeat(3,minmax(0,1fr));gap:2vw;text-align:center;margin:22px 0}
article{padding:12px 0}canvas{display:block;width:100%;margin-bottom:14px}output{min-width:105px;color:#116864;font:26px Georgia}
input{flex:1;min-width:100px;accent-color:#166a66}button,select{font:inherit;color:inherit;padding:5px 9px;border:1px solid #adbfbc;background:white;border-radius:5px}
button{cursor:pointer}button:hover{background:#dcf0eb}button:disabled{opacity:.5}
.key{justify-content:center;font-size:13px}.key i{display:inline-block;width:16px;height:12px;margin-right:4px}
.note{margin:24px auto 12px;max-width:920px}footer{border-top:1px solid #c5ceca;padding-top:14px;margin-top:26px}
a{color:#166a66}b{font-variant-numeric:tabular-nums}
@media(max-width:800px){.maps{grid-template-columns:1fr}article{max-width:520px;margin:auto;width:100%}}
</style>
<main>
<small>PLATE TECTONICS &nbsp; / &nbsp; PASS 208</small>
<div class="head"><h1>Where the starting relief lands</h1>
<section><select id="motion" aria-label="Motion"><option value="prescribed">Prescribed motion</option><option value="free">Free motion</option></select>
<select id="method" aria-label="Alignment"><option value="smooth">Smoothed plate matches</option><option value="africa">Africa rotation</option></select></section></div>
<p>Only the coordinates used to infer crust at 250 Ma change. Both simulations use the same initial water volume and plate velocities.</p>
<div id="bar" class="bar"><output id="age"></output><button id="back" aria-label="Older">←</button>
<input aria-label="Age" type="range" min="0" value="0" id="time"><button id="next" aria-label="Younger">→</button>
<button id="play">Play</button><button id="now">Today</button></div>
<div class="maps" id="maps"></div><div class="key" id="key"></div>
<div class="note"><label><input type="checkbox" checked id="aligned"> Rotate the Earth reference using Africa at each date</label>
<p id="warning" style="color:#973e22"></p><p id="detail"></p>
<p>Scroll over the maps or timeline to change dates. Land is a percentage of the globe. Lowland is the share of dry land up to 200 m. Each map uses its own sea level. Closed depressions count as submerged.</p></div>
<footer>Area-weighted 1° cells · Mollweide projection · <a href="https://www.earthbyte.org/paleodem-resource-scotese-and-wright-2018/">Scotese &amp; Wright PALEOMAP and PaleoAtlas</a>, resampled and coloured under <a href="https://creativecommons.org/licenses/by/4.0/">CC BY 4.0</a> · Müller et al. (2019) · Historical Earth experiments</footer>
</main>
<script id="payload" type="application/json">@@DATA@@</script>
<script>
const el=id=>document.getElementById(id),data=JSON.parse(el('payload').textContent),time=el('time');
time.max=data.ages.length-1;
const bands=['≤ −4 km','−4 to −2','−2 to −0.2','Shelf','0–200 m','200–500','0.5–1 km','1–2','2–4','>4 km'];
el('key').innerHTML=bands.map((v,i)=>'<span><i style="background:'+data.colors[i]+'"></i>'+v+'</span>').join('');
const rgb=data.colors.map(c=>[1,3,5].map(j=>parseInt(c.slice(j,j+2),16)));
const h=420,w=2*h,pixels=[];
for(let y=0;y<h;y++)for(let x=0;x<w;x++){
 const a=(x+.5)/h-1,b=1-2*(y+.5)/h;
 if(a*a+b*b>1)continue;
 const t=Math.asin(b),lat=Math.asin((2*t+Math.sin(2*t))/Math.PI),lon=Math.PI*a/Math.cos(t);
 pixels.push([4*(y*w+x),Math.floor(90-180*lat/Math.PI)*360+Math.floor(180+180*lon/Math.PI)%360]);
}
const panes=[0,1,2].map(i=>{
 const node=document.createElement('article');
 node.innerHTML='<h2></h2><canvas width="840" height="420"></canvas><div></div>';el('maps').appendChild(node);
 return node;
});
let timer=null;
function show(n){
 time.value=Math.min(+time.max,Math.max(0,n));n=+time.value;
 const mode=el('motion').value,method=el('method').value,aligned=el('aligned').checked;
 el('age').textContent=data.ages[n]?data.ages[n]+' Ma':'Today';
 el('back').disabled=n===0;el('next').disabled=n===+time.max;
 const labels=['Reconstructed Earth','Original start · 206',method==='africa'?'Africa rotation · 208':'Smoothed matches · 208'];
 [aligned?'registered':'earth',mode+'original',mode+method].forEach((k,i)=>{
  const p=panes[i],f=data.series[k][n],z=atob(f.map),ctx=p.children[1].getContext('2d'),im=ctx.createImageData(w,h);
  for(const [j,cell] of pixels){const c=rgb[z.charCodeAt(cell)];im.data[j]=c[0];im.data[j+1]=c[1];im.data[j+2]=c[2];im.data[j+3]=255}
  ctx.putImageData(im,0,0);p.children[0].textContent=labels[i];
  p.children[2].innerHTML='Land <b>'+f.land.toFixed(1)+'%</b> &nbsp; · &nbsp; Lowland <b>'+f.low.toFixed(1)+'%</b>';
 });
 el('detail').textContent=(aligned?'The left map uses a single rigid rotation. Other continents can still be offset. ':'The left map uses the original PALEOMAP coordinates. ')+
 (mode==='free'?'Free motion diverges from the historical positions. Compare land statistics and shapes.':'The model follows reconstructed rotations. Local deformation can still differ.');
 el('warning').textContent=mode==='prescribed'&&method==='smooth'&&data.peak>8850?
  'Peak limit exceeded. At '+data.peakAge+' Ma the native simulation reached '+Math.round(data.peak).toLocaleString('en-US')+' m. The 1° average can hide this spike.':'';
 if(n===+time.max)stop();
}
function stop(){clearInterval(timer);timer=null;el('play').textContent='Play'}
function go(n){stop();show(n)}
el('play').onclick=()=>{if(timer)return stop();if(+time.value===+time.max)show(0);el('play').textContent='Pause';timer=setInterval(()=>show(+time.value+1),750)};
el('back').onclick=()=>go(+time.value-1);el('next').onclick=()=>go(+time.value+1);el('now').onclick=()=>go(+time.max);
time.oninput=()=>go(+time.value);
for(const id of ['aligned','motion','method'])el(id).onchange=()=>show(+time.value);
let last=-Infinity;
for(const id of ['bar','maps'])el(id).addEventListener('wheel',e=>{
 if(e.ctrlKey||!e.deltaY)return;e.preventDefault();
 if(e.timeStamp-last>110){go(+time.value+Math.sign(e.deltaY));last=e.timeStamp}
},{passive:false});
show(0);
</script></html>"""


if __name__=='__main__':
    main()
