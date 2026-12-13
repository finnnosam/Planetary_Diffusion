"""Self-contained map viewer for atlas.py."""
PAGE = r"""<!doctype html>
<html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>Where is the land missing? · Prescribed Earth</title>
<style>
*{box-sizing:border-box}body{margin:0;background:#f8f6ee;color:#17374d;font:16px/1.45 system-ui,sans-serif}
main{max-width:1650px;margin:auto;padding:24px 3.4%}h1{font:600 clamp(29px,3.3vw,44px)/1.1 Georgia;margin:7px 0}
p{margin:8px 0 14px}small,footer{font-size:13px;color:#456071}a{color:#096863}
header,.bar,.key,.row,.notes{display:flex;gap:12px;align-items:center;flex-wrap:wrap}
header{justify-content:space-between}header small{font-weight:700;letter-spacing:.11em}
.bar{padding:13px 0;border-block:1px solid #c6cfc8}button,select{font:inherit;border:1px solid #98a9aa;color:inherit;
padding:6px 10px;background:#fffdf8;border-radius:5px;cursor:pointer}button:hover{background:#e6eeea}
button:disabled{opacity:.4}input{flex:1;min-width:150px;accent-color:#086961}
output{min-width:5em;text-align:center;font:600 22px system-ui}#play{min-width:74px}
#case{font-weight:600;color:#076960}#summary{margin:12px 0 0;min-height:1.5em}
.row{align-items:flex-start;gap:2%}section{flex:1;text-align:center;min-width:0}
canvas{width:100%;display:block}h2{font-size:18px;margin:16px 0 11px}section p{font-size:14px;margin:9px 0}
section strong{font-size:23px;display:block;font-weight:650;font-variant-numeric:tabular-nums}
.key{justify-content:center;font-size:13px;margin:10px 0;gap:6px 14px}
.key b{display:inline-block;width:15px;height:14px;margin-right:5px;vertical-align:-2px;border-radius:2px}
.notes{border-top:1px solid #c6cfc8;margin-top:18px;justify-content:space-between}#chart{width:100%;height:auto;cursor:crosshair}
footer{border-top:1px solid #c6cfc8;padding:10px 0;margin-top:8px}details{font-size:14px;margin:8px 0}summary{cursor:pointer}
@media(max-width:800px){main{padding:14px 4%}.row{display:block}section{max-width:490px;margin:auto}
.bar{gap:6px}#chart{min-width:680px}.scroll{overflow:auto}input{min-width:120px}header small{font-size:11px}}
</style>
<main>
<header><small>PLATE TECTONICS &nbsp; / &nbsp; PRESCRIBED EARTH</small>
<select id="reading" aria-label="Treatment of inland water"><option value="raw">Raw elevation</option><option value="marine">Marine water</option></select></header>
<h1>Where is the land missing?</h1>
<p>Compare the reconstructed shoreline with the same date in the simulation. Change the waterline to see which continents emerge.</p>
<div class="bar">
<button id="back" aria-label="Older">←</button><output id="when"></output><button id="next" aria-label="Younger">→</button>
<small>250 Ma</small><input type="range" min="0" max="25" step="1" value="25" id="time" aria-label="Date, from 250 million years ago to today"><small>Today</small>
<button id="play">Play</button>
<select id="case" aria-label="Simulated waterline"><option value="actual">Original waterline</option>
<option value="matched">Match dry area</option><option value="best">Best geographic overlap</option></select>
</div>
<p id="summary"></p>
<div class="row">
<section><h2>Reconstructed Earth</h2><canvas id="ref"></canvas><p id="refText"></p></section>
<section><h2>Prescribed motion</h2><canvas id="sim"></canvas><p id="simText"></p></section>
<section><h2>Shoreline disagreement</h2><canvas id="diff"></canvas><p id="diffText"></p></section>
</div>
<div class="key" id="errors"></div>
<div class="key" id="palette"></div>
<div class="notes"><h2>Share of the globe above sea level</h2><div class="key" id="series"></div></div>
<div class="scroll"><svg id="chart" viewBox="0 0 1200 164" role="img" aria-label="Land fraction from 250 Ma to today. Click a date to show its maps."></svg></div>
<details><summary>How to read the experiment</summary>
<p>Each map is a 1° grid in an equal-area projection. Percentages use cell area. A missed cell is dry in the reconstruction and wet in the simulation. Extra land is the reverse. Their sum is disagreement. Their difference is the net land deficit.</p>
<p>Interior means at least 300 km from simulated oceanic crust. Colours show the largest crust class in each pixel. The numerical budget uses all class fractions. Different reconstructions can displace coastlines.</p>
<p>Match dry area chooses the closest total dry area. Best geographic overlap minimizes the combined missed and extra area at each date. Both move only the simulated waterline on fixed topography. The volume change is computed on the unfilled native relief. Marine water fills inland depressions that spill above sea level. Heights and areas are remeasured after filling.</p>
<p>Prescribed motion uses Müller et al. (2019) with rigid approximations for deformation. The start uses 250 Ma PALEOMAP relief. The 90 Ma and older maps come from the original history. The 80 Ma and younger maps follow the repaired continuation from 85 Ma. No later reference heights enter the solver.</p></details>
<footer>Reconstructed elevations from <a href="@@LINK@@">PALEOMAP PaleoDEM, Scotese &amp; Wright (2018)</a> · <a href="https://creativecommons.org/licenses/by/4.0/">CC BY 4.0</a> · Regridded and colour banded. All comparisons on this page use PALEOMAP, including today.</footer>
</main>
<script>
const data=@@DATA@@;
const $=id=>document.getElementById(id), n=x=>x.toFixed(1), fmt=x=>Math.round(x).toLocaleString('en-US');
const colors=['#d9e4e5','#8a9a8b','#aa3451','#f3992c','#764b9e','#007d78'];
function key(id,palette,names){
  $(id).innerHTML=names.map((name,i)=>'<span><b style="background:'+palette[i]+'"></b>'+name+'</span>').join('');
}
key('palette',data.colors,['≤ −4 km','−4 to −2','−2 to −0.2','Shelf','0–200 m','200–500','0.5–1 km','1–2','2–4','>4']);
key('errors',colors,['Both wet','Both dry','Missed interior','Missed margin','Missed on oceanic crust','Extra land']);
const h=420,w=2*h,lookup=new Int32Array(h*w).fill(-1);
for(let i=0;i<h;i++)for(let j=0;j<w;j++){
  const y=1-(i+.5)*2/h,x=(j+.5)/h-1;
  if(y*y+x*x>1)continue;
  const t=Math.asin(y),lat=Math.asin((2*t+Math.sin(2*t))/Math.PI),lon=x/Math.cos(t);
  lookup[i*w+j]=Math.floor(90-180*lat/Math.PI)*360+Math.floor(180+180*lon)%360;
}
function unpack(txt){
  const b=atob(txt), out=new Uint8Array(b.length*2);
  for(let i=0;i<b.length;i++){const v=b.charCodeAt(i);out[i*2]=v>>4;out[i*2+1]=v&15}
  return out;
}
function draw(id,values,scale){
  const el=$(id);el.width=w;el.height=h;
  const ctx=el.getContext('2d'), pic=ctx.createImageData(w,h);
  const rgb=scale.map(c=>parseInt(c.slice(1),16));
  for(let i=0;i<lookup.length;i++){
    const j=lookup[i];if(j<0)continue;
    const c=rgb[values[j]],k=i*4;
    pic.data[k]=c>>16;pic.data[k+1]=(c>>8)&255;pic.data[k+2]=c&255;pic.data[k+3]=255;
  }
  ctx.putImageData(pic,0,0);
}
function graph(mode,arm,index){
  const series=arm==='actual'?['reference','actual']:['reference','actual',arm];
  const palette=['#0b786e','#b04b20','#76519c'];
  key('series',palette,['Reconstruction','Original','Shifted'].slice(0,series.length));
  const x=i=>52+44*i,y=v=>136-(v-15)*4.4;
  let body='';
  for(let v=15;v<=40;v+=5)body+='<path stroke="#d1d6cf" d="M52 '+y(v)+'h1100"/><text x="6" y="'+(y(v)+5)+'">'+v+'%</text>';
  for(let i=0;i<=25;i+=5)body+='<text x="'+x(i)+'" y="158" text-anchor="middle">'+(i===25?'Today':data.ages[i]+' Ma')+'</text>';
  body+='<path stroke="#385363" stroke-dasharray="3 3" d="M'+x(index)+' 12V137"/>';
  series.forEach((s,k)=>{
    const pts=data.ages.map((a,i)=>x(i)+','+y(data.history[a][mode][s].land));
    body+='<polyline points="'+pts.join(' ')+'" stroke="'+palette[k]+'" fill="none" stroke-width="2.7"/>';
    body+='<circle fill="'+palette[k]+'" cx="'+x(index)+'" cy="'+y(data.history[data.ages[index]][mode][s].land)+'" r="5"/>';
  });
  $('chart').innerHTML='<g font-family="system-ui" font-size="14" fill="#294558">'+body+'</g>';
}
function show(){
  const i=+$('time').value,a=data.ages[i],row=data.history[a],mode=$('reading').value,arm=$('case').value;
  const d=row[mode],ref=d.reference,s=d[arm],z=unpack(row.zone),left=unpack(ref.pixels),right=unpack(s.pixels);
  $('when').textContent=a?a+' Ma':'Today'; $('back').disabled=i===0;$('next').disabled=i===25;
  const diff=left.map((v,k)=>v>=4?(right[k]>=4?1:2+z[k]):(right[k]>=4?5:0));
  draw('ref',left,data.colors);draw('sim',right,data.colors);draw('diff',diff,colors);
  const card=r=>'<strong>'+n(r.land)+'% land</strong> Median '+fmt(r.median)+' m · '+n(r.high)+'% of land above 1 km';
  $('refText').innerHTML=card(ref);$('simText').innerHTML=card(s);
  $('diffText').innerHTML='<strong>'+n(s.wrong)+'% of globe</strong>'+n(s.missed)+'% missed · '+n(s.extra)+'% extra';
  $('summary').textContent=arm==='actual'?'The simulation has '+n(Math.abs(s.deficit))+' percentage points '+(s.deficit>0?'less':'more')+' land than the reconstruction.':
   'Simulated waterline '+fmt(Math.abs(s.shift_m))+' m '+(s.shift_m<0?'lower':'higher')+' · '+n(Math.abs(s.water_delta_km3)/1e6)+' million km³ '+(s.shift_m<0?'less':'more')+' water on fixed relief · Original disagreement '+n(d.actual.wrong)+'%.';
  graph(mode,arm,i);
}
let timer=null;
function pause(){clearInterval(timer);timer=null;$('play').textContent='Play'}
function go(i){$('time').value=Math.min(25,Math.max(0,i));show();if(i>=25)pause()}
$('play').onclick=()=>{if(timer){pause();return}if(+$('time').value===25)go(0);$('play').textContent='Pause';timer=setInterval(()=>go(+$('time').value+1),700)};
$('time').oninput=()=>{pause();show()};
$('back').onclick=()=>{pause();go(+$('time').value-1)};
$('next').onclick=()=>{pause();go(+$('time').value+1)};
$('chart').onclick=e=>{pause();const r=$('chart').getBoundingClientRect();go(Math.round(((e.clientX-r.left)/r.width*1200-52)/44))};
$('case').onchange=$('reading').onchange=show;
show();
</script></html>"""
