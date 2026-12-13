"""Template for the local comparison. Paths are relative to the generated index."""
PAGE = r'''<!doctype html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>Planet atlas · Tectonics 204</title>
<style>
:root{--paper:#f8f8f2;--ink:#162f3e;--soft:#516b79;--sea:#006b74;--rule:#d2dddb;--wash:#e3eeea}
*{box-sizing:border-box}
body{background:var(--paper);color:var(--ink);margin:0;font:16px/1.5 'Segoe UI',system-ui,sans-serif;font-variant-numeric:tabular-nums}
main{max-width:2048px;margin:auto;padding:24px 3.2vw}
header,nav,.row,.spread,.small,.scale,.options,.pager,footer{display:flex;align-items:center;gap:15px;flex-wrap:wrap}
.spread,header{justify-content:space-between}
h1,h2,p,figure{margin:0}
h1{font-size:clamp(26px,2.5vw,44px);line-height:1.18;letter-spacing:-.04em}
h2{font-size:clamp(18px,1.4vw,27px);letter-spacing:-.02em}
.kicker{font-size:12px;letter-spacing:.13em;text-transform:uppercase;font-weight:700;color:var(--sea)}
p,footer,.small,.caption{font-size:14px;color:var(--soft)}
header{border-bottom:1px solid var(--rule);padding-bottom:18px}
a{color:var(--sea);text-decoration-thickness:1px;text-underline-offset:4px}
button,select{font:inherit;font-weight:600;color:var(--ink);background:#fff;border:1px solid var(--rule);border-radius:7px;
cursor:pointer;padding:8px 13px;line-height:1.35}
button:focus-visible,select:focus-visible,a:focus-visible{outline:3px solid #c9642a;outline-offset:3px}
button:hover,select:hover{border-color:var(--sea)}
button[aria-pressed=true]{background:var(--sea);color:#fff;border-color:var(--sea)}
button:disabled{cursor:default;opacity:.4}
nav,.options,.pager{gap:4px}
.options button,.pager button,.pager select{font-size:14px;min-height:36px}
nav button{font-size:15px;padding:10px 16px}
.filters{margin:18px 0 16px;gap:20px}
label,.filter{font-weight:600;font-size:14px}
label select{margin-left:6px}
#seeds{display:grid;grid-template-columns:repeat(6,minmax(0,1fr));gap:10px;margin:18px 0 24px}
#seeds button{display:flex;align-items:center;justify-content:center;gap:8px;font-size:14px;padding:7px 5px}
#seeds img{max-width:90px;width:52%;height:auto}
[hidden]{display:none!important}
#panels{display:grid;grid-template-columns:repeat(3,minmax(0,1fr));gap:2vw}
figure{border-top:2px solid var(--rule);padding-top:12px}
figure:last-child{border-color:var(--sea)}
figure img{display:block;width:100%;aspect-ratio:2;object-fit:contain}
.open{background:transparent;padding:0;border:0;border-radius:50%;display:block;width:100%;margin:13px 0 15px;cursor:zoom-in}
.open:hover{outline:2px solid var(--sea);outline-offset:3px}
dl{display:grid;grid-template-columns:repeat(3,1fr);margin:0;letter-spacing:-.01em;gap:5px}
dt{font-size:13px;color:var(--soft)}
dd{margin:0;font-weight:600;font-size:clamp(18px,1.4vw,26px)}
.scale{width:min(820px,95%);display:block;margin:24px auto 20px}
.ramp{height:12px;border:1px solid #cbdbda;background:linear-gradient(90deg,@@PALETTE@@)}
.axis{display:grid;grid-template-columns:repeat(6,1fr) 0;font-size:12px;color:var(--soft);margin-top:3px}
.axis span{width:max-content;transform:translateX(-50%)}
.axis span:first-child{transform:none}
.axis span:last-child{transform:translateX(-100%)}
#key{display:flex;gap:8px 24px;align-items:center;justify-content:center;flex-wrap:wrap;margin:24px auto 20px;font-size:14px}
#key i{display:inline-block;width:21px;height:14px;border:1px solid #9bafac;vertical-align:-2px;margin-right:7px}
.explain{border-top:1px solid var(--rule);padding-top:16px;display:grid;grid-template-columns:1.4fr 1fr;gap:30px}
.explain h2{font-size:16px;margin-bottom:5px}
footer{margin-top:20px;border-top:1px solid var(--rule);padding-top:16px;gap:20px}
#note{margin-top:8px}
dialog{padding:18px;background:var(--paper);color:inherit;border:0;border-radius:10px;max-width:min(98vw,1920px);width:94vw}
dialog::backdrop{background:rgba(10,34,46,.82)}
dialog img{display:block;max-width:100%;max-height:78vh;margin:14px auto}
@media(max-width:1050px){#panels{grid-template-columns:1fr 1fr}#panels figure:last-child{grid-column:1/-1;width:53%;margin:auto}
#seeds img{width:42%}}
@media(max-width:720px){main{padding:18px}#panels,.explain{grid-template-columns:1fr;gap:24px}
#panels figure:last-child{width:100%}#seeds{grid-template-columns:repeat(3,1fr);gap:6px}
#seeds img{display:none}.filters{gap:10px}.axis{font-size:10px}.explain{gap:10px}}
</style></head>
<body><main>
<header><div><div class="kicker">Plate tectonics &nbsp; / &nbsp; Pass 204</div><h1>Planet atlas</h1></div>
<nav aria-label="Map collection"><button id="worlds">Generated planets</button><button id="lowlands">Lowlands</button><button id="earth">Guided Earth</button></nav></header>
<div class="spread filters">
<div class="row">
<div class="pager"><button id="older" aria-label="Go to older map">←</button><select id="age" aria-label="Map date"></select><button id="younger" aria-label="Go to younger map">→</button></div>
<label id="against">Compare with<select id="past"></select></label>
</div>
<div class="options"><button id="raw">Raw elevation</button><button id="marine">Marine reading</button></div>
</div>
<div id="seeds" aria-label="Choose a generated planet"></div>
<div id="panels" aria-live="polite"></div>
<div id="key" hidden></div>
<div id="scale" class="scale"><div class="ramp"></div><div class="axis">
<span>≤ −6 km</span><span>−4</span><span>−2</span><span>Sea level</span><span>2</span><span>4</span><span>≥ 6 km</span>
</div></div>
<div class="explain"><div><h2 id="subject"></h2><p id="context"></p><p id="note"></p></div>
<div><h2>Reading the maps</h2><p id="read"></p><p>North is up. The Mollweide projection preserves area.
Select a map to enlarge it. Ma means millions of years ago.</p></div></div>
<footer><a href="six-worlds.png">Six worlds</a><a href="paired-worlds.png">All six pairs</a>
<a href="lowlands.png">Connected lowlands</a>
<a href="guided-earth.png">Four dates on Earth</a><a id="atlas">Full Earth Motion atlas ↗</a>
<a id="geotiff" hidden download>Prescribed Earth today · GeoTIFF (raw metres)</a>
<a href="warning.png">Rejected 30 Ma spike</a></footer>
</main>
<dialog id="detail"><div class="spread"><h2 id="caption"></h2><div class="pager"><button id="previous">← Previous map</button>
<button id="next">Next map →</button><button id="close">Close</button></div></div>
<img id="large" alt=""><div class="spread"><span id="info"></span><a id="native" target="_blank" rel="noopener">Open at full size ↗</a></div></dialog>
<script>
const d=@@DATA@@;
const el=id=>document.getElementById(id), press=(id,v)=>el(id).setAttribute('aria-pressed',String(v));
const name=t=>t?t+' Ma':'Today';
const opts=Object.keys(d.worlds).filter(k=>k!==d.current);
let guided=location.hash==='#earth', low=location.hash==='#lowlands', mode='raw', seed=d.seeds[0], pos=d.ages.length-1, prior=opts.at(-1), shown=[], large=0;
const source=r=>low?r.low.src:r.src;
el('key').innerHTML=d.legend.map(([label,color])=>'<span><i style="background:'+color+'"></i>'+label+'</span>').join('');
el('age').innerHTML=d.ages.map((a,i)=>'<option value="'+i+'">'+name(a)+'</option>').join('');
el('past').innerHTML=opts.map(k=>'<option value="'+k+'">'+d.names[k]+'</option>').join('');
el('against').hidden=opts.length===1;
el('atlas').href=d.earth.link;
if(d.earth.geotiff){
 el('geotiff').hidden=false;
 el('geotiff').href=d.earth.geotiff;
}
function btn(id,fn){el(id).onclick=()=>{fn();draw()}}
for(const id of ['worlds','lowlands','earth'])btn(id,()=>{guided=id==='earth';low=id==='lowlands'});
btn('raw',()=>{mode='raw'});btn('marine',()=>{mode='marine'});
btn('younger',()=>{pos=Math.min(pos+1,d.ages.length-1)});btn('older',()=>{pos=Math.max(pos-1,0)});
el('age').onchange=()=>{pos=Number(el('age').value);draw()};
el('past').onchange=()=>{prior=el('past').value;draw()};
function detail(i){
 large=(i+shown.length)%shown.length;
 const [title,tag,r]=shown[large];
 el('caption').textContent=title+'   /   '+tag+'   /   '+(mode==='raw'?'Raw':'Marine')+(low?' lowlands':'');
 el('large').src=source(r);el('large').alt=title+' '+tag;el('native').href=source(r);
 el('info').textContent=low
  ? r.low.low_pct.toFixed(2)+'% of land below 200 m   ·   Gold marks the largest connected lowland at '+r.low.largest.toFixed(2)+' million km².'
  : r.land.toFixed(2)+'% land   ·   '+Math.round(r.median).toLocaleString('en-US')+' m median   ·   '+r.high.toFixed(2)+'% of land above 1 km';
 if(!el('detail').open)el('detail').showModal();
}
el('previous').onclick=()=>detail(large-1);el('next').onclick=()=>detail(large+1);
el('close').onclick=()=>el('detail').close();
el('detail').onkeydown=e=>{if(e.key==='ArrowRight')detail(large+1);if(e.key==='ArrowLeft')detail(large-1)};
function draw(){
 const t=d.ages[pos], title='World '+seed+'  /  '+name(t);
 press('earth',guided);press('lowlands',low);press('worlds',!guided&&!low);press('raw',mode==='raw');press('marine',mode==='marine');
 el('scale').hidden=low;el('key').hidden=!low;
 el('age').value=String(pos);el('past').value=prior;el('older').disabled=pos===0;el('younger').disabled=pos===d.ages.length-1;
 el('seeds').hidden=guided;el('against').hidden=guided||opts.length===1;
 if(guided){
  shown=d.labels.map((s,i)=>[s,name(t),d.earth.frames[t][i][mode]]);
  el('subject').textContent='The same Earth start at 250 Ma';
  const score=d.earth.scores[mode];
  el('context').textContent='After the first million years, free plates choose their own motions. The prescribed run follows approximate reconstructed rotations. Both calculate their own elevations. Across '+score.dates.length+' dates from 240 Ma to today, the mean absolute error in median land height was '+score.free.median_m.toFixed(1)+' m with free motion and '+score.prescribed.median_m.toFixed(1)+' m with prescribed motion.';
  el('note').textContent='PALEOMAP relief by Scotese & Wright (2018), CC BY 4.0, regridded to 1°. Rotations from Müller et al. (2019). Geographic frames may differ. The full atlas contains all 30 dates and both timelines.';
 }else{
  el('seeds').innerHTML=d.seeds.map(n=>'<button id="world'+n+'" aria-pressed="'+(n===seed)+'"><img alt="" src="'+source(d.worlds[d.current][n][t][mode])+'">'+n+'</button>').join('');
  for(const n of d.seeds)btn('world'+n,()=>{seed=n});
  shown=[[d.names[prior],'Previous   /   '+title,d.worlds[prior][seed][t][mode]],
         [d.names[d.current],'Current   /   '+title,d.worlds[d.current][seed][t][mode]],
         ['Modern Earth','Reference   /   Today',d.modern[mode]]];
  el('subject').textContent='Compare the same starting planet';
  el('context').textContent='Each pair starts with identical terrain and 1.335 billion km³ of water. Each simulation solves sea level independently. Look across all six for inland plains, coast shape and the width of mountain belts. Individual coastlines can diverge over time.';
  const lake=prior==='linear'?'Exact lake storage accounts for sediment compaction up to the spill level. ':'Both runs use exact lake storage. ';
  const arc=d.current==='exact'?'':'New back-arc cells now need enough crust for 10 km of thickness over their area.'+(d.current==='reserve'?' Donors must also keep 10 km.':'');
  el('note').textContent='The modern reference is ETOPO on the same grid. The figures exclude ice regions. '+lake+arc;
 }
 if(low){
  el('subject').textContent='Where lowlands connect';
  el('context').textContent='Gold marks the largest connected area above sea level and below 200 m. Green marks other lowlands. Neighbouring cells can connect across the map edge. Ice regions are excluded.';
  const means=[prior,d.current].map(k=>d.seeds.reduce((sum,n)=>sum+d.worlds[k][n][0][mode].low.mean,0)/d.seeds.length);
  const less=d.seeds.filter(n=>d.worlds[d.current][n][0][mode].low.mean<d.worlds[prior][n][0][mode].low.mean).length;
  const selected=[prior,d.current].map(k=>d.worlds[k][seed][0][mode].low.mean.toFixed(2));
  el('note').textContent='Across nine dates from 40 Ma to today, world '+seed+' averaged '+selected[0]+' million km² previously and '+selected[1]+' million km² now. The six-world means changed from '+means[0].toFixed(2)+' to '+means[1].toFixed(2)+' million km², with smaller lowlands in '+less+' of the six pairs. The maps show the selected date.';
 }
 const measures=r=>low
  ? [['Land',r.land.toFixed(2)+'%'],['Below 200 m',r.low.low_pct.toFixed(2)+'% of land'],['Largest lowland',r.low.largest.toFixed(2)+' M km²']]
  : [['Land',r.land.toFixed(2)+'%'],['Land median',Math.round(r.median).toLocaleString('en-US')+' m'],['Land above 1 km',r.high.toFixed(2)+'%']];
 el('panels').innerHTML=shown.map(([s,tag,r],i)=>'<figure><div class="kicker">'+tag+'</div><h2>'+s+'</h2><button class="open" id="map'+i+'" aria-label="Enlarge '+s+'"><img src="'+source(r)+'" alt="'+s+', '+tag+'"></button><dl>'+measures(r).map(([k,v])=>'<div><dt>'+k+'</dt><dd>'+v+'</dd></div>').join('')+'</dl></figure>').join('');
 shown.forEach((_,i)=>{el('map'+i).onclick=()=>detail(i)});
 el('read').textContent=mode==='raw'?'Raw elevation shows the simulated surface. Zero and lower are water. Heights and depths use each map’s own sea level.':'Marine fills enclosed depressions at or below sea level when their outlet is above it. Only the reading changes. The water inventory stays fixed.';
 if(guided)el('read').textContent+=' One-degree averages can hide small islands and narrow mountains.';
}
draw();
</script>
</body></html>'''
