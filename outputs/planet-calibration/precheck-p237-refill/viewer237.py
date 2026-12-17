"""A small, offline event viewer. Both windows use actual coupled simulations."""
import csv
import json
from replay237 import OUT


def read(name):
    with (OUT/f'{name}.csv').open() as f:
        return list(csv.DictReader(f))


def main():
    data = {name:read(name) for name in ('branch','trench','late','ground','gravity')}
    page = """<!doctype html><html lang="en"><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>One cell on two moving grids</title>
<style>
body{max-width:1024px;margin:24px auto;padding:0 20px;background:#f6f5ee;color:#18343d;font:16px/1.45 Segoe UI,sans-serif}
h1,h2{font-family:Georgia;font-weight:500;margin:8px 0}h1{font-size:36px}p{margin:5px 0 13px}small{color:#42636a}
section{background:white;border:1px solid #ccd6d4;padding:15px 22px;margin-bottom:16px}
.flex{display:flex;align-items:center;gap:14px}input{flex:1;accent-color:#126865}
output{font-size:22px;font-weight:bold}#bars{display:grid;grid-template-columns:150px auto 90px;gap:8px;margin:15px 0;align-items:center}
.track{background:#f2f4f4}.fill{height:12px}button{border:1px solid #b4c7c9;background:white;color:#173642;cursor:pointer;font-size:14px;padding:5px 10px}
button.active{background:#165d62;color:white}table{width:100%;border-collapse:collapse;font-size:15px;font-variant-numeric:tabular-nums}
th,td{padding:5px 7px;text-align:right;border-bottom:1px solid #dde6e6}th{background:#e4edeb}th:first-child,td:first-child{text-align:left}
tr:last-child{background:#eff6f3}#note{color:#984320;font-weight:600} .scroll{overflow-x:auto}a{color:#006464}
@media(max-width:690px){body{padding:0 8px}section{padding:10px}#bars{grid-template-columns:110px auto 65px;font-size:13px}.flex{flex-wrap:wrap}table{font-size:13px}}
</style>
<small>PRESCRIBED EARTH &nbsp; / &nbsp; PASS 237</small>
<h1>One cell on two moving grids</h1>
<p>Follow the center of site 95492 on grid 0, even after the ocean floor moves away. At each date the three bars compare the age of the floor at the same location.</p>
<section><div class="flex"><output id="age"></output><input id="time" aria-label="Geological age" type="range" min="0" max="4" value="2">
<button onclick="jump(1)">First copy</button><button onclick="jump(3)">Competition</button><button onclick="jump(4)">Transfer</button></div>
<div id="bars"></div><div id="note"></div><div id="source"></div></section>
<h2>Trench supply</h2>
<p>Compare corrections separately and together. The direction experiment uses reconstructed trench polarity. The reference uses reconstructed trench length, speed and seafloor age.</p>
<section><div class="flex" id="buttons"></div><p id="definition"></p><div class="scroll"><table id="flux"></table></div>
<small>Entry mass is thermal mass excess. Opposite direction is the fraction of mass descending against the nearest reference trench direction.</small></section>
<h2>Present-day effects of the 42 Ma restart</h2>
<p>Mean ground elevation at fixed sites, in metres. The last column measures geoid variance reduction. Negative values indicate a poor fit.</p>
<section class="scroll"><table id="sites"></table></section>
<small>Earlier mantle history is shared. These results do not test the changes over 250 million years. <a href="branch.csv">Sampling record</a> · <a href="parents.csv">Original losses</a> · <a href="checks.csv">Integrity checks</a></small>
<script>
const d=DATA, el=id=>document.getElementById(id), slider=el('time')
const notes=['The model opens a gap even though the reconstruction shows old floor.','The original run creates an extra site. The new rule reads the two donors directly.','The 380 rotation carries ocean here. A new ridge would give the wrong age.','Two spaces are available on grid 7. Only the two original cells need to transfer.','Both donors moved to Izanagi. The incoming floor at this location is much too young.']
function jump(i){slider.value=i;draw()}
function draw(){let i=+slider.value,t=232-i;el('age').value=t+' Ma'
 let [a,b]=['copy','advected'].map(k=>d.branch.find(r=>r.rule==k&&+r.age==t))
 el('bars').innerHTML=[['Reconstruction',a.reference,'#3d5064'],['Original',a.sampled,'#ba602c'],['New rule',b.sampled,'#137874']].map(([k,v,c])=>'<div>'+k+'</div><div class="track"><div class="fill" style="background:'+c+';width:'+v/1.15+'%"></div></div><b>'+Number(v).toFixed(1)+' Myr</b>').join('')
 el('note').textContent=notes[i]
 el('source').textContent='New rule reads grid '+b.grid+'. Site 95492 is '+(b.stored=='True'?'active':'empty')+'. Rigid plate IDs reaching the sample include '+(b.rigid||'none')+'.'}
slider.oninput=draw;draw()
const cases=[['E3','Reconstruction'],['copy','Original'],['unique','Direction only'],['advected','New rule only'],['advected-unique','New rule + direction']]
const windows=[['East Asian pulse','trench','pulse','Crossing 660 km at 80–75 Ma'],['Global · early','trench','global','Entering trenches at 84–76 Ma'],['Global · late','late','global','Entering trenches at 32–8 Ma'],['East Asia · late','late','East Asia','Entering trenches at 32–8 Ma']]
function table(head,rows){return '<tr>'+head.map(x=>'<th>'+x+'</th>').join('')+'</tr>'+rows.map(row=>'<tr>'+row.map(x=>'<td>'+x+'</td>').join('')+'</tr>').join('')}
function select(i){let [_,file,region,desc]=windows[i]
 el('buttons').innerHTML=windows.map(([s],j)=>'<button class="'+(i==j?'active':'')+'" onclick="select('+j+')">'+s+'</button>').join('')
 el('definition').textContent=desc
 el('flux').innerHTML=table(['Run','Area · million km²','Mass · 10¹⁹ kg','Age · Myr','Opposite direction'],cases.map(([run,title])=>{
 let r=d[file].find(r=>r.region==region&&r.run==(run=='copy'&&file=='late'?'control':run))
 return [title,(r.km2/1e6).toFixed(3),(r.kg/1e19).toFixed(3),(+r.floor_myr).toFixed(1),run=='E3'?'—':(+r.wrong_pct).toFixed(1)+'%']}))}
select(0)
let regions=['Australia','Amazon','Europe','North America']
el('sites').innerHTML=table(['Run',...regions,'Geoid VR'],cases.slice(1).map(([k,title])=>{
 let name=k=='copy'?'control':k
 return [title,...regions.map(region=>Math.round(d.ground.find(r=>r.region==region&&r.run==name).height)),(+d.gravity.find(r=>r.run==name).chambat_VR).toFixed(3)]}))
</script></html>"""
    (OUT/'index.html').write_text(page.replace('DATA',json.dumps(data)),encoding='utf8')


if __name__=='__main__':
    main()
