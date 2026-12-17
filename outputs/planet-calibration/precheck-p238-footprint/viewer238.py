"""Interactive comparison, embedded data, no local server required."""
import csv
import json
from run238 import OUT


def records(name):
    with (OUT/f'{name}.csv').open() as f:
        return list(csv.DictReader(f))


def main():
    data = {key:records(key) for key in ('series','price','checks','gravity','ground','late','trench')}
    page = """<!doctype html><html lang="en"><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>How much ocean reaches the trench?</title>
<style>
body{max-width:1040px;margin:24px auto;padding:0 20px;color:#183340;background:#f6f5f0;font:16px/1.45 Segoe UI,sans-serif}
h1,h2{margin:6px 0;font:500 34px Georgia}h2{font-size:24px}p{margin:6px 0 14px}small{font-size:14px;color:#4a626d}
section{border:1px solid #cad8d4;background:white;margin:12px 0 20px;padding:16px 20px}
.row{display:flex;gap:16px;align-items:center;flex-wrap:wrap}input[type=range]{flex:1}input{accent-color:#126b6a}
select{border:1px solid #bac8c7;background:#fff;padding:5px;color:#183340;font:inherit}
canvas{width:100%;height:235px}output{font-size:20px;font-weight:bold}.scroll{overflow-x:auto}
table{border-collapse:collapse;width:100%;font-variant-numeric:tabular-nums;font-size:15px}
th,td{text-align:right;border-bottom:1px solid #dce5e3;padding:6px 10px}th:first-child,td:first-child{text-align:left}
th{background:#e5eeeb}tr:last-child{background:#f1f6f4}a{color:#016565}#reading{margin:9px 0}
@media(max-width:650px){body{padding:0 7px}section{padding:10px}table{font-size:13px}td,th{padding:4px 6px}}
</style>
<small>PRESCRIBED EARTH &nbsp; / &nbsp; PASS 238 &nbsp; / &nbsp; 42 Ma RESTART</small>
<h1>How much ocean reaches the trench?</h1>
<p>A single grid site can cover several ocean samples or none. The new rule measures each site's share before burial and keeps it until the crossing is confirmed or the floor resurfaces.</p>
<section><div class="row"><select id="region" aria-label="Region"><option>Andes</option><option>East Asia</option><option>global</option><option>other</option></select>
<label><input id="joint" type="checkbox" checked> Include the reference direction experiment in both runs</label></div>
<div class="row" style="margin-top:12px"><small>Thousand km² per Myr</small><span style="color:#455776">● Reconstruction</span><span style="color:#bc5729">● Previous</span><span style="color:#007a68">● Measured area</span></div>
<canvas id="plot"></canvas>
<div class="row"><output id="age"></output><input id="clock" type="range" min="0" max="24" value="12" aria-label="Entry time"></div>
<div id="reading"></div><div class="scroll"><table id="sum"></table></div>
<small>Totals cover entry at 32–8 Ma. The previous run uses pass 237 backtracking. Both runs use the same direction setting. The reference direction experiment uses reconstructed trench polarity.</small></section>
<h2>What changed for the same deposits?</h2>
<section><p id="detail"></p><p id="effect"></p>
<small>The percentages compare measured area to the nominal area for the same positive deposits. Actual coupled runs may also differ in which material reaches the trench.</small></section>
<h2>Present-day ground at the original sites</h2><section class="scroll"><table id="land"></table>
<small>Mean ground in metres. Geoid variance reduction uses the Chambat reference. Negative values indicate poor agreement. Earlier mantle history is shared.</small></section>
<small><a href="checks.csv">Coverage and mass checks</a> · <a href="price.csv">Same deposits</a> · <a href="andes.csv">Andes by grid</a> · <a href="delayed.csv">Sliding tests</a> · <a href="trench.csv">Earlier window</a></small>
<script>
const d=DATA, el=id=>document.getElementById(id), f=(v,p=2)=>Number(v).toLocaleString('en-US',{maximumFractionDigits:p,minimumFractionDigits:p})
function table(head,rows){return '<tr>'+head.map(v=>'<th>'+v+'</th>').join('')+'</tr>'+rows.map(r=>'<tr>'+r.map(v=>'<td>'+v+'</td>').join('')+'</tr>').join('')}
function draw(){
 const s=el('joint').checked?'-unique':'', region=el('region').value, i=+el('clock').value
 const runs=['E3','advected'+s,'footprint'+s],titles=['Reconstruction','Previous','Measured area']
 const rows=runs.map(k=>d.series.filter(r=>r.run==k&&r.region==region))
 const values=rows.map(a=>a.map(r=>r.km2/1000))
 const c=el('plot'),w=c.clientWidth,h=c.clientHeight;c.width=w*2;c.height=h*2;let g=c.getContext('2d');g.scale(2,2)
 let m=Math.max(...values.flat())*1.03,x=j=>59+(w-78)*j/24,y=v=>h-30-(h-47)*v/m
 g.font='12px Segoe UI';g.fillStyle='#375462';g.strokeStyle='#d6deda'
 for(let j=0;j<=4;j++){let v=m*j/4;g.fillText(f(v,0),0,y(v)+4);g.beginPath();g.moveTo(59,y(v));g.lineTo(w-19,y(v));g.stroke()}
 for(let j=0;j<=24;j+=4)g.fillText(32-j,x(j)-6,h-8)
 g.strokeStyle='#789598';g.beginPath();g.moveTo(x(i),8);g.lineTo(x(i),h-28);g.stroke()
 values.forEach((a,k)=>{g.lineWidth=2.5;g.strokeStyle=g.fillStyle=['#455776','#bc5729','#007a68'][k];g.beginPath();a.forEach((v,j)=>g.lineTo(x(j),y(v)));g.stroke();g.beginPath();g.arc(x(i),y(a[i]),4,0,7);g.fill()})
 el('age').value=(32-i)+' Ma'
 el('reading').textContent=titles.map((t,k)=>t+' '+f(values[k][i]*1000,0)+' km²').join('   ·   ')
 el('sum').innerHTML=table(['32–8 Ma','Million km²','Mass · 10¹⁹ kg','Area vs reference'],runs.map((run,k)=>{
 const r=d.late.find(a=>a.region==region&&a.run==run),ref=d.late.find(a=>a.region==region&&a.run=='E3')
 return [titles[k],f(r.km2/1e6),f(r.kg/1e19),k?f((r.km2/ref.km2-1)*100,1)+'%':'—']}))
 const z=d.price.find(a=>a.region==region&&a.run==runs[2]&&a.start=='42')
 el('detail').textContent='For '+f(z.n,0)+' deposits, nominal grid area gives '+f(z.nominal,3)+' million km². Measured area gives '+f(z.actual,3)+' million km².'
 el('effect').textContent='The middle 80% range from '+f(z.p10*100,0)+'% to '+f(z.p90*100,0)+'% of nominal area.'
 const sites=['Australia','Amazon','Europe','North America']
 el('land').innerHTML=table(['Run',...sites,'Geoid VR'],[1,2].map(k=>[titles[k],...sites.map(r=>f(d.ground.find(a=>a.region==r&&a.run==runs[k]).height,1)),f(d.gravity.find(a=>a.run==runs[k]).chambat_VR,3)]))
}
for(let k of ['clock','region','joint'])el(k).oninput=draw
window.onresize=draw;draw()
</script></html>"""
    (OUT/'index.html').write_text(page.replace('DATA',json.dumps(data)),encoding='utf8')


if __name__=='__main__':
    main()
