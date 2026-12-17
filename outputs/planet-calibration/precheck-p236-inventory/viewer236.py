"""Standalone timeline of the two passive tags and fixed-path thermal tests."""
import csv
import json
from audit236 import OUT


def read(name):
    with (OUT/(name+'.csv')).open() as f:
        return list(csv.DictReader(f))


def main():
    data = []
    used = matched = weighted = 0.
    for row in read('inventory'):
        r = {k:float(v) for k,v in row.items()}
        used += r['debited']
        matched += r['deposited']
        weighted += r['matched']
        data.append([r['age'],r['live'],r['label'],weighted,r['finite'],matched,used-matched])
    tests = read('sensitivity')
    labels = [('recorded','Recorded'),('zero_start_cell','Start 95275 at zero age'),
              ('zero_start_cohort','Start 196 donors at zero age'),('young_overlap','Reset overlap fills'),
              ('young_vacated','Reset overlap on just-vacated sites'),
              ('young_rest','Reset other overlap fills'),
              ('young_poststart_only','Reset overlap for wholly post-start paths'),
              ('young_hole','Reset enclosed holes'),('young_both','Reset both fill types'),
              ('allocated','Share area across copies'),('E3','Reconstructed trenches')]
    def result(trial,region):
        z = next(r for r in tests if r['trial']==trial and r['region']==region)
        return f"<td>{float(z['km2'])/1e6:.3f}</td><td>{float(z['kg'])/1e19:.5f}</td>"
    table = ''.join('<tr><td>'+name+'</td>'+result(k,'middle')+result(k,'pulse')+'</tr>' for k,name in labels)
    html = """<!doctype html><html lang="en"><meta charset=utf-8>
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>One date crossing many trenches</title>
<style>
*{box-sizing:border-box}body{background:#f7f5ee;color:#162f36;margin:28px auto;padding:0 22px;max-width:1120px;font:16px/1.45 Segoe UI,sans-serif}
header,.row{display:flex;align-items:center;gap:20px}b{font-size:20px}h1,h2,p{margin:5px 0 10px}h1{font:600 35px Georgia}small{color:#47616c;font-size:14px}
input{flex:1;accent-color:#176766}output{font-weight:700;font-size:22px}button{cursor:pointer;background:white;color:inherit;border:1px solid #a0adae;padding:6px 11px}
.row>div{flex:1}canvas{width:100%;height:190px}section,table{background:#fff;border:1px solid #dddcd4}section{padding:12px 17px;margin:12px 0}
table{border-collapse:collapse;width:100%;font-size:15px;font-variant-numeric:tabular-nums}td,th{text-align:right;padding:4px 12px;border-bottom:1px solid #e4e6e5}th{background:#e1eae6}td:first-child{text-align:left}tr:nth-child(3),tr:last-child{font-weight:bold}
@media(max-width:720px){.row{display:block}header{flex-wrap:wrap;gap:6px}table{font-size:12px}td,th{padding:3px}}
</style>
<small>PRESCRIBED EARTH &nbsp; / &nbsp; PASS 236 &nbsp; / &nbsp; GRID 0 · CELL 95275</small>
<h1>One date crossing many trenches</h1>
<p>At 250 Ma this cell held 1,635 km² of ocean floor aged 86.38 Myr. A neighbor copied its date at 231 Ma. The original moved onto Izanagi at 228 Ma and entered a trench at 223 Ma. Its loss was confirmed at 220 Ma.</p>
<section><header><output id="age"></output><input aria-label="Time" type="range" id="time" min="0" value="29">
<button onclick="show(231)">First copy</button><button onclick="show(220)">First loss</button><button onclick="show(80)">80 Ma</button></header>
<div class="row"><div><b>Influence of the date</b><br><small>Area × share of the copied date · km²</small>
<canvas id="left"></canvas><div id="l"></div></div>
<div><b>Finite area tracer</b><br><small>Original area divided among readers and donor · km²</small>
<canvas id="right"></canvas><div id="r"></div></div></div>
<small id="foot"></small>
</section>
<h2>How much did the dates matter?</h2>
<p>East Asian slab supply at the trench, grouped by projected depth today or time of crossing 660 km. The alternatives keep recorded paths fixed. Resets are extreme sensitivity tests. The reconstruction uses its own trenches.</p>
<table><tr><th></th><th colspan="2">1,000–1,700 km</th><th colspan="2">80–75 Ma</th></tr>
<tr><th></th><th>Million km²</th><th>10¹⁹ kg</th><th>Million km²</th><th>10¹⁹ kg</th></tr>TABLE</table>
<p><small>The shared-area calculation also divides newly formed floor among later copies. It does not compute physical spreading or trench flux. The 196 donors were selected from the previous trace. All changes here are diagnostic.</small></p>
<script>
const d=DATA, el=id=>document.getElementById(id),bar=el('time'),fmt=x=>x.toLocaleString('en-US',{maximumFractionDigits:1})
bar.max=d.length-1
function chart(id,cols,idx){
 let c=el(id),w=c.clientWidth,h=c.clientHeight;c.width=w*2;c.height=h*2
 let g=c.getContext('2d');g.scale(2,2);g.font="12px Segoe UI"
 let xp=i=>70+i*(w-93)/(d.length-1),max=Math.max(...d.flatMap(a=>cols.map(k=>a[k]))),yp=v=>h-24-(h-42)*v/max
 g.strokeStyle='#d1d6d5';g.fillStyle='#31484f'
 for(let f of [0,.5,1]){g.fillText(fmt(max*f),0,yp(max*f)+4);g.beginPath();g.moveTo(70,yp(max*f));g.lineTo(w-23,yp(max*f));g.stroke()}
 for(let a of [240,200,160,120,80,40])g.fillText(a+' Ma',xp(249-a)-17,h-4)
 g.strokeStyle='#657c84';g.beginPath();g.moveTo(xp(idx),6);g.lineTo(xp(idx),h-22);g.stroke()
 cols.forEach((k,j)=>{g.strokeStyle=g.fillStyle=j?'#af4a20':'#00716e';g.lineWidth=2.4;g.beginPath();d.forEach((r,i)=>g.lineTo(xp(i),yp(r[k])));g.stroke();g.beginPath();g.arc(xp(idx),yp(d[idx][k]),4,0,7);g.fill()})
}
function draw(){let i=+bar.value,a=d[i];el('age').value=a[0]+' Ma'
 chart('left',[2,3],i);chart('right',[4,5],i)
 for(let [k,id] of [[2,'l'],[4,'r']])el(id).innerHTML='<span style="color:#00716e">● Live '+fmt(a[k])+'</span> &nbsp; <span style="color:#af4a20">● Deposited so far '+fmt(a[k+1])+'</span>'
 el('foot').textContent=fmt(a[1])+' live cells carry the date. Unmatched removals account for '+fmt(a[6])+' km² of the finite tracer. Deposits are shown at confirmation. The panels use different vertical scales.'}
function show(t){bar.value=249-t;draw()}
bar.oninput=draw;window.onresize=draw;draw()
</script></html>"""
    (OUT/'index.html').write_text(html.replace('TABLE',table).replace('DATA',json.dumps(data)),encoding='utf8')


if __name__=='__main__':
    main()
