"""Reuse the crossing viewer, adding the age histories sampled along the original paths."""
import json
from pathlib import Path
import numpy as np
from contact235 import OUT, OLD, save
from birth235 import sources
from compare234 import ledger, trench
from viewer234 import points


def main():
    data = [points(x) for x in (trench(),ledger(),ledger(OUT/'local',100,70),ledger(OUT/'unique',100,70))]
    d = sources()
    with np.load(OUT/'provenance.npz') as f:
        t,i,key,w,x,y = f['tracks'].T
    i = i.astype(int)
    with np.load(OUT/'audit.npz') as f:
        verified = abs(f['error'][i])<.001
        ref = f['along']
    actual = np.load(OUT/'along.npy')
    area = d['area'][i]*w
    rows = []
    for age in range(250,89,-5):
        j = verified&(t==age)&d['pulse'][i]&(d['age'][i]>170)
        use = j&np.isfinite(ref)
        rows.append(dict(age=age,sim=np.average(actual[use],weights=area[use]),
                         mapped=np.average(ref[use],weights=area[use]),
                         coverage=100*area[use].sum()/area[j].sum()))
    save(OUT/'old-paths.csv',rows)
    html = (Path(__file__).parent.parent/'precheck-p234-burial/viewer.html').read_text(encoding='utf8')
    html = html.replace('PASS 234','PASS 235').replace('Corrected direction','Local direction')
    html = html.replace('Transfer withheld','Consistent direction')
    html = html[:html.index('From 100 Ma')] + (
        'The local rule applies near each mapped trench. The consistent rule extends the decision across '
        'the overlap if all resolved segments of that plate pair agree.</footer>') + html[html.index('<script>'):]
    chart = """
    <h2>Where the oldest ages diverge</h2>
    <p>Follow the sources of the adopted run’s ocean floor older than 170 Myr at burial in this pulse.
    The lines compare simulated age with seafloor age mapped at the same positions.
    Each date includes verified paths already present with a mapped ocean age.</p>
    <nav>250 Ma<input aria-label="Age along source paths" type="range" min="0" max="32" value="30" id="date">90 Ma
    <b id="readout"></b></nav>
    <svg viewBox="0 0 1000 215" style="width:100%" role="img" aria-label="Seafloor age in millions of years"></svg>
    <footer>The maps use burial locations and a common slab dip. The lines below them use older positions along the
    material paths. A grid cell can inherit age from more than one earlier cell. All means weight those contributions
    by the area that ultimately reached the trench. The age chart is independent of the crossing slider.</footer>
    <script>
    const ages=@@AGES@@,slider=document.querySelector('#date');
    function chart(){
      const i=+slider.value,row=ages[i],X=k=>50+k*28.5,Y=v=>187-v*.73;
      document.querySelector('#readout').textContent=row.age+' Ma  ·  Simulated '+row.sim.toFixed(1)+' Myr  ·  Mapped '+row.mapped.toFixed(1)+' Myr  ·  Coverage '+row.coverage.toFixed(1)+'%';
      let s='';
      for(const v of [0,50,100,150,200])s+='<text x="5" y="'+(Y(v)+5)+'">'+v+'</text><path d="M45 '+Y(v)+'H970" stroke="#d7e0df"/>';
      for(let k=0;k<=32;k+=4)s+='<text x="'+(X(k)-12)+'" y="208">'+ages[k].age+'</text>';
      s+='<path d="M'+X(i)+' 15 V187" stroke="#4d626c" stroke-dasharray="4 3"/>';
      for(const [field,col] of [['sim','#af4828'],['mapped','#007060']]){
        s+='<polyline fill="none" stroke="'+col+'" stroke-width="3" points="'+ages.map((a,k)=>X(k)+','+Y(a[field])).join(' ')+'"/>';
        s+='<circle fill="'+col+'" r="5" cx="'+X(i)+'" cy="'+Y(row[field])+'"/>';
      }
      document.querySelector('svg').innerHTML=s+'<text x="55" y="18" fill="#af4828">Simulated age (Myr)</text><text x="240" y="18" fill="#007060">Mapped age (Myr)</text>';
    }
    slider.oninput=chart;chart()
    </script>"""
    html = html.replace('</html>',chart+'</html>').replace('@@AGES@@',json.dumps(rows,allow_nan=False))
    assert 'Consistent direction' in html
    (OUT/'index.html').write_text(html.replace('@@DATA@@',json.dumps(data,allow_nan=False)),encoding='utf8')


if __name__=='__main__':
    main()
