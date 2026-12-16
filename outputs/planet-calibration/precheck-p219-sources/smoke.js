// Exercise the actual offline report against the full precision Python tables.
const fs=require('fs'), vm=require('vm'), assert=require('node:assert/strict');
const root='outputs/earth-sources-219/';
const html=fs.readFileSync(root+'index.html','utf8');
const code=html.slice(html.indexOf('<script>')+8,html.indexOf('</script>'));
const ctx=new Proxy({},{get:()=>()=>{}});
const maps=Array.from({length:4},()=>({getContext:()=>ctx,getBoundingClientRect:()=>({left:0,top:0,width:1440,height:720})}));
const elements={},get=id=>elements[id]??={selectedIndex:0,value:20,add(){},addEventListener(){}};
const document={getElementById:get,querySelectorAll:()=>maps,addEventListener(){}};
const run=vm.runInNewContext(code+';({render,step,data,hits:()=>hits,blinkOn:()=>{blink=true;render()},restore})',{document,window:document,Option:function(){},atob});
function table(name){
 const [keys,...rows]=fs.readFileSync(root+name+'.csv','utf8').trim().split(/\r?\n/).map(s=>s.split(','));
 return rows.map(row=>Object.fromEntries(keys.map((k,i)=>[k,row[i]])));
}
function near(a,b,tol=1e-8){assert.ok(Math.abs(a-b)<tol,a+' vs '+b)}
const motion=table('motion'), flood=table('matched');
for(let i=0;i<=50;i++){
 get('age').value=50-i;
 const region=i%run.data.names.length;
 for(const n of new Set([0,region])){
  get('region').selectedIndex=n;
  const same=r=>+r.age===i*5&&r.region===run.data.names[n];
  const row=motion.find(same);
  get('sample').selectedIndex=2;
  const a=run.render();
  assert.equal(a.count,+row.sites);
  near(a.area*100/run.data.areas[n],+row.coverage);
  for(const [k,key] of ['atlas_km','matthews_km','muller_km'].entries()){
   if((i||k!==1)&&a.count)near(a.km[k]/a.area,+row[key],.2);
  }
  if(!i){assert.equal(run.hits()[1].length,0);continue}
  for(const b of [0,1]){
   get('sample').selectedIndex=b;
   get('mode').selectedIndex=i%2;
   const r=flood.find(j=>same(j)&&j.mode===(i%2?'raw':'marine')&&j.scale===(b?'original':'land-first'));
   const q=run.render();
   assert.equal(q.count,+r.sites);near(q.area,+r.matched);
   near(q.water[0],+r.atlas_wet);near(q.water[1],+r.cao_wet);near(q.water[3],+r.sim_wet);
   near(q.diff[0],+r.both_dry_sim_wet);near(q.diff[1],+r.both_wet_sim_dry);near(q.diff[2],+r.disputed);
  }
 }
}
get('age').value=20;get('region').selectedIndex=2;get('sample').selectedIndex=0;
get('mode').selectedIndex=0;
const r=run.render();
assert.match(get('interval').textContent,/166–146 Ma/);
const [clientX,clientY]=run.hits()[0][0];
maps[0].onclick({clientX,clientY});
assert.match(get('readout').textContent,/Matthews/);
get('view').selectedIndex=1;
assert.deepEqual(run.render().water,r.water);
assert.deepEqual(run.hits()[0],run.hits()[2]);assert.deepEqual(run.hits()[1],run.hits()[2]);
assert.notDeepEqual(run.hits()[3],run.hits()[2]);
run.blinkOn();assert.deepEqual(run.hits()[0],run.hits()[3]);run.restore();
assert.notDeepEqual(run.hits()[0],run.hits()[3]);
get('view').selectedIndex=2;run.render();
assert.deepEqual(run.hits()[0],run.hits()[3]);
run.step(1);assert.equal(get('date').textContent,'145 Ma');
console.log('51 dates, native motion, both flood rules, transfer, site selection and timeline passed');
