// Offline report control test. Run from the repository root with Node 24.
const fs=require('node:fs'),vm=require('node:vm'),assert=require('node:assert/strict');
const html=fs.readFileSync(process.argv[2]||'outputs/earth-tracks-217/index.html','utf8');
const code=html.split('<script>')[1].split('</script>')[0];
const ctx=new Proxy({createImageData:(w,h)=>({data:new Uint8Array(4*w*h)})},
                     {get:(o,k)=>o[k]||(()=>{})});
const element=()=>({clientWidth:620,clientHeight:310,add(){},getContext:()=>ctx});
const nodes=Object.fromEntries(Array.from(html.matchAll(/id="(\w+)"/g),m=>[m[1],element()]));
nodes.blink.checked=false;
nodes.ref.value='muller';
for(const k of ['errors','oldOnly','recovered'])nodes[k].checked=false;
nodes.mode.value='raw';
nodes.curve.value='haq';
nodes.trail.checked=true;
nodes.dots.checked=true;
const sandbox={document:{getElementById:k=>nodes[k],createElement:element},window:{},
               Option:function(){},URL,setTimeout,fetch,atob,Response,Blob,DecompressionStream,console,assert};
const check=`
await init();
assert.equal(P.length,51*N*12);
assert.equal(M.length,51*2*64800);
assert.equal(F.length,M.length);
assert.equal(G.length,51*N*2);
for(const mode of ['atlas','muller']){
 $('ref').value=mode;
 $('ref').onchange();
 assert.ok($('mapTitle').textContent===referenceName());
 for(let t=0;t<51;t++){
  let count=0,w=0,sum=0;
  for(let p=0;p<N;p++){
   const x=point(t,p,ref()),y=point(t,p,3);
   if(!x||!y||!point(t,p,1-ref()))continue;
   const a=Math.PI/720;
   const h=Math.sin((x[1]-y[1])*a/2)**2+Math.sin(x[1]*a)*Math.sin(y[1]*a)*Math.sin((x[0]-y[0])*a/2)**2;
   const km=12742*Math.asin(Math.sqrt(Math.min(1,h)));
   assert.ok(Math.abs(km-G[(t*N+p)*2+ref()])<2.1);
   if(Math.abs(km-250)>1.6)assert.equal(far(t,p),km>250);
   const area=Math.sin((Math.floor(D.cells[p]/360)+.5)*Math.PI/180);
   w+=area;sum+=area*km;count++;
  }
  const row=D.pairs.find(v=>v.region==='Land'&&v.age===5*t&&!v.previous);
  assert.equal(count,row.sites);
  assert.ok(Math.abs(sum/w-row[mode+'_mean'])<.15);
 }
}
for(let n=0;n<51;n++){
 $('region').selectedIndex=n%D.regions.length;
 $('mode').value=n%2?'raw':'marine';
 $('curve').value=['haq','continental','modern'][n%3];
 $('blink').checked=n%2;
 $('ref').value=n%3?'muller':'atlas';
 $('errors').checked=!!(n%2);
 $('oldOnly').checked=!!(n%4);
 selectRegion();
 go(n);
 assert.equal(i,n);
 const pairs=D.pairs.find(v=>v.region===D.regions[group]&&v.previous===+previous()&&v.age===n*5);
 let number=0;
 for(let p=0;p<N;p++)if(shown(i,p))number++;
 assert.equal(number,pairs.sites);
 assert.ok($('stats').innerHTML.includes(f(pairs[$('ref').value+'_mean'])+' km'));
 assert.ok(active(sel));
 assert.ok(!$('stats').innerHTML.includes('NaN'));
 assert.ok(!$('events').innerHTML.includes('undefined'));
 assert.ok($('duration').innerHTML.includes('Myr'));
}
$('back').onclick();assert.equal(i,50);
$('next').onclick();assert.equal(i,49);
$('time').oninput({target:{value:20}});assert.equal(i,30);
$('nav').onwheel({preventDefault(){},deltaY:1});assert.equal(i,29);
for(const id of ['means','sea','wet','area','site','left','right'])$(id).onclick({offsetX:300,offsetY:130});
let file;
const original=document.createElement;
document.createElement=()=>({click(){file=this.href}});
$('download').onclick();
document.createElement=original;
const csv=(await (await fetch(file)).text()).trim().split('\\n');
assert.equal(csv.length,52);
assert.ok(csv.every(line=>line.split(',').length===(D.coverage?23:16)));
window.onkeydown({target:{},key:'b'});assert.ok(hold);
window.onkeyup({key:'b'});assert.ok(!hold);
if(D.coverage){
 assert.equal(D.coverage.length,51*D.regions.length);
 assert.equal($('trackInfo').hidden,false);
 $('oldOnly').checked=true;
 $('oldOnly').onchange();
 $('errors').checked=true;
 $('errors').onchange();
 assert.equal($('errors').checked,true);
 assert.ok($('coverage').textContent.includes('matched sites'));
 assert.ok(!$('coverage').textContent.includes('undefined'))
}
console.log('Checked all 51 dates, '+D.regions.length+' regions, three sea curves, both modes, charts, maps and blink.');
`;
vm.runInNewContext(code.slice(0,code.indexOf('init().catch'))+'(async()=>{'+check+'})()',sandbox);
