// Offline report control test. Run from the repository root with Node 24.
const fs=require('node:fs'),vm=require('node:vm'),assert=require('node:assert/strict');
const html=fs.readFileSync('outputs/earth-tracks-216/index.html','utf8');
const code=html.split('<script>')[1].split('</script>')[0];
const ctx=new Proxy({createImageData:(w,h)=>({data:new Uint8Array(4*w*h)})},
                     {get:(o,k)=>o[k]||(()=>{})});
const element=()=>({clientWidth:620,clientHeight:310,add(){},getContext:()=>ctx});
const nodes=Object.fromEntries(Array.from(html.matchAll(/id="(\w+)"/g),m=>[m[1],element()]));
nodes.blink.checked=false;
nodes.mode.value='raw';
nodes.curve.value='haq';
nodes.trail.checked=true;
nodes.dots.checked=true;
const sandbox={document:{getElementById:k=>nodes[k],createElement:element},window:{},
               Option:function(){},atob,Response,Blob,DecompressionStream,console,assert};
const check=`
await init();
assert.equal(P.length,51*N*12);
assert.equal(M.length,51*2*64800);
for(let n=0;n<51;n++){
 $('region').selectedIndex=n%6;
 $('mode').value=n%2?'raw':'marine';
 $('curve').value=['haq','continental','modern'][n%3];
 $('blink').checked=n%2;
 selectRegion();
 go(n);
 assert.equal(i,n);
 assert.ok(active(sel));
 assert.ok(!$('stats').innerHTML.includes('NaN'));
 assert.ok(!$('events').innerHTML.includes('undefined'));
 assert.ok($('duration').innerHTML.includes('Myr'));
}
$('back').onclick();assert.equal(i,50);
$('next').onclick();assert.equal(i,49);
$('time').oninput({target:{value:20}});assert.equal(i,30);
$('nav').onwheel({preventDefault(){},deltaY:1});assert.equal(i,29);
for(const id of ['sea','wet','area','site','left','right'])$(id).onclick({offsetX:300,offsetY:130});
window.onkeydown({target:{},key:'b'});assert.ok(hold);
window.onkeyup({key:'b'});assert.ok(!hold);
console.log('Checked all 51 dates, six regions, three sea curves, both modes, charts, maps and blink.');
`;
vm.runInNewContext(code.slice(0,code.indexOf('init().catch'))+'(async()=>{'+check+'})()',sandbox);
