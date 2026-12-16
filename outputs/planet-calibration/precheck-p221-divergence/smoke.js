const fs=require('fs'),vm=require('vm'),assert=require('node:assert/strict');
const html=fs.readFileSync('outputs/earth-divergence-221/index.html','utf8');
const code=html.split('<script>')[1].split('</script>')[0];
const ctx=new Proxy({},{get:()=>()=>{}});
const store={};
const document={getElementById:key=>store[key]??={selectedIndex:0,add(){},getContext:()=>ctx,addEventListener(){}}};
const api=vm.runInNewContext(code+';({sites,jump,first})',{document,Option:function(){}});
assert.equal(api.sites.length,491);
assert.equal(api.sites[0].id,8802);
assert.match(store.status.textContent,/Carrier 608/);
assert.match(store.note.textContent,/9 Ma/);
api.sites.forEach((s,i)=>{
  store.site.selectedIndex=i;
  api.first();
  assert.equal(store.time.value,s.hit);
  assert.ok(s.err[s.hit]>=5);
  store.cross.onclick();
  assert.equal(store.time.value,s.cross-1);
  assert.ok(s.curves[0][s.cross]>=250);
  store.last.onclick();
  assert.equal(store.time.value,149);
  for(const v of s.curves){
    assert.equal(v.length,151);
    const end=v.indexOf(null);
    if(end>=0)assert.ok(v.slice(end).every(a=>a===null));
  }
});
console.log('491 sites, first steps, crossings and gaps checked');
