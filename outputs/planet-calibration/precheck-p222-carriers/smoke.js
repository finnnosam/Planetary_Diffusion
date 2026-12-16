const fs=require('fs'),vm=require('vm'),assert=require('node:assert/strict');
const html=fs.readFileSync('outputs/earth-carriers-222/index.html','utf8');
const code=html.split('<script>')[1].split('</script>')[0];
const ctx=new Proxy({},{get:()=>()=>{}});
const elements={};
function get(key){
 if(!elements[key])elements[key]={value:0,getContext:()=>ctx,addEventListener(){}};
 return elements[key];
}
elements.site={
 selectedIndex:0,replaceChildren(...args){this.items=args;this.selectedIndex=0},
 set value(id){this.selectedIndex=this.items.findIndex(o=>o.value===id)}
};
get('arm').value='p40';
function Option(label,value){this.value=value}
const api=vm.runInNewContext(code+';({data,filter,focusEvent})',{document:{getElementById:get},Option});
assert.match(get('cards').innerHTML,/ocean grid fill/);
get('colombia').onclick();
assert.match(get('cards').innerHTML,/Transferred/);
for(const arm of ['p40','p85']){
 get('arm').value=arm;
 for(const [group,n] of Object.entries(arm==='p40'?
  {lost_far:84,new_far:8,newly_seen_far:89,recovered:62,still_far:345}:
  {lost_far:107,new_far:14,newly_seen_far:144,recovered:110,still_far:274})){
  get('group').value=group;api.filter();assert.equal(elements.site.items.length,n);
  for(let i=0;i<n;i++){
   elements.site.selectedIndex=i;api.focusEvent();
   assert.ok(get('age').value>=0&&get('age').value<150);
   get('end').onclick();assert.equal(get('age').value,149);
  }
 }
}
get('zagros').onclick();
assert.match(get('cards').innerHTML,/Lost a contest/);
console.log('Both arms, all outcome filters, Korea, Colombia and Zagros passed');
