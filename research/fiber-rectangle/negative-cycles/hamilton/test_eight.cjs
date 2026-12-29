"use strict";
// Exercise the offline page with its own input handlers and a minimal DOM.
const fs=require("node:fs"), assert=require("node:assert/strict"), vm=require("node:vm");
const html=fs.readFileSync(__dirname+"/20261229-eight-cycle.html","utf8");
const js=html.split("<script>")[1].split("</script>")[0];
function field(value){
  return {value,dataset:{},events:{},textContent:"",innerHTML:"",
    addEventListener(e,f){this.events[e]=f},setAttribute(k,v){this[k]=v}};
}
const ids=new Map(Array.from(html.matchAll(/\bid="([^"]+)"/g),m=>[m[1],field("")]));
const el=k=>{assert.ok(ids.has(k),k);return ids.get(k)};
el("size").value="88";el("scale").value="10";
const btn=Array.from(html.matchAll(/data-n="(\d+)"/g),m=>({...field(""),dataset:{n:m[1]}}));
const document={getElementById:el,querySelectorAll(s){assert.equal(s,"[data-n]");return btn}};
const {pair,compare,EV}=vm.runInNewContext(js+"\n;({pair,compare,EV})",{document});
assert.match(el("result").textContent,/^A/);
el("two").events.click();
assert.match(el("result").textContent,/^B/);
el("one").events.click();
assert.match(el("result").textContent,/^A/);
for(const b of btn){
  b.events.click();
  assert.equal(b["aria-pressed"],"true");
  assert.equal(el("size").value,b.dataset.n);
  for(const t of [0,1,10,20,26,30,100,120]){
    el("scale").value=String(t);el("scale").events.input();
    assert.equal(el("level").textContent,(t/10).toFixed(1));
    assert.match(el("curve").innerHTML,/<polyline/);
    for(const k of ["first","second","curve"])assert.doesNotMatch(el(k).innerHTML,/NaN|Infinity|undefined/);
    if(!t)assert.match(el("result").textContent,/両方とも0/);
  }
}
for(const raw of ["","0","34","35.5","3000001","4e2","-1"]){
  el("size").value=raw;el("size").events.input();assert.ok(el("values").hidden&&!el("err").hidden);
}
el("size").value="3000000";el("size").events.input();
assert.ok(!el("values").hidden&&el("err").hidden);
assert.doesNotMatch(el("curve").innerHTML,/NaN|Infinity|undefined/);
console.log("Page controls, all",btn.length,"examples, eight couplings, invalid and largest inputs OK");
function checkBoard(S){
  const {a,b,x,y,n,sum,w}=S, p=a*b;
  const b4=3n*x*y+4n*p;
  const b6=6n*(n-2n)*x*y+8n*p*(x-2n);
  const D=2n*p*((n-2n)*y-n+1n+p);
  const G=n*(n-1n)*(n-2n)*(n-3n);
  const m1=w.reduce((s,r,i)=>s+r*BigInt(EV[i]),0n);
  const m2=w.reduce((s,r,i)=>s+r*BigInt(EV[i]**2),0n);
  assert.equal(m1*G,2n*(3n*G-2n*S.b8)*sum);
  assert.equal(m2*G,4n*(9n*G-3n*b6*(n-3n)-2n*b4*(n-2n)*(n-3n)+8n*D)*sum);
}
const sizes=Array.from({length:466},(_,i)=>35+i).concat([524,3271,6109,10036,63005,117723,2269805,3000000]);
const failures=[];
for(const n of sizes){
  const P=pair(BigInt(n)),{A,B,k,phase}=P;
  checkBoard(A); checkBoard(B);
  if(n>=37){
    assert.equal(k,BigInt(Math.floor((Math.sqrt(13)-3)*n/2)));
    if(phase!==(A.b8>B.b8?A.y:B.y))failures.push(n);
  }
  if(n===35){assert.equal(A.b8,1938816n);assert.equal(B.b8,A.b8);assert.equal(A.m1,-1/35);
    assert.equal(A.m2,-384/1225);assert.equal(B.m2,-11324/62475);
    assert.equal(compare(P,0).sign,0);assert.equal(compare(P,1).sign,1)}
  if(n===36)assert.equal(A.b8,2181168n);
  if(n===37)assert.equal(A.b8,2444936n);
  if(n===88)assert.equal(A.b8-B.b8,20n);
  if(n===173)assert.equal(A.b8-B.b8,240n);
  if(n===88||n===10036)for(const t of [10,20,30,100]){
    assert.equal(compare(P,t).sign,t>=(n===88?20:30)?-1:1);
  }
}
assert.deepEqual(failures,[173,3271,6109,63005,117723,2269805]);
console.log("First and second moments agree with the count formulas for",2*sizes.length,"signings");
console.log("Limiting rule disagrees in the sample at",failures.join(", "));
console.log("Tie at 35, margin 20 at 88, margin 240 at 173 and both energy reversals OK");
